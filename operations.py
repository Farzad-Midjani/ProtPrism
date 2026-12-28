"""High-level jobs executed by the local service."""
import csv
import gc
import hashlib
import io
import json
import math
import os
import re
import shutil
import sys
import time
import traceback
import zipfile
from datetime import datetime, timezone
from pathlib import Path

from config import *
from biology import compute_biophysics
from models import *
from analysis import *
from references import *
from utils import *

NOTES = """ProtPrism 12   /   Interpretation & reproducibility
Every array is little-endian float32. JSON positions in flow lists, heads, and units are zero-based.
Display labels are one-based. Model order is recorded in seq and sequence.fasta. For cn, reverse
once to recover originalSequence. allTokenIds includes boundary tokens, tokenOffset indexes residue 1.
For each attention block, rows receive from columns. The transition is from depth l−1 to l.
attention.npy and head*.npy contain probabilities cropped to residues without renormalization.
fullAttention.npy is the all-token head mean. fullMass.npy contains ||sum_h A[h,i,j] W_O,h V[h,j]||₂.
V includes its projection bias. The shared output bias is counted once, outside individual messages.
flow.npy divides each magnitude by the sum of magnitudes over ALL sources before cropping.
ProtPrism 12 adds a flow-ledger audit. For every measured block, fullShare rows are checked
against Σⱼ shareᵢⱼ = 1 over the complete token sequence, while the cropped residue flow records
what fraction is carried by boundary/special tokens. This makes the displayed residue-to-residue
links a faithful subset of the full computation. The direction is receiver row ← sender column.
The ledger is an accounting of projected value messages, not a conserved physical quantity or
unique causal attribution. Use Edge test or Compare for intervention-based evidence.
signed.npy is the dot product of each message with the bias-free attention output divided by
the squared output norm. Opposing directions give negative values. Undefined zero-vector rows
use zero. fullRollout.npy compounds 0.5(I+mean attention) in forward layer order, including
special tokens. rollout.npy crops the final result. This heuristic ignores V, W, norms and MLPs.
Neither magnitude shares nor rollout are causal percentages. attentionUpdate.npy and mlpUpdate.npy
are pre-residual projection outputs. states.npy holds block outputs before any final stack norm.
finalNorm.npy stores that final norm separately where applicable. readout.npy is the unmodified
full-chain logits at residue positions. For a masked LM these are exposed-input logits, not a held-out test.
Masked and prefix tests run separately. The Edge test exports its own exact context with both logits.
PCA is fitted jointly per compatible state family after centering and RMS-scaling each layer.
The 3 coordinates use a shared basis and scale, not physical coordinates. Geometry statistics use the
original hidden vectors. APC uses off-diagonal symmetric mean attention and retains signed values.
For causal models, the triangular attention pattern is position-asymmetric, so APC contact scores
are descriptive and should be compared with a triangular or distance-matched null.
Contact evaluation uses Cβ (Gly Cα) <8 Å, >=50% of deposited conformers, sequence gap >=6.
Top head comparisons use this same example for both selection and assessment. Exploratory only.
Model scores and ablations measure model behavior and cannot establish fitness, binding or mechanism.
Format 12 adds fullSigned and fullShare with every special token, and a signed decomposition
of each additive residual update along the normalized net change. The two projections add to
the net update length. They can have opposite signs. The fold stem uses its own stemOffset.
MLP bio-correlation rows use a 1,000-draw circular-shift max-statistic null and Benjamini–Hochberg
q-values across all layer × track tests. MoE role labels require at least five residues per class,
then use a 256-draw class-label permutation test with a layer-wise familywise threshold; otherwise
the role is reported as Insufficient N. Expert interventions mirror the deterministic top-k dispatch
to recover routed row identities before scaling one expert output.
Edge test counterfactuals offer value-only patches that preserve the clean attention simplex and
full-row patches that replace the selected query row with the mutant attention/value computation.
In Compare only one visible input changes. The query stays masked or the same causal horizon
is used twice. The exported branch projections use the direction of the paired difference at
the receiver, not the within-block update direction. A no-change comparison checks the noise
floor. Sign and magnitude refer to this run only. Intermediate logits are readout probes.
Live prediction traces also export representationStats with cosine similarity to the final residual
and a norm ratio, so early logit-lens curves expose when the final readout is geometrically off-distribution.
Chemical descriptors assume a free, unmodified chain. Undefined properties are left blank.
All measurements are generated from the current input, checkpoint, and run configuration.
"""

def validate_probe(job, c):
    if not supports_lm(c):
        raise ValueError("Choose an ESM encoder or a causal decoder for live readout")
    causal = is_causal(c)
    mode = job["mode"]
    if mode not in (("after",) if causal else ("mask", "prefix")):
        raise ValueError("Invalid prediction task")
    if not 0 <= job["site"] < len(job["seq"]):
        raise ValueError("Select a sequence position")
    if not 1 <= job["block"] <= c["depth"]:
        raise ValueError("Choose a block")
    if not 0 <= job["head"] < c["heads"] or not 0 <= job["unit"] < c["ff"]:
        raise ValueError("Out-of-range component")
    allowed = ("none", "head", "mlp", "expert") if is_moe(c) else ("none", "head", "unit", "mlp")
    if job["remove"] not in allowed:
        raise ValueError("Unsupported intervention for this architecture")
    if job["remove"] == "expert":
        exp = int(job.get("expert", 0))
        if not 0 <= exp < int(c.get("experts", 8)):
            raise ValueError("Out-of-range MoE expert")
    alpha = float(job.get("alpha", 0.0))
    if not -2.0 <= alpha <= 2.0 or not math.isfinite(alpha):
        raise ValueError("Steering scale alpha must be in [-2.0, 2.0]")
    if job.get("scope", "site") not in ("site", "all"):
        raise ValueError("Intervention scope must be site or all")

def _scale_output(out, factor):
    if isinstance(out, tuple):
        return (out[0] * factor,) + out[1:]
    return out * factor

def compare_residue(job):
    """Change one input token, retaining the same held-out query or causal horizon."""
    import torch, numpy as np
    key, dev, seq = job["key"], job["device"], job["seq"]
    c = CAT[key]
    kind, causal = c["kind"], is_causal(c)
    src, site, letter = job["source"], job["site"], job["letter"]
    if not supports_lm(c) or not 0 <= src < len(seq) or not 0 <= site < len(seq):
        raise ValueError("Choose a source and receiving position")
    if (causal and src > site) or (not causal and src == site):
        raise ValueError("The changed source must be visible to the receiving position")
    if letter not in set(CANON + seq[src]) or len(letter) != 1:
        raise ValueError("Select one comparison residue")
    model, folder = load_model(key, dev)
    mode = "after" if causal else "mask"
    order = job["direction"]
    vocab, ids, off, pos = experiment_input(c, folder, model, seq, order, site, mode)
    alt_seq = seq[:src] + letter + seq[src+1:]
    _, alt_ids, alt_off, alt_pos = experiment_input(c, folder, model, alt_seq, order, site, mode)
    changed_ids = [i for i, (x, y) in enumerate(zip(ids, alt_ids)) if x != y]
    if (alt_off, alt_pos, len(alt_ids)) != (off, pos, len(ids)) or changed_ids != ([] if letter == seq[src] else [off+src]):
        raise ValueError("Expected one aligned token difference or a no-change control")
    mods = branches(model, kind)
    if len(mods) != c["depth"]:
        raise ValueError("Incomplete block list")
    vmods = value_modules(model, kind)
    if len(vmods) != len(mods):
        raise ValueError("Missing paired value projection")
    start = time.monotonic()

    def capture(tokens):
        # Keep receiver rows only for branch tensors. Never mix in the intact model view.
        attention, mlp, tails, handles = [], [], [], []
        values = []
        def record_values(mod, args, output):
            values.append(to_numpy(unpack_values(output, kind)[0]))
        def receiver_row(output):
            tensor = output[0] if isinstance(output, tuple) else output
            return tensor[0, pos].detach().clone()
        def record_a(mod, args, output):
            attention.append(receiver_row(output))
        def record_m(mod, args, output):
            mlp.append(receiver_row(output))
        def before_final(mod, args):
            tails.append(args[0].detach())
        norm = final_norm_module(model, kind)
        x = torch.tensor([tokens], dtype=torch.long, device=dev)
        try:
            handles.append(norm.register_forward_pre_hook(before_final))
            for vm in vmods:
                handles.append(vm.register_forward_hook(record_values))
            for a, ml, _ in mods:
                handles.append(a.register_forward_hook(record_a))
                handles.append(ml.register_forward_hook(record_m))
            logits, states, att, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=True)
        finally:
            for handle in handles:
                handle.remove()
        if len(tails) != 1 or len(states) != len(mods)+1 or len(attention) != len(mods) or len(mlp) != len(mods):
            raise RuntimeError("Expected one capture per block and one final stack normalization")
        if att is None or len(att) != len(mods) or len(values) != len(mods):
            raise RuntimeError("One receiver row and one set of values per layer are required")
        route = [(to_numpy(t[0, :, pos, :].T).copy(), v) for t,v in zip(att, values)]
        raw = tuple(states[:-1]) + (tails[0],)
        at_site = torch.stack([state[0, pos] for state in raw])
        lens = model.lm_head(norm(at_site))
        if not torch.allclose(lens[-1], logits[0, pos], atol=2.e-4, rtol=2.e-4) or not torch.isfinite(lens).all():
            raise ValueError("Invalid intermediate readout or final logit reconstruction")
        lens[-1] = logits[0, pos]
        return (np.stack([to_numpy(state[0]) for state in raw]), to_numpy(torch.stack(attention)),
                to_numpy(torch.stack(mlp))), to_numpy(lens).tolist(), route

    with torch.inference_mode():
        b, logits0, r0 = capture(ids)
        a, logits1, r1 = capture(alt_ids)
        effects = paired_metrics(b, a, off+src, pos, causal)
        split = split_attention_changes(b, a, r0, r1, mods, kind, effects)
    if not changed_ids and (np.max(effects["rms"]) > 2.e-5 or not np.allclose(logits0, logits1, atol=2.e-5, rtol=2.e-5)):
        raise RuntimeError("The identity control changed the model output")
    return dict(checkpoint=c["repo"], revision=c["rev"], mode=mode, direction=order,
                sequence=seq, comparison=alt_seq, source=src, query=site, letter=letter, offset=off,
                observed=seq[site+int(causal):site+int(causal)+1] or None, identity=not changed_ids,
                inputIds=ids, comparisonIds=alt_ids, effects=effects, messageChange=split, vocab=vocab,
                logits=logits0, changedLogits=logits1, time=datetime.now(timezone.utc).isoformat(),
                elapsed=round(time.monotonic()-start, 3),
                units="Positions are zero-based in model order. Effects include all tokens, with token offset. Depth 0 = embedding. Branch arrays begin at block 1.",
                method="Paired input replacement. RMS across channels before stack normalization. Carry, attention and MLP project the three delta vectors onto the unit output delta divided by sqrt(width). A zero direction is undefined. Intermediate logits use the final norm and head. Only the last row is a prediction.")

def prediction_trace(job):
    """Trace only the actual prediction context. No arrays are borrowed from the intact run.
    Sender indices include tokenizer boundary tokens. Row k links H[k] to the attention
    addition within block k+1. The MLP and residual stream remain position-local.
    """
    import torch, transformers
    key, dev, seq, site, which = (job[k] for k in ("key","device","seq","site","which"))
    c = CAT[key]
    kind, causal = c["kind"], is_causal(c)
    if not supports_lm(c) or not -1 <= which < c["heads"] or not 0 <= site < len(seq):
        raise ValueError("Invalid trace selector")
    model, folder = load_model(key, dev)
    vocab, ids, off, pos = experiment_input(c,folder,model,seq,job["direction"],site,"after" if causal else "mask")
    x = torch.tensor([ids],device=dev)
    norm = final_norm_module(model,kind)
    mods = branches(model,kind)
    values, attention, mlp, channels, raw, handles = [], [], [], [], [], []
    def capture_v(mod,args,out):
        values.append(unpack_values(out,kind)[0].detach())
    def capture_a(mod,args,out):
        attention.append(out[0,pos].detach().float().clone())
    def capture_m(mod,args,out):
        y = out[0] if isinstance(out,tuple) else out
        mlp.append(y[0,pos].detach().float().clone())
        if not is_moe(c):
            channels.append(args[0][0,pos].detach().float().clone())
    def before_norm(mod,args):
        raw.append(args[0][0,pos].detach().float().clone())
    with torch.inference_mode():
        try:
            handles.append(norm.register_forward_pre_hook(before_norm))
            for v,(a,f,_) in zip(value_modules(model,kind),mods):
                handles += [v.register_forward_hook(capture_v), a.register_forward_hook(capture_a),
                            f.register_forward_hook(capture_m)]
            logits, states, att, _ = forward_traced(model,c,x,torch.ones_like(x))
        finally:
            for handle in handles:
                handle.remove()
        if len(raw)!=1 or len(states)!=c["depth"]+1 or any(len(z)!=c["depth"] for z in (mods, values, attention, mlp, att)):
            raise ValueError("Incomplete context trace")
        h = torch.stack([t[0,pos].float() for t in states[:-1]] + raw)
        aout, fout = torch.stack(attention), torch.stack(mlp)
        mid = h[:-1]+aout
        def verify(found,expected,label,tol=4e-4):
            if found.shape != expected.shape or not torch.allclose(found,expected,rtol=1.5e-4,atol=tol):
                raise ValueError("Trace failed "+label+" reconstruction")
            return float((found-expected).abs().max())
        closure = verify(mid+fout,h[1:],"residual")
        # A logit lens, not a trained intermediate classifier. Use the actual final logits.
        scores = model.lm_head(norm(h)).float()
        score_error = verify(scores[-1],logits[0,pos].float(),"readout")
        scores[-1] = logits[0,pos].float()
        final_state = h[-1]
        final_state_norm = final_state.norm().clamp_min(1.e-12)
        representation_stats = []
        for state in h:
            state_norm = state.norm().clamp_min(1.e-12)
            representation_stats.append(dict(
                cosineToFinal=float(torch.dot(state, final_state) / (state_norm * final_state_norm)),
                normRatioToFinal=float(state_norm / final_state_norm)))
        mid_scores = None if kind=="progen" else model.lm_head(norm(mid)).float().tolist()
        rows = []
        for k,(proj,_,_) in enumerate(mods):
            a = att[k][0,:,pos,:].float().T.contiguous()
            if a.shape!=(len(ids),c["heads"]) or float(a.min()) < -1e-7:
                raise ValueError("Incorrect token or head layout")
            row_error = verify(a.sum(0),torch.ones_like(a[0]),"attention",2e-5)
            w = out_matrix(proj,kind)
            v = expand_values(values[k],c["heads"],w.shape[0])
            pieces = a[...,None] * v
            total = pieces.flatten(1) @ w
            bias = proj.bias.float() if getattr(proj,"bias",None) is not None else torch.zeros_like(aout[k])
            err = verify(total.sum(0)+bias,aout[k],"attention output")
            if which<0:
                msgs,weights = total,a.mean(1)
            else:
                msgs = pieces[:,which] @ w.reshape(c["heads"],v.shape[-1],-1)[which]
                weights = a[:,which]
            mag = msgs.norm(dim=1)
            mass = mag.sum()
            share = mag / mass.clamp_min(1e-24)
            # Signed components are in hidden-space L2 units, along the full block update.
            delta = h[k+1]-h[k]
            size = delta.norm()
            axis = delta/size.clamp_min(1.e-24)
            signed = msgs @ axis
            other = float((total.sum(0)-msgs.sum(0)) @ axis) if which>=0 else 0.
            b_proj, f_proj = float(bias @ axis),float(fout[k] @ axis)
            balance = abs(float(signed.sum())+other+b_proj+f_proj-float(size))
            if balance>0.001+float(size)*1.e-4:
                raise ValueError("Signed branch balance failed")
            row = dict(attention=weights.tolist(),magnitude=mag.tolist(),share=share.tolist(),
                       projection=signed.tolist(),mass=float(mass),attentionL2=float(aout[k].norm()),
                       mlpL2=float(fout[k].norm()),updateL2=float(size),mlpProjection=f_proj,
                       otherHeadsProjection=other,biasProjection=b_proj,closure=balance,
                       rowError=row_error,messageError=err,
                       headEntropyBits=(-(a*a.clamp_min(1.e-30).log2()).sum(0)).tolist())
            rows.append(row)
        target = site+int(causal)
        return dict(format=12,model=key,checkpoint=c["repo"],revision=c["rev"],
            weightsSHA256=c["sha256"][c["weights"]],time=datetime.now(timezone.utc).isoformat(),
            torch=torch.__version__,transformers=transformers.__version__,device=dev,
            sequence=seq,order=job["direction"],site=site,which=which,readIndex=pos,offset=off,
            inputIds=ids,tokenLabels=[vocab[i] for i in ids],causal=causal,
            observed=seq[target:target+1] or None,targetPosition=target+1,
            vocab=vocab,logits=scores.tolist(),midLogits=mid_scores,rows=rows,
            residuals=h.tolist(),mlpChannels=[z.tolist() for z in channels],
            representationStats=representation_stats,
            residualError=closure,readoutError=score_error,
            methods=dict(indices="site, readIndex, which and array indices zero-based in model order. which=-1 sums heads. targetPosition one-based.",
            context="causal prefix through query" if causal else "query masked, both flanks",
            readout="Final row uses model logits. Earlier rows and midLogits apply the final normalization and output head as a logit lens.",
            share="L2 of selected projected message / sum over all model tokens in this head scope. All zero if mass is zero. No output bias in messages.",
            projection="Dot with unit direction of the query's full post-block minus pre-block residual. All heads plus shared bias plus MLP sum to updateL2. Zero if direction undefined.",
            units="Raw residual vectors before final stack norm. MLP channels are inputs to the output projection. Absent for mixture-of-experts blocks."))

def edge_test(job):
    """Paired, deterministic intervention on one projected source→query message.
    Exact same model input for the decomposition, baseline, and changed run.
    """
    import torch
    key, dev, seq = job["key"], job["device"], job["seq"]
    c = CAT[key]
    kind, causal = c["kind"], is_causal(c)
    site, block, src, head = (job[x] for x in ("site", "block", "source", "which"))
    if not supports_lm(c) or not 1 <= block <= c["depth"] or not -1 <= head < c["heads"]:
        raise ValueError("Select a model with a language head and a valid block")
    if not 0 <= site < len(seq) or not 0 <= src < len(seq) or (causal and src > site):
        raise ValueError("Source must be in the model context")
    model, folder = load_model(key, dev)
    vocab, ids, off, pos = experiment_input(c, folder, model, seq, job["direction"], site, "after" if causal else "mask")
    x = torch.tensor([ids], device=dev)
    proj = branches(model, kind)[block-1][0]
    value = value_modules(model, kind)[block-1]
    def collect(mod, args, y):
        captured.append(unpack_values(y, kind)[0].detach())
    captured, outputs = [], []
    def record(mod, args, y):
        outputs.append(y[0].detach())
    def paired_pass(hooks, with_attentions=False):
        # The API returns a normalized last state. Compare the raw residuals at every depth.
        tail = []
        def record_last(module, args):
            tail.append(args[0].detach())
        try:
            hooks.append(final_norm_module(model, kind).register_forward_pre_hook(record_last))
            out, hidden, att, _ = forward_traced(model, c, x, torch.ones_like(x),need_attentions=with_attentions)
            if len(tail) != 1 or len(hidden) != c["depth"] + 1:
                raise RuntimeError("The paired pass could not capture the residual stream")
            return out[0, pos].float(), tuple(hidden[:-1]) + (tail[0],), att
        finally:
            for h in hooks:
                h.remove()
    with torch.inference_mode():
        base, before, aa = paired_pass([value.register_forward_hook(collect), proj.register_forward_hook(record)], True)
        if len(captured) != 1 or len(outputs) != 1:
            raise RuntimeError("The chosen projection must run exactly once")
        a = aa[block-1][0, :, pos, :].float().T
        w = out_matrix(proj, kind)
        v = expand_values(captured[0], a.shape[-1], w.shape[0])
        if a.shape[-1] != c["heads"] or v.shape[0] != len(ids):
            raise ValueError("Misaligned attention head or position")
        if not torch.allclose(a.sum(0), torch.ones_like(a[0]), atol=2.e-4):
            raise ValueError("Edge row failed normalization")
        pieces = a[..., None] * v
        all_messages = pieces.flatten(1) @ w
        reconstructed = all_messages.sum(0)
        if getattr(proj, "bias", None) is not None:
            reconstructed += proj.bias.float()
        err = float((reconstructed - outputs[0][pos]).abs().max())
        if not torch.allclose(outputs[0][pos].float(), reconstructed, rtol=2.e-4, atol=2.e-4):
            raise RuntimeError("The requested edge could not be verified")
        if head >= 0:
            keep = torch.arange(c["heads"], device=dev) == head
            pieces = pieces * keep[None, :, None]
        contrib = pieces.flatten(1) @ w if head >= 0 else all_messages
        delta = contrib[off+src]
        # Per-head vectors of the *same* edge. Their norms need not add.
        terms = a[off+src, :, None] * v[off+src]
        components = torch.bmm(terms.unsqueeze(1), w.reshape(a.shape[1], terms.shape[-1], -1)).squeeze(1)
        if not torch.allclose(components.sum(0), all_messages[off+src], atol=2.e-4, rtol=2.e-4):
            raise ValueError("Head contributions failed to reconstruct the selected message")
        component_norms = components.norm(dim=-1)
        component_net = components.sum(0)
        head_projections = (components @ component_net) / component_net.norm().clamp_min(1.e-12)
        patch_letter = job.get("patchLetter")
        patch_mode = job.get("patchMode", "value_only")
        if patch_mode not in ("value_only", "full_row"):
            raise ValueError("Patch mode must be value_only or full_row")
        patch_delta = None
        patch_sequence = None
        patch_simplex = None
        if patch_letter:
            if not isinstance(patch_letter, str) or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]", patch_letter):
                raise ValueError("Counterfactual patch residue must be one canonical amino acid")
            if patch_letter == seq[src]:
                raise ValueError("Choose a different source residue for counterfactual patching")
            if not causal and src == site:
                raise ValueError("A masked query token cannot be used as a counterfactual source")
            patch_sequence = seq[:src] + patch_letter + seq[src+1:]
            _, patch_ids, patch_off, patch_pos = experiment_input(c, folder, model, patch_sequence,
                                                                  job["direction"], site, "after" if causal else "mask")
            if (patch_off, patch_pos, len(patch_ids)) != (off, pos, len(ids)):
                raise ValueError("Counterfactual patch changed token alignment")
            old_x = x
            x = torch.tensor([patch_ids], device=dev)
            patch_values, patch_outputs = [], []
            def collect_patch(mod, args, y):
                patch_values.append(unpack_values(y, kind)[0].detach())
            def record_patch(mod, args, y):
                patch_outputs.append(y[0].detach())
            try:
                _, _, patch_att = paired_pass([value.register_forward_hook(collect_patch),
                                               proj.register_forward_hook(record_patch)], True)
            finally:
                x = old_x
            if len(patch_values) != 1 or len(patch_outputs) != 1 or patch_att is None:
                raise RuntimeError("Counterfactual patch capture was incomplete")
            a_patch = patch_att[block-1][0, :, pos, :].float().T
            v_patch = expand_values(patch_values[0], a_patch.shape[-1], w.shape[0])
            if patch_mode == "value_only":
                value_delta = a[off+src, :, None] * (v_patch[off+src] - v[off+src])
                if head >= 0:
                    value_delta = value_delta * keep[:, None]
                patch_delta = value_delta.reshape(-1) @ w
                patch_simplex = True
            else:
                patched_attention = a.clone()
                patched_values = v.clone()
                if head >= 0:
                    patched_attention[:, head] = a_patch[:, head]
                    patched_values[:, head] = v_patch[:, head]
                else:
                    patched_attention = a_patch
                    patched_values = v_patch
                patched_row = (patched_attention * patched_values).reshape(len(ids), -1) @ w
                patch_delta = patched_row.sum(0) - all_messages.sum(0)
                patch_simplex = bool(torch.allclose(patched_attention.sum(0), torch.ones_like(a[0]), atol=2.e-4))
        del aa
        def subtract(mod, args, y):
            y = y.clone()
            if patch_delta is None:
                y[0, pos] -= delta.to(y)
            else:
                y[0, pos] += patch_delta.to(y)
            return y
        alt, after, altered_attention = paired_pass([proj.register_forward_hook(subtract)])
        del altered_attention
        rms, relative = [], []
        # This is finite-difference propagation measured by rerunning the whole network.
        # Save all positions including special tokens. The UI displays the residue subset.
        for h0, h1 in zip(before, after):
            v0, v1 = h0[0].float(), h1[0].float()
            change = (v1-v0).norm(dim=-1)
            rms.append(change / math.sqrt(v0.shape[-1]))
            relative.append(change / v0.norm(dim=-1).clamp_min(1e-12))
        rms, relative = torch.stack(rms), torch.stack(relative)
        prior = float(rms[:block].max())
        outside = torch.cat((rms[block, :pos], rms[block, pos+1:]))
        untouched = float(outside.max()) if outside.numel() else 0.
        future_leak = float(rms[:, :pos].max()) if causal and pos else 0.
        if not torch.isfinite(relative).all() or max(prior, untouched, future_leak) > 2.e-5:
            raise RuntimeError("Unexpected change outside the allowed intervention context")
        propagation = dict(rms=rms.tolist(), relative=relative.tolist(), priorMaxRMS=prior,
                           otherSitesAtBlockMaxRMS=untouched, earlierCausalMaxRMS=future_leak if causal else None,
                           axes=["embedding then post-block residuals before stack normalization", "inputIds"],
                           definition="RMS over hidden channels and L2 change divided by baseline L2")
        if not torch.isfinite(alt).all() or not torch.isfinite(base).all():
            raise ValueError("Nonfinite readout")
        def depth_readout(states, final):
            at_site = torch.stack([state[0,pos] for state in states])
            scores = model.lm_head(final_norm_module(model,kind)(at_site)).float()
            if not torch.allclose(scores[-1], final, atol=4e-4, rtol=2e-5):
                raise ValueError("Intervention readout reconstruction failed")
            scores[-1] = final
            return scores
        baseline_lens = depth_readout(before,base)
        removed_lens = depth_readout(after,alt)
        if not torch.allclose(baseline_lens[:block],removed_lens[:block],atol=2e-5,rtol=2e-5):
            raise ValueError("Readout changed before the intervention")
        depth_scores = dict(baseline=baseline_lens.tolist(),removed=removed_lens.tolist(),
            methods="Final points use model outputs. Earlier rows are a logit lens on the receiving position. Row zero is the embedding.")
        # Optional matched mediation control. Intervene at one query and hold only its
        # same-block MLP output fixed. All later computations run normally.
        replay = None
        if job.get("replay"):
            if patch_delta is not None:
                raise ValueError("MLP replay is only defined for zero-ablation. Run the counterfactual patch without replay.")
            if kind=="progen":
                raise ValueError("Parallel attention and MLP have no within-block serial path")
            mlp_mod = branches(model,kind)[block-1][1]
            captured_mlp = []
            def hold(mod,args,out):
                t = out[0] if isinstance(out,tuple) else out
                if t.ndim!=3 or t.shape[1]!=len(ids):
                    raise ValueError("Unexpected MLP layout")
                if not captured_mlp:
                    captured_mlp.append(t[0,pos].clone())
                z = t.clone()
                z[0,pos] = captured_mlp[0]
                return (z,)+out[1:] if isinstance(out,tuple) else z
            sham, sham_states, sham_att = paired_pass([mlp_mod.register_forward_hook(hold)])
            del sham_att, sham_states
            if len(captured_mlp)!=1 or not torch.allclose(sham,base,rtol=1.e-5,atol=2.e-4):
                raise RuntimeError("The identity MLP replay failed")
            clamped, clamped_states, clamped_att = paired_pass([proj.register_forward_hook(subtract),
                                                                mlp_mod.register_forward_hook(hold)])
            del clamped_att
            # At the held block the only remaining change must be minus the chosen message.
            actual = clamped_states[block][0,pos].float() - before[block][0,pos].float()
            if not torch.allclose(actual,-delta,atol=5.e-4,rtol=1.e-4):
                raise RuntimeError("Message subtraction and held MLP did not close")
            response = after[block][0,pos].float()-clamped_states[block][0,pos].float()
            held_lens = depth_readout(clamped_states,clamped)
            if not torch.allclose(baseline_lens[:block],held_lens[:block],atol=2e-5,rtol=2e-5):
                raise ValueError("Held MLP changed earlier readouts")
            depth_scores["held"] = held_lens.tolist()
            replay = dict(heldLogits=clamped.tolist(),shamLogits=sham.tolist(),
                          shamMaxAbs=float((sham-base).abs().max()),
                          closureMaxAbs=float((actual+delta).abs().max()),
                          mlpResponseL2=float(response.norm()),
                          definition="Subtract the same message and replace only this receiver's MLP output at this block with its original vector. Downstream layers run again. Sham replays an unchanged vector without deleting an edge.")
        mag = contrib.norm(dim=-1)
        return dict(checkpoint=c["repo"], revision=c["rev"], sequence=seq, order=job["direction"],
                    block=block, source=src+1, query=site+1, head=head+1 if head>=0 else "all",
                    context="causal prefix" if causal else "masked query", inputIds=ids, offset=off,
                    positions="one-based in model order", observed=seq[site+int(causal):site+int(causal)+1] or None,
                    weights=(a[:, head] if head >= 0 else a.mean(1)).tolist(),
                    norms=mag.tolist(), contribution=delta.tolist(), reconstructionMaxAbs=err,
                    messageNormByHead=component_norms.tolist(), alignmentByHead=head_projections.tolist(),
                    allHeadNorm=float(component_net.norm()), headSumNorm=float(component_norms.sum()),
                    attentionByHead=a[off+src].tolist(), vocab=vocab, baseline=base.tolist(), removed=alt.tolist(),
                    propagation=propagation,replay=replay,depthScores=depth_scores,
                    patchedMessage=None if patch_delta is None else patch_delta.tolist(),
                    patchLetter=patch_letter, patchMode=patch_mode if patch_delta is not None else None,
                    patchSimplexPreserved=patch_simplex, patchedSequence=patch_sequence,
                    causalMethod=("Counterfactual value-only patch: clean attention weights are retained and only the selected source value is replaced" if patch_delta is not None and patch_mode == "value_only" else
                                  "Counterfactual full-row patch: the selected query row is replaced with the substituted-source row" if patch_delta is not None else
                                  "Zero-ablation: clean source message is subtracted at the clean query"),
                    operation=(("replace the selected source value while retaining clean attention weights" if patch_mode == "value_only" else
                                "replace the selected query attention/value row with the counterfactual row") if patch_delta is not None else
                               "subtract one projected value message at one query, retain softmax and shared bias"),
                    device=dev, time=datetime.now(timezone.utc).isoformat())

def query_model(job):
    import torch
    key = job["key"]
    c = CAT[key]
    validate_probe(job, c)
    kind = c["kind"]
    causal = is_causal(c)
    seq, site, mode, dev = job["seq"], job["site"], job["mode"], job["device"]
    direction = job.get("direction", "nc")
    scope = job.get("scope", "site")
    alpha = float(job.get("alpha", 0.0))
    expert_id = int(job.get("expert", 0))
    model, folder = load_model(key, dev)
    vocab, ids, offset, pos = experiment_input(c, folder, model, seq, direction, site, mode)
    target = site + int(causal)
    x = torch.tensor([ids], dtype=torch.long, device=dev)
    blocks = branches(model, kind)
    attn, mlp, _ = blocks[job["block"] - 1]
    norm = final_norm_module(model, kind)
    signal = {}
    expert_rows = {}
    if attn.weight.shape[0 if kind == "gpt" else 1] % c["heads"]:
        raise ValueError("Incompatible output projection shape")
    head_width = attn.weight.shape[0 if kind == "gpt" else 1] // c["heads"]

    def forward(omit, capture_dla=False):
        handles, hits, attn_pos_deltas, mlp_pos_deltas = [], [], [], []

        def scale_columns(start, end, factor):
            def hook(module, args):
                v = args[0].clone()
                if not 0 <= start < end <= v.shape[-1]:
                    raise ValueError("Component width mismatch")
                if scope == "site" and v.ndim >= 3:
                    v = v.clone()
                    v[0, pos, start:end] = v[0, pos, start:end] * factor
                else:
                    v[..., start:end] = v[..., start:end] * factor
                hits.append(1)
                return (v,) + args[1:]
            return hook

        def capture_expert_routes(module, args):
            """Mirror Mixtral's deterministic dispatch to recover row identities.

            Expert modules receive a compact 2-D routed-token tensor, so their
            forward hook has no sequence index.  Recomputing the gate/top-k on
            the block input lets the hook scale only the selected residue row.
            """
            import torch.nn.functional as F
            hidden = args[0]
            if hidden.ndim != 3 or hidden.shape[0] != 1:
                raise ValueError("Unexpected Mixtral MoE input layout")
            flat = hidden.reshape(-1, hidden.shape[-1])
            gate = module.gate(flat)
            top_k = int(getattr(module, "top_k", getattr(module, "num_experts_per_tok", 2)))
            num_experts = int(getattr(module, "num_experts", len(module.experts)))
            _, selected = torch.topk(torch.softmax(gate.float(), dim=-1), top_k, dim=-1)
            dispatch = F.one_hot(selected, num_classes=num_experts).permute(2, 1, 0)
            expert_rows.clear()
            for expert_idx in range(num_experts):
                _, rows = torch.where(dispatch[expert_idx])
                expert_rows[expert_idx] = rows

        def scale_branch(factor, routed_rows=None):
            def hook(module, args, out):
                hits.append(1)
                if scope == "site":
                    t = out[0] if isinstance(out, tuple) else out
                    if getattr(t, "ndim", 0) == 3:
                        z = t.clone()
                        z[0, pos] = z[0, pos] * factor
                        return (z,) + out[1:] if isinstance(out, tuple) else z
                    if routed_rows is not None and getattr(t, "ndim", 0) == 2:
                        rows = routed_rows.get(expert_id)
                        if rows is None or rows.numel() != t.shape[0]:
                            raise RuntimeError("Expert dispatch alignment failed")
                        z = t.clone()
                        z[rows == pos] = z[rows == pos] * factor
                        return (z,) + out[1:] if isinstance(out, tuple) else z
                return _scale_output(out, factor)
            return hook

        if capture_dla:
            for a_proj, m_proj, _ in blocks:
                if a_proj is not None:
                    def rec_a(mod, args, out):
                        t = out[0] if isinstance(out, tuple) else out
                        attn_pos_deltas.append(t[0, pos].detach().clone())
                    handles.append(a_proj.register_forward_hook(rec_a))
                if kind == "progen" and m_proj is not None:
                    def rec_m(mod, args, out):
                        t = out[0] if isinstance(out, tuple) else out
                        mlp_pos_deltas.append(t[0, pos].detach().clone())
                    handles.append(m_proj.register_forward_hook(rec_m))

        if omit == "none" and job["remove"] != "none":
            what = job["remove"]
            def before(mod, args):
                v = args[0][0, pos]
                if what == "head":
                    w = head_width
                    a = job["head"] * w
                    y = v[a:a + w].float().norm()
                else:
                    y = v[job["unit"]]
                signal.update(kind=what, value=y.item())
            def after(mod, args, out):
                t = out[0] if isinstance(out, tuple) else out
                val = t[0, pos].float().norm().item() if t.ndim == 3 else t.float().norm().item()
                signal.update(kind=what, value=val)
            if what == "mlp":
                handles.append(mlp.register_forward_hook(after))
            elif what == "expert":
                exp_mod = model.model.layers[job["block"] - 1].block_sparse_moe.experts[expert_id]
                handles.append(model.model.layers[job["block"] - 1].block_sparse_moe.register_forward_pre_hook(capture_expert_routes))
                handles.append(exp_mod.register_forward_hook(after))
            else:
                handles.append((attn if what == "head" else mlp).register_forward_pre_hook(before))

        if omit == "head":
            w = head_width
            a = job["head"] * w
            handles.append(attn.register_forward_pre_hook(scale_columns(a, a + w, alpha)))
        elif omit == "unit":
            u = job["unit"]
            handles.append(mlp.register_forward_pre_hook(scale_columns(u, u + 1, alpha)))
        elif omit == "mlp":
            handles.append(mlp.register_forward_hook(scale_branch(alpha)))
        elif omit == "expert":
            moe_block = model.model.layers[job["block"] - 1].block_sparse_moe
            exp_mod = moe_block.experts[expert_id]
            handles.append(moe_block.register_forward_pre_hook(capture_expert_routes))
            handles.append(exp_mod.register_forward_hook(scale_branch(alpha, expert_rows)))

        try:
            logits_t, h_states, _, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=False, need_router=False)
        finally:
            for h in handles:
                h.remove()
        if omit != "none" and omit != "expert" and len(hits) != 1:
            raise RuntimeError("The selected projection did not execute exactly once")
        states = torch.stack([h[0, pos] for h in h_states])
        if len(states) != len(blocks) + 1:
            raise RuntimeError("Unexpected number of residual states")
        # A logit lens is most interpretable when its geometric distance from the
        # final residual stream is visible.  Cosine similarity is invariant to
        # scale, while the norm ratio exposes large final-normalization shifts.
        final_state = states[-1]
        final_norm_value = final_state.norm().clamp_min(1e-12)
        representation_stats = []
        for state in states:
            state_norm = state.norm().clamp_min(1e-12)
            representation_stats.append(dict(
                cosineToFinal=float(torch.dot(state, final_state) / (state_norm * final_norm_value)),
                normRatioToFinal=float(state_norm / final_norm_value)))
        lens = model.lm_head(norm(states[:-1]))
        final = logits_t[0, pos]
        scores = torch.cat((lens, final[None]), dim=0)
        if scores.shape[1] != len(vocab) or not torch.isfinite(scores).all():
            raise ValueError("Invalid token logits")
        dla_attn = dla_mlp = interaction = None
        if capture_dla and len(attn_pos_deltas) == len(blocks):
            if kind == "progen" and len(mlp_pos_deltas) == len(blocks):
                a_states = torch.stack([states[i] + attn_pos_deltas[i] for i in range(len(blocks))])
                m_states = torch.stack([states[i] + mlp_pos_deltas[i] for i in range(len(blocks))])
                da_t = model.lm_head(norm(a_states)) - scores[:-1]
                dm_t = model.lm_head(norm(m_states)) - scores[:-1]
                da, dm = to_numpy(da_t), to_numpy(dm_t)
                interaction_t = scores[1:] - scores[:-1] - da_t - dm_t
                interaction = to_numpy(interaction_t)
            else:
                mid_states = torch.stack([states[i] + attn_pos_deltas[i] for i in range(len(blocks))])
                mid_logits = model.lm_head(norm(mid_states))
                da_t = mid_logits - scores[:-1]
                dm_t = scores[1:] - mid_logits
                da, dm = to_numpy(da_t), to_numpy(dm_t)
                interaction = None
            dla_attn = [[round(float(v), 4) for v in row] for row in da]
            dla_mlp = [[round(float(v), 4) for v in row] for row in dm]
        return (to_numpy(scores).tolist(), dla_attn, dla_mlp,
                None if interaction is None else [[round(float(v), 4) for v in row] for row in interaction],
                representation_stats)

    with torch.inference_mode():
        baseline, dla_attn, dla_mlp, interaction, representation_stats = forward("none", capture_dla=True)
        alt = forward(job["remove"], capture_dla=False)[0] if job["remove"] != "none" else None
    return dict(mode=mode, site=site, position=target + 1, observed=seq[target] if target < len(seq) else None,
                signal=signal or None, vocab=vocab, ids=ids, readIndex=pos, logits=baseline, ablated=alt,
                dlaAttn=dla_attn, dlaMlp=dla_mlp, logitLensAttn=dla_attn, logitLensMlp=dla_mlp,
                logitLensInteraction=interaction,
                representationStats=representation_stats,
                dlaDefinition="Logit-lens branch delta after the model's final normalization and output head. It is not linear DLA.",
                alpha=alpha, expert=expert_id + 1, scope=scope,
                block=job["block"], intervention=job["remove"], head=job["head"] + 1, unit=job["unit"] + 1,
                direction=direction, time=datetime.now(timezone.utc).isoformat())

def head_sweep(job):
    """Live causal impact sweep: zero-ablate every attention head in the active block and compute JSD & delta-P(focus)."""
    import torch, numpy as np
    key = job["key"]
    c = CAT[key]
    if not supports_lm(c):
        raise ValueError("Head impact sweep requires an ESM encoder or causal decoder")
    kind, causal = c["kind"], is_causal(c)
    seq, site, dev = job["seq"], int(job["site"]), job["device"]
    block = max(1, min(c["depth"], int(job["block"])))
    mode = job.get("mode") or ("after" if causal else "mask")
    direction = job.get("direction", "nc")
    scope = job.get("scope", "site")
    if scope not in ("site", "all"):
        raise ValueError("Sweep scope must be site or all")
    focus_aa = job.get("focus")
    temp = max(0.05, min(3.0, float(job.get("temperature", 1.0))))
    model, folder = load_model(key, dev)
    vocab, ids, offset, pos = experiment_input(c, folder, model, seq, direction, site, mode)
    x = torch.tensor([ids], dtype=torch.long, device=dev)
    aa_ids = [vocab.index(a) for a in CANON]
    focus_idx = CANON.index(focus_aa) if (focus_aa and focus_aa in CANON) else None
    attn_proj = branches(model, kind)[block - 1][0]
    if attn_proj is None:
        raise ValueError("Attention output projection unavailable for head sweep")
    n_heads = c["heads"]
    head_w = attn_proj.weight.shape[0 if kind == "gpt" else 1] // n_heads

    def _probs(logits_1d):
        arr = logits_1d.astype(np.float64) / temp
        arr -= arr.max()
        p = np.exp(arr)
        return p / p.sum()

    def _jsd(p, q):
        m = 0.5 * (p + q)
        def h(v):
            return float(-(v * np.log2(np.clip(v, 1e-30, 1.0))).sum())
        return max(0.0, h(m) - 0.5 * (h(p) + h(q)))

    t0 = time.monotonic()
    results = []
    with torch.inference_mode():
        base_logits, _, _, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=False, need_router=False)
        p0 = _probs(to_numpy(base_logits[0, pos, aa_ids]))
        if focus_idx is None:
            focus_idx = int(np.argmax(p0))
        for h_i in range(n_heads):
            start = h_i * head_w
            calls = []
            def make_hook(s0, s1):
                def hook(mod, args):
                    v = args[0].clone()
                    calls.append(True)
                    if scope == "site" and v.ndim >= 3:
                        v[0, pos, s0:s1] = 0.0
                    else:
                        v[..., s0:s1] = 0.0
                    return (v,) + args[1:]
                return hook
            handle = attn_proj.register_forward_pre_hook(make_hook(start, start + head_w))
            try:
                l_ab, _, _, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=False, need_router=False)
            finally:
                handle.remove()
            if len(calls) != 1:
                raise RuntimeError("The head intervention did not run exactly once")
            p1 = _probs(to_numpy(l_ab[0, pos, aa_ids]))
            results.append(dict(head=h_i, jsd=_jsd(p0, p1),
                                deltaFocus=float(p1[focus_idx] - p0[focus_idx]),
                                topAfter=CANON[int(np.argmax(p1))]))
    results.sort(key=lambda d: d["jsd"], reverse=True)
    return dict(block=block, site=site, scope=scope, focus=CANON[focus_idx], baseProb=round(float(p0[focus_idx]), 5),
                heads=results, elapsed=round(time.monotonic() - t0, 3),
                method="Zero-ablation at the selected query site" if scope == "site" else "Block-wide zero-ablation")

def generate_sequence(job):
    import torch, numpy as np
    key, seq, dev = job["key"], job["seq"], job["device"]
    c = CAT[key]
    if not supports_lm(c):
        raise ValueError("Interactive generation requires an ESM encoder or causal decoder")
    causal = is_causal(c)
    direction = job.get("direction", "nc")
    site = int(job.get("site", 0))
    steps = max(1, min(16, int(job.get("steps", 5))))
    forced_aa = job.get("forcedAA")
    temp = max(0.05, min(3.0, float(job.get("temperature", 1.0))))
    top_p = max(0.05, min(1.0, float(job.get("topP", 1.0))))
    top_k = max(1, min(20, int(job.get("topK", 20))))
    model, folder = load_model(key, dev)
    vocab = vocabulary(c, folder, model)
    aa_ids = [vocab.index(a) for a in CANON]
    seed = int(job.get("seed", 7))
    rng = np.random.default_rng(seed)

    def sample_from_logits(logits_20, force=None):
        arr = logits_20.astype(np.float64) / temp
        arr -= arr.max()
        p = np.exp(arr)
        p /= p.sum()
        ent = float(-(p * np.log2(np.clip(p, 1e-30, 1.0))).sum())
        if force and force in CANON:
            chosen = CANON.index(force)
            return CANON[chosen], round(float(p[chosen]), 4), round(ent, 3)
        order = np.argsort(-p, kind="stable")[:top_k]
        cum = np.cumsum(p[order])
        cut = int(np.searchsorted(cum, top_p)) + 1
        keep = order[:max(1, min(cut, len(order)))]
        sub = p[keep]
        sub /= sub.sum()
        chosen = int(rng.choice(keep, p=sub))
        return CANON[chosen], round(float(p[chosen]), 4), round(ent, 3)

    with torch.inference_mode():
        if causal:
            ids, offset = tokenize(c, folder, seq, direction)
            prefix_ids = ids[:offset + site + 1]
            prefix_seq = seq[:site + 1]
            added = []
            max_len = c["limit"]
            for s_idx in range(steps):
                if len(prefix_seq) >= max_len:
                    break
                x = torch.tensor([prefix_ids], dtype=torch.long, device=dev)
                logits_t, _, _, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=False, need_router=False)
                l20 = to_numpy(logits_t[0, -1, aa_ids])
                aa_ch, prob, ent = sample_from_logits(l20, forced_aa if s_idx == 0 else None)
                prefix_ids.append(vocab.index(aa_ch))
                prefix_seq += aa_ch
                added.append({"pos": len(prefix_seq), "aa": aa_ch, "prob": prob, "entropy": ent})
            return {"seed": seed, "mode": "causal", "newSeq": prefix_seq, "steps": added, "startPos": site + 2,
                    "biophysics": compute_biophysics(prefix_seq)}
        else:
            mask_id = vocab.index("<mask>")
            cur_seq = list(seq)
            end_site = min(len(seq), site + steps)
            added = []
            for idx_step, pos_i in enumerate(range(site, end_site)):
                ids, offset = tokenize(c, folder, "".join(cur_seq), direction)
                ids[offset + pos_i] = mask_id
                x = torch.tensor([ids], dtype=torch.long, device=dev)
                logits_t, _, _, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=False, need_router=False)
                l20 = to_numpy(logits_t[0, offset + pos_i, aa_ids])
                aa_ch, prob, ent = sample_from_logits(l20, forced_aa if idx_step == 0 else None)
                wt = cur_seq[pos_i]
                cur_seq[pos_i] = aa_ch
                added.append({"pos": pos_i + 1, "wt": wt, "aa": aa_ch, "prob": prob, "entropy": ent})
            new_seq = "".join(cur_seq)
            return {"seed": seed, "mode": "infill", "newSeq": new_seq, "steps": added, "startPos": site + 1,
                    "biophysics": compute_biophysics(new_seq)}

def scan_sequence(job):
    """Run a 20×L site scan with an explicit causal score definition.

    Masked encoders use the standard masked marginal LLR. Causal decoders expose a
    fast prefix-only conditional LLR and an exact counterfactual full-sequence LLR.
    The latter re-scores every mutant sequence, so downstream context changes are
    included instead of being silently dropped.
    """
    import torch, numpy as np
    key, seq, dev = job["key"], job["seq"], job["device"]
    c = CAT[key]
    if not supports_lm(c):
        raise ValueError("Deep mutational scan requires an ESM masked encoder or causal decoder")
    causal = is_causal(c)
    direction = job.get("direction", "nc")
    scan_mode = job.get("scanMode") or ("fast_prefix" if causal else "masked_marginal")
    if scan_mode not in ("fast_prefix", "exact_counterfactual", "masked_marginal"):
        raise ValueError("Unknown scan mode")
    if not causal and scan_mode == "fast_prefix":
        scan_mode = "masked_marginal"
    if "X" in seq:
        raise ValueError("A likelihood ratio needs an observed canonical residue at every site.")
    model, folder = load_model(key, dev)
    vocab = vocabulary(c, folder, model)
    ids, offset = tokenize(c, folder, seq, direction)
    if causal and offset < 1:
        raise ValueError("Causal scanning requires a BOS or start-token offset")
    aa_ids = [vocab.index(a) for a in CANON]
    n = len(seq)
    t0 = time.monotonic()

    def causal_scores(batch_ids):
        x = torch.tensor(batch_ids, dtype=torch.long, device=dev)
        out, _, _, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=False, need_router=False)
        all_logp = torch.log_softmax(out.float(), dim=-1)
        residue_logp = all_logp[:, offset-1:offset-1+n, :]
        token_ids = torch.tensor([row[offset:offset+n] for row in batch_ids], dtype=torch.long, device=dev)
        full_score = residue_logp.gather(-1, token_ids.unsqueeze(-1)).squeeze(-1).sum(-1)
        return residue_logp, full_score

    with torch.inference_mode():
        if causal and scan_mode == "exact_counterfactual":
            wt_res_logp, wt_score_t = causal_scores([ids])
            wt_score = float(wt_score_t[0].item())
            wt_aa_logp = to_numpy(wt_res_logp[0, :, aa_ids])
            llr_np = np.zeros((n, len(CANON)), dtype=np.float64)
            batch_size = 8 if c["width"] >= 1024 else 16
            jobs = []
            for i in range(n):
                for a in CANON:
                    if a == seq[i]:
                        continue
                    alt = seq[:i] + a + seq[i+1:]
                    alt_ids, alt_offset = tokenize(c, folder, alt, direction)
                    if alt_offset != offset or len(alt_ids) != len(ids):
                        raise ValueError("Exact causal scan requires one-token-per-residue alignment")
                    jobs.append((i, CANON.index(a), alt_ids))
            for start_i in range(0, len(jobs), batch_size):
                part = jobs[start_i:start_i+batch_size]
                _, scores = causal_scores([z[2] for z in part])
                scores_np = to_numpy(scores)
                for (site_i, aa_i, _), score in zip(part, scores_np):
                    llr_np[site_i, aa_i] = float(score - wt_score)
                progress("Exact counterfactual scan", 10 + 80 * min(1.0, (start_i + len(part)) / max(1, len(jobs))),
                         completed=start_i + len(part), total=len(jobs))
            # The local 20-AA conditional distribution remains useful as a separate
            # uncertainty profile. It is not conflated with the full-sequence score.
            prob = np.exp(wt_aa_logp - wt_aa_logp.max(axis=1, keepdims=True))
            prob /= prob.sum(axis=1, keepdims=True)
            logp = np.log(np.clip(prob, 1.e-30, 1.0))
            full_pppl = math.exp(-wt_score / n)
            aa_pppl = math.exp(-float(np.mean([logp[i, CANON.index(ch)] for i, ch in enumerate(seq)])))
            score_definition = "Exact counterfactual Δ log P(full sequence) for each mutant. Downstream conditional terms are included."
        elif causal:
            x = torch.tensor([ids], dtype=torch.long, device=dev)
            out, _, _, _ = forward_traced(model, c, x, torch.ones_like(x), need_attentions=False, need_router=False)
            full_logp = torch.log_softmax(out.float(), dim=-1)[0, offset-1:offset-1+n]
            sub = full_logp[:, aa_ids]
            logp = to_numpy(sub - torch.logsumexp(sub, dim=-1, keepdim=True))
            prob = np.exp(logp)
            full_residue_ids = torch.tensor(ids[offset:offset+n], dtype=torch.long, device=dev)
            full_wt_lps = to_numpy(full_logp.gather(-1, full_residue_ids[:, None]).squeeze(-1))
            full_pppl = math.exp(-float(full_wt_lps.mean()))
            aa_pppl = math.exp(-float(np.mean([logp[i, CANON.index(ch)] for i, ch in enumerate(seq)])))
            llr_np = None
            score_definition = "Fast prefix-only conditional LLR. Downstream context is intentionally omitted."
        else:
            mask_id = vocab.index("<mask>")
            bs = 4 if (n > 200 or c["width"] >= 1024) else (8 if n > 100 else 16)
            logp_parts, prob_parts = [], []
            base_row = torch.tensor(ids, dtype=torch.long, device=dev)
            for start_i in range(0, n, bs):
                end_i = min(n, start_i + bs)
                cur = end_i - start_i
                batch = base_row.unsqueeze(0).repeat(cur, 1)
                idx = torch.arange(cur, device=dev)
                pos = idx + (offset + start_i)
                batch[idx, pos] = mask_id
                out = model(input_ids=batch, attention_mask=torch.ones_like(batch), return_dict=True)
                full = torch.log_softmax(out.logits.float(), dim=-1)
                sub = full[idx, pos][:, aa_ids]
                lp = sub - torch.logsumexp(sub, dim=-1, keepdim=True)
                logp_parts.append(to_numpy(lp))
                prob_parts.append(to_numpy(torch.exp(lp)))
            logp = np.concatenate(logp_parts, axis=0)
            prob = np.concatenate(prob_parts, axis=0)
            llr_np = None
            full_pppl = None
            aa_pppl = math.exp(-float(np.mean([logp[i, CANON.index(ch)] for i, ch in enumerate(seq)])))
            score_definition = "Masked marginal LLR at each site, conditioned on both sequence flanks."

    if llr_np is None:
        llr_np = np.zeros_like(logp, dtype=np.float64)
        for i, ch in enumerate(seq):
            wi = CANON.index(ch)
            llr_np[i] = logp[i] - logp[i, wi]

    llr, ent_list, cons_list, mean_llr_list, wt_prob_list = [], [], [], [], []
    max_bits = math.log2(20.0)
    for i, ch in enumerate(seq):
        p = prob[i].astype(np.float64)
        row = llr_np[i].astype(np.float64)
        ent = float(-(p * np.log2(np.clip(p, 1e-30, 1.0))).sum())
        cons = float(max(0.0, max_bits - ent))
        wi = CANON.index(ch)
        mean_llr = float(np.mean([row[k] for k in range(20) if k != wi]))
        llr.append([round(float(v), 4) for v in row])
        ent_list.append(round(ent, 4))
        cons_list.append(round(cons, 4))
        mean_llr_list.append(round(mean_llr, 4))
        wt_prob_list.append(round(float(p[wi]), 5))
    return dict(aa=CANON, seq=seq,
                mode="causal" if causal else "masked", scanMode=scan_mode, direction=direction,
                llr=llr, entropy=ent_list, conservation=cons_list, meanLlr=mean_llr_list,
                wtProb=wt_prob_list, pppl=round(float(aa_pppl), 4), aaPppl=round(float(aa_pppl), 4),
                fullPppl=None if full_pppl is None else round(float(full_pppl), 4),
                scoreDefinition=score_definition, elapsed=round(time.monotonic() - t0, 3),
                time=datetime.now(timezone.utc).isoformat())

def build_trace(model, c, seq, ids, offset, device, recycles, archive, meta):
    import torch, numpy as np
    k, causal, moe, n = c["kind"], is_causal(c), is_moe(c), len(seq)
    meta["contactPositionBias"] = bool(causal)
    meta["contactMethod"] = (
        "Causal attention is position-asymmetric. APC is applied to a symmetrized map, "
        "so contact scores are descriptive and should be compared with a triangular or "
        "distance-matched causal null."
        if causal else
        "APC is applied to symmetrized attention and evaluated against sequence-separated structural contacts."
    )
    stages = meta["layers"]
    summary = io.StringIO()
    table = csv.writer(summary, lineterminator="\n")
    table.writerow(["stage", "index", "position", "residue", "norm_l2", "one_minus_cosine_to_previous",
                    "attn_delta_l2", "mlp_delta_l2", "hub_score", "effective_rank", "anisotropy", "bio_separation"])
    prev = prev_norms = prev_pca = rollout_mat = contact_np = None
    head_att_layers, apc_layers = [], []
    grouped, branch_values, attn_out, mlp_out, raw_end = {}, [], [], [], []
    checks = meta["checks"] = dict(projectedBlocks=0, attentionRowMaxError=0.,
        projectionMaxAbs=0., projectionMaxRelative=0., flowRowMaxError=0.,
        futureMax=0. if causal else None, residualMaxAbs=None)
    def tile_of(data):
        rows, cols = data.shape
        nr, nc = min(rows, 96), min(cols, 24)
        row_starts = np.arange(nr)*rows//nr
        col_starts = np.arange(nc)*cols//nc
        tile = np.add.reduceat(np.add.reduceat(data*data, row_starts, axis=0), col_starts, axis=1)
        tile = np.sqrt(tile / np.outer(np.diff(np.r_[row_starts,rows]), np.diff(np.r_[col_starts,cols])))
        scale = max(float(tile.max()), 1e-12)
        return dict(tileRows=nr, tileCols=nc, tileMax=scale,
                    texture=np.rint(tile * 255 / scale).astype(int).ravel().tolist(), channels=cols)
    def grab_value(module, args, y):
        branch_values.append(unpack_values(y, k)[0].detach())
    def grab_output(module, args, y):
        attn_out.append(y[0].detach())
    def grab_last(module, args):
        raw_end.append(args[0].detach())
    attn_modules = branches(model, "esm" if k == "fold" else k)


    def save(name, a):
        buf = io.BytesIO()
        np.save(buf, np.ascontiguousarray(a, dtype="<f4"), allow_pickle=False)
        archive.writestr(name, buf.getvalue())

    def stage(family, num, h, att=None, ent_np=None, pair=None, ca=None, attn_l2=None, mlp_l2=None, all_att=None, start=0):
        nonlocal prev, prev_norms, prev_pca, rollout_mat
        i = len(stages)
        h = to_numpy(h)
        group = ("lm" if family in ("input", "encoder") else family) + str(h.shape[-1])
        grouped.setdefault(group, []).append((i, h))
        if h.ndim != 2 or len(h) != n or not np.isfinite(h).all():
            raise ValueError(f"Invalid hidden states at {family} {num}")
        d = h.shape[1]
        norms = np.linalg.norm(h, axis=-1)
        unit = h / np.maximum(norms[:, None], 1e-12)
        gram = np.clip(unit @ unit.T, -1, 1)
        drift = np.clip(1. - (prev * unit).sum(-1), 0, 2).tolist() if (prev is not None and prev.shape == unit.shape) else [None] * n
        prev = unit
        prev_pca, pca3, pca_var, eff_rank, eff_rank_norm, aniso, bio_sep_raw, bio_sep = compute_geometry(h, gram, seq, prev_pca)
        maps = ["cosine"]
        heads = 0
        decomposition = None
        head_stats = flow_in = flow_out = hub_scores = mean_dist = None
        save(f"{i}/states.npy", h)
        save(f"{i}/cosine.npy", gram)
        if att is not None:
            a = to_numpy(att)
            if a.ndim != 3 or a.shape[1:] != (n, n) or not np.isfinite(a).all():
                raise ValueError("Attention dimensions or values are invalid")
            heads = len(a)
            mean_a = a.mean(0)
            if all_att is None or all_att.shape[-1] != len(branch_values[i-1]):
                raise ValueError(f"Unmatched token positions at layer {i}")
            all_a = all_att.float()
            total_err = float((all_a.sum(-1) - 1).abs().max())
            if not torch.isfinite(all_a).all() or total_err > .002 or float(all_a.min()) < -1.e-7:
                raise ValueError("Invalid attention probabilities")
            checks["attentionRowMaxError"] = max(checks["attentionRowMaxError"], total_err)
            if causal:
                future = float(all_a.triu(diagonal=1).abs().max())
                checks["futureMax"] = max(checks["futureMax"], future)
                if future > 1e-6:
                    raise ValueError("Attention to future residues")
            mod = attn_modules[(i-1) % len(attn_modules)][0]
            raw, shares, signed, align, err, rel = messages(all_a, branch_values[i-1], mod, attn_out[i-1], k)
            checks["projectedBlocks"] += 1
            checks["projectionMaxAbs"] = max(err, checks["projectionMaxAbs"])
            checks["projectionMaxRelative"] = max(rel, checks["projectionMaxRelative"])
            sl = slice(start, start+n)
            flow_mat = shares[sl, sl]
            full_mean = to_numpy(all_a.mean(0))
            mass = raw.sum(axis=-1)
            if np.any(mass <= 1.e-20):
                raise ValueError("A projected-message fraction is undefined for a zero-mass row")
            flow_row_error = float(np.max(np.abs(shares.sum(axis=-1) - 1.)))
            checks["flowRowMaxError"] = max(flow_row_error, checks["flowRowMaxError"])
            if flow_row_error > 3.e-5:
                raise ValueError("Full-token shares failed to sum to one")
            if causal and float(np.triu(shares, k=1).max()) > 1.e-6:
                raise ValueError("A projected message arrived from the future")
            apc_mat = compute_apc(mean_a)
            rollout_mat = update_rollout(full_mean, rollout_mat)
            if not np.isfinite(rollout_mat).all() or not np.allclose(rollout_mat.sum(axis=-1), 1., atol=2.e-6):
                raise ValueError("Rollout lost probability mass")
            if causal and float(np.triu(rollout_mat, k=1).max()) > 1.e-6:
                raise ValueError("Future access in rollout")
            maps.extend(["attention", "flow", "magnitude", "signed", "apc", "rollout"])
            save(f"{i}/fullMass.npy", raw)
            save(f"{i}/fullSigned.npy", signed)
            save(f"{i}/fullShare.npy", shares)
            save(f"{i}/fullAttention.npy", full_mean)
            save(f"{i}/fullRollout.npy", rollout_mat)
            save(f"{i}/signed.npy", signed[sl, sl])
            save(f"{i}/magnitude.npy", raw[sl, sl])
            save(f"{i}/values.npy", to_numpy(branch_values[i-1]))
            save(f"{i}/attentionUpdate.npy", to_numpy(attn_out[i-1][sl]))
            if len(mlp_out) >= i:
                save(f"{i}/mlpUpdate.npy", to_numpy(mlp_out[i-1][sl]))
            decomposition = dict(agreement=align[sl].tolist(), maxAbs=err, relative=rel,
                specialShare=(shares[sl].sum(-1)-flow_mat.sum(-1)).clip(0, 1).tolist(),
                specialAttention=(1-mean_a.sum(-1)).clip(0,1).tolist(),
                biasL2=float(mod.bias.float().norm()) if getattr(mod, "bias", None) is not None else 0.)
            save(f"{i}/attention.npy", mean_a)
            save(f"{i}/flow.npy", flow_mat)
            save(f"{i}/apc.npy", apc_mat)
            save(f"{i}/rollout.npy", rollout_mat[sl, sl])
            for j, u in enumerate(a):
                save(f"{i}/head{j}.npy", u)
            if ent_np is None:
                whole = all_a[:, sl, :]
                ent_np = to_numpy(-(whole * torch.log2(whole.clamp_min(1.e-30))).sum(-1))
                save(f"{i}/entropy.npy", ent_np)
            head_stats = compute_head_profiles(a, ent_np)
            flow_in, flow_out, hub_scores, mean_dist = extract_bidirectional_flow(flow_mat, top_k=5)
            head_att_layers.append((i, num, a))
            apc_layers.append((i, num, apc_mat))
        prev_norms = norms
        if pair is not None:
            maps.append("pair")
            if not np.isfinite(pair).all():
                raise ValueError("Nonfinite pair data")
            save(f"{i}/pair.npy", pair)
        if ca is not None:
            if not np.isfinite(ca).all():
                raise ValueError("Nonfinite Cα coordinates")
            maps.append("distance")
            save(f"{i}/distance.npy", np.linalg.norm(ca[:, None] - ca[None, :], axis=-1))
            save(f"{i}/ca.npy", ca)
        title = {"input": "Embedding", "encoder": "Encoder", "trunk": "Folding trunk", "ipa": "Structure step"}[family]
        if num:
            title += f" {num:02d}"
        for j, r in enumerate(seq):
            table.writerow((family, num, j + 1, r, float(norms[j]), drift[j],
                            None if attn_l2 is None else float(attn_l2[j]),
                            None if mlp_l2 is None else float(mlp_l2[j]),
                            None if hub_scores is None else float(hub_scores[j]),
                            eff_rank, aniso, bio_sep))
        # Rows are contiguous residue bins, columns are disjoint channel bins.
        # Color is RMS per tile. The scale is recorded for the legend and hover view.
        intermediate_tiles = {}
        if att is not None:
            intermediate_tiles.update(value=tile_of(to_numpy(branch_values[i-1][sl])),
                                      attention=tile_of(mean_a), projected=tile_of(to_numpy(attn_out[i-1][sl])))
            if len(mlp_out) >= i:
                intermediate_tiles["ffn"] = tile_of(to_numpy(mlp_out[i-1][sl]))
            if k not in ("bert", "albert", "progen", "fold"):
                intermediate_tiles["mid"] = tile_of(to_numpy(h_states[i-1][0, sl]+attn_out[i-1][sl]))
        stages.append(dict(
            i=i, kind=family, num=num, title=title, width=d, heads=heads, maps=maps,
            norm=[round(float(v), 5) for v in norms],
            drift=[None if v is None else round(float(v), 6) for v in drift],
            attnNorm=None if attn_l2 is None else [round(float(v), 5) for v in attn_l2],
            mlpNorm=None if mlp_l2 is None else [round(float(v), 5) for v in mlp_l2],
            pca3=pca3, pcaVar=pca_var, effRank=eff_rank, effRankNorm=eff_rank_norm, anisotropy=aniso, bioSep=bio_sep, bioSepRaw=bio_sep_raw,
            decomposition=decomposition, headStats=head_stats, flowIn=flow_in, flowOut=flow_out,
            hubScore=hub_scores, meanDist=mean_dist,
            tiles=intermediate_tiles, **tile_of(h),
            ca=None if ca is None else ca.tolist()
        ))

    max_pos = getattr(model.config, "max_position_embeddings", None) or getattr(model.config, "n_positions", None)
    if max_pos and len(ids) > int(max_pos):
        raise ValueError(f"Sequence token count ({len(ids)}) exceeds checkpoint limit ({max_pos})")

    x = torch.tensor([ids], dtype=torch.long, device=device)
    mask = torch.ones_like(x)
    hooks = []
    progress("Running " + c["name"] + " · " + str(n) + " residues", 79)
    for v_module in value_modules(model, k):
        hooks.append(v_module.register_forward_hook(grab_value))
    for a_module, _, _ in attn_modules:
        hooks.append(a_module.register_forward_hook(grab_output))
    if supports_lm(c):
        hooks.append(final_norm_module(model, k).register_forward_pre_hook(grab_last))
    elif k in ("ankh", "t5"):
        hooks.append(model.encoder.final_layer_norm.register_forward_pre_hook(grab_last))
    elif k == "fold":
        hooks.append(model.esm.encoder.emb_layer_norm_after.register_forward_pre_hook(grab_last))
    if k != "fold":
        modules = attn_modules
        s = slice(offset, offset + n)
        mlp_info, attn_deltas, mlp_deltas = [], [], []

        def record_mlp_pre(mod, args):
            a = to_numpy(args[0][0, s])
            if a.ndim != 2 or len(a) != n or not np.isfinite(a).all():
                raise ValueError("Unexpected MLP input to output projection")
            i = len(mlp_info) + 1
            save(f"{i}/mlp.npy", a)
            bio_corr = compute_mlp_bio_corr(a, seq)
            mlp_info.append(dict(width=int(a.shape[-1]), activation=modules[0][-1],
                                 l2=np.linalg.norm(a, axis=-1).tolist(), bioCorr=bio_corr, tile=tile_of(a)))

        def record_mlp_out(mod, args, out):
            t = out[0] if isinstance(out, tuple) else out
            mlp_out.append(t[0].detach())
            mlp_deltas.append(np.linalg.norm(to_numpy(t[0, s]), axis=-1))

        def record_attn_out(mod, args, out):
            t = out[0] if isinstance(out, tuple) else out
            attn_deltas.append(np.linalg.norm(to_numpy(t[0, s]), axis=-1))

        for attn_proj, mlp_proj, _ in modules:
            if attn_proj is not None:
                hooks.append(attn_proj.register_forward_hook(record_attn_out))
            if mlp_proj is not None:
                if not moe:
                    hooks.append(mlp_proj.register_forward_pre_hook(record_mlp_pre))
                hooks.append(mlp_proj.register_forward_hook(record_mlp_out))
        try:
            logits_t, h_states, attns, router_logits = forward_traced(model, c, x, mask, need_attentions=True, need_router=moe)
        finally:
            for h in hooks:
                h.remove()
        if len(h_states) != c["depth"] + 1:
            raise ValueError(f"Expected {c['depth'] + 1} hidden states, got {len(h_states)}")
        if not moe and len(mlp_info) != c["depth"]:
            raise ValueError("Expected one MLP call per block")
        if attns is None or len(attns) != c["depth"] or len(branch_values) != len(attns) or len(attn_out) != len(attns):
            raise ValueError("A complete attention trace is required")
        if len(mlp_out) != len(attns):
            raise ValueError("Incomplete MLP trace")
        if (supports_lm(c) or k in ("ankh", "t5")) and len(raw_end) != 1:
            raise ValueError("Missing or repeated final normalization hook")
        if raw_end:
            save("finalNorm.npy", to_numpy(h_states[-1][0,s]))
            h_states = list(h_states[:-1]) + [raw_end[-1]]
            if supports_lm(c):
                end_logits = model.lm_head(final_norm_module(model, k)(raw_end[-1]))
                err = float((end_logits - logits_t).abs().max())
                checks["readoutMaxAbs"] = err
                if not torch.allclose(end_logits, logits_t, atol=1e-4, rtol=2e-5):
                    raise ValueError("Readout did not reproduce final logits")
        if logits_t is not None:
            if not torch.isfinite(logits_t).all():
                raise ValueError("Non-finite language model logits")
            meta["outputTile"] = tile_of(to_numpy(logits_t[0,s]))
            save("readout.npy", to_numpy(logits_t[0,s]))
        if k not in ("bert", "albert"):
            for z in range(len(attns)):
                estimate = h_states[z][0] + attn_out[z] + mlp_out[z]
                gap = float((estimate - h_states[z+1][0]).abs().max())
                checks["residualMaxAbs"] = max(gap, checks["residualMaxAbs"] or 0.)
                if not torch.allclose(estimate, h_states[z+1][0], atol=0.0004, rtol=0.00015):
                    raise ValueError(f"Residual check failed at block {z+1} ({gap:.5g})")
        if causal and logits_t is not None:
            save("next_logits.npy", to_numpy(logits_t[0, s]))
        if k == "esm" and model.esm.contact_head is not None and attns is not None:
            contact_np = to_numpy(model.esm.contact_head(x, torch.stack(attns, dim=1))[0])
            if contact_np.shape != (n, n) or not np.isfinite(contact_np).all() or not np.allclose(contact_np, contact_np.T, atol=1.e-5):
                raise ValueError("Invalid contact map")
            save("contact.npy", contact_np)
            meta["contact"] = True
        for i, h in enumerate(h_states):
            att = None if (i == 0 or attns is None) else attns[i - 1][0, :, s, s]
            ent_np = None
            if i and attns is not None:
                full = attns[i - 1][0, :, s, :].float()
                if not torch.allclose(full.sum(-1), torch.ones_like(full[:, :, 0]), atol=2.e-3):
                    raise ValueError("Attention probability check failed")
                if causal and torch.triu(att, diagonal=1).abs().max().item() > 1.e-4:
                    raise ValueError("A causal head can access future residues")
                bits = -(full * torch.log2(full.clamp_min(1.e-30))).sum(-1)
                ent_np = to_numpy(bits)
                save(f"{i}/entropy.npy", ent_np)
            a_l2 = attn_deltas[i - 1] if i and len(attn_deltas) == c["depth"] else None
            m_l2 = mlp_deltas[i - 1] if i and len(mlp_deltas) == c["depth"] else None
            stage("encoder" if i else "input", i, h[0, s], att=att, ent_np=ent_np, attn_l2=a_l2, mlp_l2=m_l2, all_att=attns[i-1][0] if i else None, start=offset)
            if i and k not in ("bert", "albert"):
                # Signed projection onto the actual within-block residual change.
                da, dm = attn_out[i-1][s].float(), mlp_out[i-1][s].float()
                net = da + dm
                u = net / net.norm(dim=-1, keepdim=True).clamp_min(1.e-12)
                stages[-1]["update"] = dict(net=to_numpy(net.norm(dim=-1)).tolist(),
                    attention=to_numpy((da*u).sum(-1)).tolist(), mlp=to_numpy((dm*u).sum(-1)).tolist())
            if i:
                if not moe and i - 1 < len(mlp_info):
                    stages[-1]["mlp"] = mlp_info[i - 1]
                if moe and router_logits is not None and i - 1 < len(router_logits):
                    rl = router_logits[i - 1]
                    if rl.ndim == 3:
                        rl = rl[0]
                    dense_probs = torch.softmax(rl[s].float(), dim=-1)
                    top_w, top_id = dense_probs.topk(c["expertsPerTok"], dim=-1)
                    weights = dense_probs.new_zeros(dense_probs.shape).scatter_(-1, top_id, top_w / top_w.sum(-1, keepdim=True))
                    r_probs = to_numpy(weights)
                    save(f"{i}/routerSoftmax.npy", to_numpy(dense_probs))
                    save(f"{i}/router.npy", r_probs)
                    stages[-1]["moe"] = compute_moe_stats(r_probs, seq)
                    stages[-1]["tiles"]["router"] = tile_of(r_probs)
                if causal:
                    stages[-1]["title"] = f"Decoder {i:02d}"
            progress(f"Measuring block · {i} / {c['depth']}", 81 + 15 * i / c["depth"])
    else:
        def request_attention(mod, args, kwargs):
            kwargs["output_attentions"] = True
            return args, kwargs
        def stem_hook(mod, args, out):
            h, attention = out["hidden_states"], out["attentions"]
            if len(h) != c["depth"] + 1 or len(attention) != c["depth"]:
                raise ValueError("Missing stem outputs")
            for i, t in enumerate(h):
                a = None if not i else attention[i - 1][0, :, 1:1 + n, 1:1 + n]
                if i == len(h)-1 and raw_end:
                    save("finalNorm.npy", to_numpy(t[0, 1:1+n]))
                    t = raw_end[-1]
                stage("encoder" if i else "input", i, t[0, 1:1 + n], att=a, all_att=attention[i-1][0] if i else None, start=1)
            progress("Captured ESM-2 stem", 85)
        hooks.append(model.esm.register_forward_pre_hook(request_attention, with_kwargs=True))
        hooks.append(model.esm.register_forward_hook(stem_hook))
        blocks = len(model.trunk.blocks)
        calls = [0] * blocks
        def block_hook(index):
            def callback(mod, args, out):
                nonlocal prev
                calls[index] += 1
                if calls[index] == recycles + 1:
                    if index == 0:
                        prev = None
                    z = torch.linalg.vector_norm(out[1][0].float(), dim=-1)
                    stage("trunk", index + 1, out[0][0], pair=to_numpy(z))
                if (index + 1) % 4 == 0 or index + 1 == blocks:
                    progress(f"Trunk pass {calls[index]} / {recycles + 1} · block {index + 1} / {blocks}",
                             85 + 11 * ((calls[index] - 1) + (index + 1) / blocks) / (1 + recycles))
            return callback
        for i, b in enumerate(model.trunk.blocks):
            hooks.append(b.register_forward_hook(block_hook(i)))
        try:
            out = model(input_ids=x, attention_mask=mask, num_recycles=recycles)
        finally:
            for handle in hooks:
                handle.remove()
        if calls != [recycles + 1] * blocks:
            raise ValueError("Incomplete folding pass")
        prev = None
        for i, (state, pos) in enumerate(zip(out.states, out.positions)):
            stage("ipa", i + 1, state[0], ca=to_numpy(pos[0, :, 1, :]))
        ca_conf = to_numpy(out.plddt[0, :, 1]) * 100
        meta.update(plddt=ca_conf.tolist(), ptm=out.ptm.item(), recycles=recycles)
        if out.predicted_aligned_error is not None:
            save("pae.npy", to_numpy(out.predicted_aligned_error[0]))
            meta["pae"] = True
        pdb_data = {a: b for a, b in out.items() if isinstance(b, torch.Tensor)}
        pdb_data["plddt"] = pdb_data["plddt"] * 100
        pdb = model.output_to_pdb(pdb_data)[0]
        if sum(l.startswith("ATOM") and l[12:16].strip() == "CA" for l in pdb.splitlines()) != n:
            raise ValueError("PDB alignment failed")
        archive.writestr("fold.pdb", pdb)

    progress("Fitting a shared PCA basis across blocks", 96)
    common_pca(stages, grouped)
    meta["mlpFdrTests"] = adjust_mlp_bio_fdr(stages)
    progress("Aligning structural contacts & heads", 97)
    freq = reference_map(seq, save, archive, meta) if meta["direction"] == "nc" else None
    if freq is not None and head_att_layers:
        struct_heads = []
        for l_idx, l_num, att_3d in head_att_layers:
            for h_idx in range(att_3d.shape[0]):
                apc_h = compute_apc(att_3d[h_idx])
                prec, auroc = evaluate_contact_matrix(apc_h, freq, min_sep=6)
                if prec is not None:
                    k_pairs = min(len(seq), max(1, len(seq) // 5))
                    n_positive = int(np.count_nonzero(np.isfinite(freq[np.triu_indices(len(freq), 6)]) &
                                                     (freq[np.triu_indices(len(freq), 6)] >= 0.5)))
                    struct_heads.append([l_idx, h_idx, prec, auroc, k_pairs, n_positive, k_pairs < 10])
        struct_heads.sort(key=lambda t: (t[2], t[3] or 0.0), reverse=True)
        meta["structHeads"] = struct_heads[:8]
        meta["testedHeads"] = len(struct_heads)
        testpairs = freq[np.triu_indices(len(freq), 6)]
        valid_pairs = testpairs[np.isfinite(testpairs)]
        meta["pairBaseline"] = float((valid_pairs >= .5).mean()) if len(valid_pairs) else None
        meta["pairBaselineN"] = int(len(valid_pairs))
        best_apc = None
        for l_idx, l_num, apc_m in apc_layers:
            prec, auroc = evaluate_contact_matrix(apc_m, freq, min_sep=6)
            if prec is not None and (best_apc is None or prec > best_apc[1]):
                best_apc = (l_idx, prec, auroc)
        cm = {}
        if contact_np is not None:
            ep, ea = evaluate_contact_matrix(contact_np, freq, min_sep=6)
            cm["esmPrec"], cm["esmAuroc"] = ep, ea
        if best_apc is not None:
            cm["bestApcLayer"], cm["bestApcPrec"], cm["bestApcAuroc"] = best_apc
        if cm:
            meta["contactMetrics"] = cm
    archive.writestr("residues.csv", summary.getvalue())

def run(job):
    key, seq, device = job["key"], job["seq"], job["device"]
    direction = job.get("direction", "nc")
    c = CAT[key]
    if not (2 <= len(seq) <= c["limit"] and set(seq) <= set(AA)):
        raise ValueError("Invalid input sequence")
    progress("Starting the local engine", 2)
    import torch, transformers, numpy as np
    torch.set_num_threads(min(8, max(1, (os.cpu_count() or 2) // 2)))
    model, folder = load_model(key, device)
    ids, offset = tokenize(c, folder, seq, direction)
    rows = inventory(model, c["kind"])
    meta = dict(format=12, key=key, checkpoint=c, device=device, direction=direction, seq=seq,
                tokenIds=ids[offset:offset + len(seq)], layers=[], parameters=rows,
                total=sum(a[2] for a in rows), biophysics=compute_biophysics(seq),
                time=datetime.now(timezone.utc).isoformat(),
                torch=torch.__version__, transformers=transformers.__version__, numpy=np.__version__,
                hardware=torch.cuda.get_device_name(0) if device == "cuda" else "CPU")
    meta["originalSequence"] = seq if direction == "nc" else seq[::-1]
    meta["sequenceSHA256"] = hashlib.sha256(meta["originalSequence"].encode("ascii")).hexdigest()
    meta["tokenOffset"] = offset
    meta["stemOffset"] = 1 if c["kind"] == "fold" else offset
    meta["stemTokens"] = len(seq)+2 if c["kind"] == "fold" else len(ids)
    meta["allTokenIds"] = ids
    if supports_lm(c):
        meta["vocab"] = vocabulary(c, folder, model)
        if [meta["vocab"][i] for i in meta["tokenIds"]] != list(seq):
            raise ValueError("Vocabulary / input alignment failed")
    start = time.monotonic()
    with zipfile.ZipFile(job["file"], "w", compression=zipfile.ZIP_STORED) as z, torch.inference_mode():
        build_trace(model, c, seq, ids, offset, device, job["recycles"], z, meta)
        meta["elapsed"] = round(time.monotonic() - start, 3)
        z.writestr("trace.json", json.dumps(meta, allow_nan=False, separators=(",", ":")))
        z.writestr("sequence.fasta", ">ProtPrism\n" + seq + "\n")
        z.writestr("README.txt", NOTES)
    return len(meta["layers"])
