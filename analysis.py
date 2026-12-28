"""Representation, attention, intervention, and contact analyses."""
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
from utils import *

def compute_geometry(h, gram, seq, prev_pca=None):
    """Representation geometry with explicit participation-ratio normalization.

    The raw participation ratio depends on both sequence length and width. We expose
    the raw value for continuity and a normalized value in [0, 1] so short proteins
    are not visually mistaken for high-dimensional representations. Biochemical
    separation is measured after centering as well as on the raw cosine geometry.
    """
    import numpy as np
    n, width = h.shape
    x = h.astype(np.float64)
    x -= x.mean(0, keepdims=True)
    if n > 1:
        singular = np.linalg.svd(x, compute_uv=False)
        eig = np.square(singular)
        eff_rank = float(eig.sum() ** 2 / max(1.e-24, np.square(eig).sum()))
    else:
        eff_rank = 1.0
    max_rank = max(1, min(max(n - 1, 1), width))
    eff_rank_norm = float(np.clip(eff_rank / max_rank, 0.0, 1.0))
    g64 = gram.astype(np.float64)
    aniso = float((g64.sum() - np.trace(g64)) / max(n * (n - 1), 1))
    centered_norm = np.linalg.norm(x, axis=1, keepdims=True)
    centered_gram = np.clip((x / np.maximum(centered_norm, 1.e-12)) @
                            (x / np.maximum(centered_norm, 1.e-12)).T, -1.0, 1.0)
    cls_ids = np.array([BIO_CLASS_MAP.get(a, 5) for a in seq], dtype=np.int32)
    known = np.array([a != "X" for a in seq])
    eligible = known[:, None] & known[None, :]
    same = (cls_ids[:, None] == cls_ids[None, :]) & eligible
    np.fill_diagonal(same, False)
    diff = (~same) & eligible
    np.fill_diagonal(diff, False)
    raw_sep = float(g64[same].mean() - g64[diff].mean()) if (same.any() and diff.any()) else None
    centered_sep = float(centered_gram[same].mean() - centered_gram[diff].mean()) if (same.any() and diff.any()) else None
    return None, None, None, round(eff_rank, 3), round(eff_rank_norm, 4), round(aniso, 4), \
        None if raw_sep is None else round(raw_sep, 4), \
        None if centered_sep is None else round(centered_sep, 4)

def compute_mlp_bio_corr(mlp_arr, seq):
    """Explore MLP/property correlations with a circular-shift max-statistic null.

    Circular shifts preserve the one-dimensional autocorrelation of a property track,
    unlike iid residue shuffles. The returned p values are sequence-level exploratory
    values for the maximum channel. A later BH pass adjusts them across all layers and
    tracks in the trace.
    """
    import numpy as np
    n, d = mlp_arr.shape
    if n < 5 or d < 1 or "X" in seq:
        return []
    tracks = [
        ("Hydropathy (KD)", np.array([KD_HYDRO.get(a, 0.0) for a in seq], dtype=np.float64)),
        ("Positive (+)", np.array([1.0 if a in "KRH" else 0.0 for a in seq], dtype=np.float64)),
        ("Negative (−)", np.array([1.0 if a in "DE" else 0.0 for a in seq], dtype=np.float64)),
        ("Aromatic (FWY)", np.array([1.0 if a in "FWY" else 0.0 for a in seq], dtype=np.float64)),
        ("Turn / Special (PG)", np.array([1.0 if a in "PG" else 0.0 for a in seq], dtype=np.float64)),
    ]
    x = mlp_arr.astype(np.float64)
    xc = x - x.mean(axis=0, keepdims=True)
    x_norm = np.linalg.norm(xc, axis=0)
    valid_cols = x_norm > 1e-8
    if not valid_cols.any():
        return []
    rng = np.random.default_rng(2025)
    n_perm = 1000
    found = []
    for label, y in tracks:
        y_mean = float(y.mean())
        yc = y - y_mean
        y_norm = float(np.linalg.norm(yc))
        if y_norm <= 1e-8:
            continue
        r_vec = np.zeros(d, dtype=np.float64)
        r_vec[valid_cols] = (yc @ xc[:, valid_cols]) / (y_norm * x_norm[valid_cols])
        best_abs = int(np.argmax(np.abs(r_vec)))
        observed = float(r_vec[best_abs])
        # Vectorize the circular shifts so the 1,000-draw null remains usable for
        # wide MLPs and long traces.  Each shifted track retains its local order.
        shifts = rng.integers(1, n, size=n_perm)
        idx = (np.arange(n, dtype=np.int64)[None, :] - shifts[:, None]) % n
        shifted = y[idx] - y_mean
        shifted_norm = np.linalg.norm(shifted, axis=1)
        denom = shifted_norm[:, None] * x_norm[valid_cols][None, :]
        corr = np.divide(shifted @ xc[:, valid_cols], denom,
                         out=np.zeros((n_perm, int(valid_cols.sum())), dtype=np.float64),
                         where=denom > 1.e-12)
        null_max = np.max(np.abs(corr), axis=1, initial=0.0)
        null95 = float(np.percentile(null_max, 95.0))
        p_emp = (float(np.count_nonzero(null_max >= abs(observed))) + 1.0) / (n_perm + 1.0)
        found.append([label, best_abs, round(observed, 3), round(null95, 3), round(p_emp, 4), abs(observed) >= null95])
    return found

def adjust_mlp_bio_fdr(stages):
    """Apply Benjamini–Hochberg across every MLP layer × property test."""
    import numpy as np
    tests = []
    for stage in stages:
        mlp = stage.get("mlp")
        if not mlp or not mlp.get("bioCorr"):
            continue
        for row in mlp["bioCorr"]:
            tests.append((row, float(row[4])))
    if not tests:
        return 0
    order = np.argsort([p for _, p in tests])
    qvals = np.ones(len(tests), dtype=np.float64)
    running = 1.0
    m = len(tests)
    for rank, idx in reversed(list(enumerate(order, start=1))):
        q = min(running, tests[idx][1] * m / rank)
        running = q
        qvals[idx] = q
    for (row, _), q in zip(tests, qvals):
        row.append(round(float(q), 4))
        row.append(bool(q <= 0.05))
    return m

def compute_moe_stats(probs_np, seq):
    import numpy as np
    n, e = probs_np.shape
    load = [round(float(v), 4) for v in probs_np.mean(axis=0)]
    ent = float(-(probs_np * np.log2(np.clip(probs_np, 1e-30, 1.0))).sum(axis=-1).mean())
    top_exp = [int(v) for v in np.argmax(probs_np, axis=-1)]
    cls_ids = np.array([BIO_CLASS_MAP.get(a, 5) for a in seq], dtype=np.int32)
    bio_mat = []
    class_support = []
    bio_p = []
    known_mask = np.array([a != "X" for a in seq])
    rng = np.random.default_rng(2026)
    n_perm = 256
    familywise_alpha = 0.05 / max(1, e * len(BIO_CLASS_NAMES))
    for cid in range(6):
        mask = (cls_ids == cid) & known_mask
        support = int(mask.sum())
        class_support.append(support)
        observed = probs_np[mask].mean(axis=0) if support else np.zeros(e, dtype=np.float64)
        bio_mat.append([round(float(v), 4) for v in observed])
        if support >= 5:
            samples = np.stack([rng.permutation(n)[:support] for _ in range(n_perm)])
            null = probs_np[samples].mean(axis=1)
            base_for_test = probs_np.mean(axis=0)
            distance = np.abs(observed - base_for_test)
            pvals = (np.count_nonzero(np.abs(null - base_for_test[None, :]) >= distance[None, :], axis=0) + 1.0) / (n_perm + 1.0)
        else:
            pvals = np.ones(e, dtype=np.float64)
        bio_p.append([round(float(v), 4) for v in pvals])
    roles = []
    base = np.maximum(probs_np.mean(axis=0), 1e-6)
    for ex in range(e):
        best_c, best_ratio, best_support = "General", 1.0, 0
        for cid, cname in enumerate(BIO_CLASS_NAMES):
            support = class_support[cid]
            if support < 5:
                continue
            ratio = bio_mat[cid][ex] / float(base[ex])
            if ratio > best_ratio + 0.12 and bio_p[cid][ex] <= familywise_alpha:
                best_ratio = ratio
                best_c = cname
                best_support = support
        if best_c == "General" and max(class_support, default=0) < 5:
            best_c = "Insufficient N"
        roles.append([best_c, round(float(best_ratio), 2), int(best_support),
                      None if best_c in ("General", "Insufficient N") else bio_p[BIO_CLASS_NAMES.index(best_c)][ex]])
    return dict(experts=e, load=load, meanEntropy=round(ent, 3), topExpert=top_exp,
                bioClasses=BIO_CLASS_NAMES, classSupport=class_support, bioMatrix=bio_mat,
                bioP=bio_p, roleAlpha=familywise_alpha, expertRoles=roles)

def compute_head_profiles(att_np, ent_np=None):
    import numpy as np
    heads, n, _ = att_np.shape
    sep = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    m_self, m_local, m_helix, m_long = sep == 0, (sep >= 1) & (sep <= 2), (sep == 3) | (sep == 4), sep >= 6
    stats = []
    for h in range(heads):
        a = att_np[h].astype(np.float64)
        self_m, local_m, helix_m, long_m = float(a[m_self].sum() / n), float(a[m_local].sum() / n), float(a[m_helix].sum() / n), float(a[m_long].sum() / n)
        spec_m = max(0.0, 1.0 - float(a.sum() / n))
        if ent_np is not None:
            mean_ent = float(ent_np[h].mean())
        else:
            rs = a.sum(axis=-1, keepdims=True)
            an = np.where(rs > 1e-12, a / np.maximum(rs, 1e-12), 0.0)
            mean_ent = float(-(an * np.log2(np.clip(an, 1e-30, 1.0))).sum(axis=-1).mean())
        role = ("Special/Sink" if spec_m >= 0.55 else "Gap ≥6" if long_m >= 0.25 else
                "Gap 3–4" if helix_m >= 0.22 else "Self" if self_m >= 0.45 else
                "Local" if local_m >= 0.45 else "Broad")
        stats.append([round(mean_ent, 3), round(long_m, 4), round(helix_m, 4),
                      round(local_m, 4), round(self_m, 4), round(spec_m, 4), role])
    return stats

def value_modules(model, kind):
    if kind in ("esm", "fold"):
        return [b.attention.self.value for b in model.esm.encoder.layer]
    if kind == "gpt":
        return [b.attn.c_attn for b in model.transformer.h]
    if kind == "progen":
        return [b.attn.qkv_proj for b in model.transformer.h]
    if kind == "rita":
        return [b.self_attention.value for b in model.transformer.layers]
    if kind == "mixtral":
        return [b.self_attn.v_proj for b in model.model.layers]
    if kind == "bert":
        return [b.attention.self.value for b in model.encoder.layer]
    if kind == "albert":
        return [b.attention.value for g in model.encoder.albert_layer_groups for b in g.albert_layers]
    return [b.layer[0].SelfAttention.v for b in model.encoder.block]

def unpack_values(y, kind):
    if kind == "gpt":
        return y.chunk(3, dim=-1)[2]
    if kind == "progen":
        return y.reshape(*y.shape[:-1], 8, -1).chunk(3, -1)[1].flatten(-2)
    return y

def out_matrix(module, kind):
    # Return input × output, including GPT-2 Conv1D's transposed convention.
    return (module.weight if kind == "gpt" else module.weight.T).float()

def messages(att, values, projection, actual, kind):
    """Compute full source norms, with cross-head cancellation, in bounded memory.
    For each source j the short Gram G_j is P_j P_jᵀ, P_j[h,:]=V_jh W_h.
    c_ij = sum_h A_hij P_j[h,:]. Hence ||c_ij||² = a_ijᵀ G_j a_ij.
    Reconstruct every row independently before allowing any of these values into a trace.
    """
    import torch
    a, v = att.float(), values.float()
    heads, n, keys = a.shape
    w = out_matrix(projection, kind)
    if n != keys or v.shape[0] != n or w.shape[0] % heads:
        raise ValueError("Attention/value layout changed")
    dh = w.shape[0] // heads
    v = expand_values(v, heads, w.shape[0])
    w = w.reshape(heads, dh, -1)
    full = actual.float()
    bias = getattr(projection, "bias", None)
    if bias is not None:
        full = full - bias.float()
    rec = torch.zeros_like(full)
    magnitudes = a.new_zeros(n, n)
    signed = a.new_zeros(n, n)
    norm2 = full.square().sum(-1, keepdim=True)
    for start in range(0, n, 48):
        sl = slice(start, min(start + 48, n))
        p = torch.bmm(v[sl].transpose(0, 1), w).transpose(0, 1).contiguous()
        coeff = a[:, :, sl].permute(2, 1, 0).contiguous()
        gram = p @ p.transpose(1, 2)
        magnitudes[:, sl] = ((coeff @ gram) * coeff).sum(-1).clamp_min(0).sqrt().T
        rec.add_(torch.einsum("jih,jhd->id", coeff, p))
        aligned = torch.einsum("id,jhd->jih", full, p)
        signed[:, sl] = (aligned * coeff).sum(-1).T / norm2.clamp_min(1.e-24)
    err = float((rec - full).abs().max())
    relative = float(torch.linalg.vector_norm(rec - full) / torch.linalg.vector_norm(full).clamp_min(1.e-10))
    if not torch.isfinite(magnitudes).all() or not torch.isfinite(signed).all() or not math.isfinite(relative):
        raise ValueError("Non-finite decomposition")
    if relative > (0.008 if actual.dtype in (torch.float16, torch.bfloat16) else 0.00015) and err > 2.e-5:
        raise ValueError(f"Value reconstruction failed for {kind} (relative error {relative:.3g})")
    total = magnitudes.sum(-1, keepdim=True)
    fraction = magnitudes / total.clamp_min(1.e-24)
    agreement = full.norm(dim=-1) / total.flatten().clamp_min(1.e-24)
    return tuple(to_numpy(t) for t in (magnitudes, fraction, signed, agreement)) + (err, relative)

def common_pca(layers, grouped):
    import torch, numpy as np
    # Compare layers in one coordinate system. Do not mix ESM states with folding frames.
    for family, batch in grouped.items():
        n = len(batch[0][1])
        x = torch.from_numpy(np.concatenate([h for _, h in batch], axis=0)).float()
        x = x.view(len(batch), n, -1)
        x -= x.mean(1, keepdim=True)
        x /= x.square().sum(2).mean(1).sqrt().clamp_min(1.e-9)[:, None, None]
        x = x.flatten(0, 1)
        approximate = min(x.shape) > 400
        if approximate:
            with torch.random.fork_rng(devices=[]):
                torch.manual_seed(7)
                _, _, v = torch.pca_lowrank(x, q=12, center=False, niter=6)
        else:
            v = torch.linalg.svd(x, full_matrices=False).Vh.T
        v = v[:, :3]
        pc = x @ v
        pc = torch.nn.functional.pad(pc, (0, 3 - pc.size(1)))
        radius = max(1.e-5, float(pc.norm(dim=1).max()))
        for i, (li, _) in enumerate(batch):
            sl = slice(i*n, (i+1)*n)
            l = layers[li]
            l.update(pca3=pc[sl].numpy().round(6).tolist(), pcaRadius=radius, pcaGroup=family,
                     pcaVar=(pc[sl].square().sum(0) / x[sl].square().sum().clamp_min(1.e-12)).tolist(),
                     pcaFit="seeded low-rank" if approximate else "SVD")

def experiment_input(c, folder, model, seq, direction, site, mode):
    """Single source of truth for full-mask, left-mask and causal-prefix tests."""
    if not 0 <= site < len(seq) or not supports_lm(c):
        raise ValueError("Choose a model with a readout and a position in the sequence")
    causal = is_causal(c)
    if mode not in (("after",) if causal else ("mask", "prefix")):
        raise ValueError("This readout is unavailable for this checkpoint")
    vocab = vocabulary(c, folder, model)
    ids, off = tokenize(c, folder, seq, direction)
    if [vocab[i] for i in ids[off:off+len(seq)]] != list(seq):
        raise ValueError("Residue IDs failed the exact vocabulary check")
    if any(vocab.count(a) != 1 for a in CANON):
        raise ValueError("The 20-residue conditional distribution requires unique canonical IDs")
    pos = off + site
    if causal:
        ids = ids[:pos+1]
    else:
        ids[pos] = vocab.index("<mask>")
        if mode == "prefix":
            ids = ids[:pos+1] + [vocab.index("<eos>")]
    return vocab, ids, off, pos

def expand_values(values, n_heads, in_dim):
    """Map each query head to its own KV head, including grouped-query attention."""
    if in_dim % n_heads:
        raise ValueError("Attention projection width is incompatible with the head count")
    width = in_dim // n_heads
    v = values.float().reshape(values.shape[0], -1, width)
    if n_heads % v.size(1):
        raise ValueError("Invalid grouped-query layout")
    return v if n_heads == v.size(1) else v.repeat_interleave(n_heads // v.size(1), dim=1)

def paired_metrics(base, changed, source, receiver, causal):
    """RMS by position. Resolve the difference *vector* before taking any norms."""
    import numpy as np
    # Use doubles for differences and for the additive check, including small changes.
    h0, a0, m0 = base
    h1, a1, m1 = changed
    if h0.shape != h1.shape or a0.shape != a1.shape or m0.shape != m1.shape:
        raise ValueError("Unmatched traces")
    if any(not np.isfinite(t).all() for t in (h0, h1, a0, a1, m0, m1)):
        raise ValueError("Non-finite activation")
    n_layers, n_tokens, width = h0.shape
    if a0.shape != m0.shape or a0.shape != (n_layers-1, width):
        raise ValueError("Missing receiver branch measurements")
    rr = np.empty((n_layers, n_tokens), dtype=np.float64)
    rel = np.zeros_like(rr)
    for k in range(n_layers):
        diff = h1[k].astype(np.float64) - h0[k]
        rr[k] = np.linalg.norm(diff, axis=-1) / math.sqrt(width)
        ref = np.linalg.norm(h0[k].astype(np.float64), axis=-1) / math.sqrt(width)
        np.divide(rr[k], ref, out=rel[k], where=ref > 1.e-12)
    outside = float(np.max(np.delete(rr[0], source), initial=0))
    earlier = float(np.max(rr[:, :source], initial=0)) if causal else None
    if max(outside, earlier or 0.) > 2.e-5:
        raise ValueError("Unexpected change at an unaffected embedding or an earlier causal position")
    d = h1[:, receiver].astype(np.float64) - h0[:, receiver]
    da = a1.astype(np.float64) - a0
    dm = m1.astype(np.float64) - m0
    # h_l = h_(l-1) + a_l + m_l for the supported LM architectures.
    err = d[1:] - (d[:-1] + da + dm)
    scale = np.maximum(1., np.abs(h1[1:, receiver]) + np.abs(h0[1:, receiver]) +
                       np.abs(a1) + np.abs(a0) + np.abs(m1) + np.abs(m0))
    if (np.abs(err) > 2.e-5 + 2.e-5*scale).any():
        raise ValueError("Paired residual contributions failed to reconstruct the receiver")
    # A common unit direction within each block lets opposing contributions cancel.
    norm = np.linalg.norm(d[1:], axis=-1)
    unit = np.divide(d[1:], norm[:, None], out=np.zeros_like(d[1:]), where=norm[:, None]>1.e-12)
    def projection(v):
        return (np.sum(v*unit, axis=-1) / math.sqrt(width)).tolist()
    def rms(v):
        return (np.linalg.norm(v, axis=-1) / math.sqrt(width)).tolist()
    return dict(rms=rr.tolist(), relative=rel.tolist(), receiver=receiver, source=source,
                carry=projection(d[:-1]), attention=projection(da), mlp=projection(dm),
                attentionRMS=rms(da), mlpRMS=rms(dm), defined=(norm > 1.e-12).tolist(),
                maxClosureAbs=float(np.max(np.abs(err), initial=0)),
                outsideEmbeddingRMS=outside, earlierCausalRMS=earlier)

def split_attention_changes(base, changed, route0, route1, projections, kind, effects):
    """Symmetric product difference, resolved by sending token, at the same receiving query."""
    import torch, numpy as np
    # Δ(A V) = ΔA · (V1 + V0)/2 + (A1 + A0)/2 · ΔV, exactly for finite changes.
    # This allocates the interaction equally. It does not require either path to be independent.
    h0, a0, _ = base
    h1, a1, _ = changed
    z = effects["receiver"]
    depth, ntok, width = h0.shape
    if len(route0) != depth-1 or len(route1) != depth-1 or len(projections) != depth-1:
        raise ValueError("Incomplete paired attention measurements")
    weight_part, value_part = [], []
    max_error = max_scalar_error = 0.
    for k, (proj, _, _) in enumerate(projections):
        w = out_matrix(proj, kind)
        def unpack(record):
            prob, val = record
            n, heads = prob.shape
            if n != ntok or val.shape[0] != n or not np.isfinite(val).all() or not np.isfinite(prob).all():
                raise ValueError("Invalid attention/value tensor")
            if not np.allclose(prob.sum(0), 1., atol=2.e-5) or w.shape[0] % heads:
                raise ValueError("Invalid paired query row or head width")
            # Repeat KV heads in query order for grouped-query models.
            d = w.shape[0] // heads
            val = val.reshape(n, -1, d)
            if heads % val.shape[1]:
                raise ValueError("Invalid paired KV expansion")
            if val.shape[1] != heads:
                val = np.repeat(val, heads // val.shape[1], axis=1)
            return prob.astype(np.float64), val.astype(np.float64)
        A, V = unpack(route0[k])
        B, U = unpack(route1[k])
        reweight = (B-A)[:, :, None] * ((U+V)*.5)
        update = ((B+A)*.5)[:, :, None] * (U-V)
        # Reconstruct the entire receiver vector, including keys outside the residue sequence.
        total = (reweight.sum(0)+update.sum(0)).ravel()
        reconstructed = to_numpy(torch.from_numpy(total).to(w) @ w)
        actual = a1[k].astype(np.float64) - a0[k]
        err = float(np.max(np.abs(reconstructed-actual)))
        if not np.allclose(reconstructed, actual, atol=3.e-4, rtol=3.e-4):
            raise ValueError(f"Attention changes do not reconstruct block {k+1} ({err:.4g})")
        max_error = max(max_error, err)
        dh = h1[k+1,z].astype(np.float64)-h0[k+1,z]
        norm = np.linalg.norm(dh)
        axis = dh/(math.sqrt(width)*norm) if norm > 1.e-12 else np.zeros_like(dh)
        # Project the axis backwards once. This avoids forming an N × heads × width tensor.
        read = to_numpy(w @ torch.from_numpy(axis).to(w)).reshape(V.shape[1:])
        def project(term):
            return np.einsum("nhd,hd->n", term, read)
        wa, vv = project(reweight), project(update)
        scalar_error = abs(float(wa.sum()+vv.sum()) - effects["attention"][k])
        if not math.isfinite(scalar_error) or scalar_error > 3.e-4*(1+abs(effects["attention"][k])):
            raise ValueError("Source projections disagree with the observed attention contribution")
        max_scalar_error = max(max_scalar_error, scalar_error)
        weight_part.append(wa.tolist())
        value_part.append(vv.tolist())
    return dict(weights=weight_part, values=value_part, vectorError=max_error, projectionError=max_scalar_error,
                axes=["receiving block 1..L", "sending token in inputIds at the previous depth"],
                definition="Signed RMS projections on each block's receiver change. ΔA × mean(V) and mean(A) × ΔV are projected through the output matrix. Both means use the two contexts. Include all keys and both terms to recover the attention bar. Undefined directions are stored as zero with effects.defined=false.")

def compute_apc(mat):
    import numpy as np
    s = 0.5 * (mat.astype(np.float64) + mat.astype(np.float64).T)
    np.fill_diagonal(s, 0.0)
    tot = float(s.sum())
    apc = s - (s.sum(axis=1, keepdims=True) @ s.sum(axis=0, keepdims=True)) / tot if tot > 1e-12 else s
    np.fill_diagonal(apc, 0.0)
    return apc

def update_rollout(flow_mat, prev_rollout):
    """Compose receiver-row <- sender-column transitions in forward depth order.

    With rows as receivers, the new transition acts on the left. Special tokens are
    retained until the final crop so boundary-mediated routes are not erased.
    """
    import numpy as np
    n = flow_mat.shape[0]
    a_res = 0.5 * flow_mat.astype(np.float64) + 0.5 * np.eye(n, dtype=np.float64)
    cur = a_res if prev_rollout is None else (a_res @ prev_rollout)
    return cur / np.maximum(cur.sum(axis=-1, keepdims=True), 1e-12)

def extract_bidirectional_flow(flow_mat, top_k=5):
    import numpy as np
    n = flow_mat.shape[0]
    flow_in, flow_out = [], []
    sep = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :]).astype(np.float64)
    no_diag = flow_mat.copy()
    np.fill_diagonal(no_diag, 0.0)
    hub_scores = [round(float(v), 4) for v in no_diag.sum(axis=0)]
    mean_dist = round(float(((no_diag * sep).sum(axis=1) / np.maximum(no_diag.sum(axis=1), 1e-12)).mean()), 3)
    for i in range(n):
        row = flow_mat[i]
        e_in = []
        for idx in np.argsort(-row):
            j = int(idx)
            if j == i:
                continue
            w = float(row[j])
            if w <= 0:
                break
            e_in.append([j, w])
            if len(e_in) >= top_k:
                break
        flow_in.append([float(row[i]), e_in])
        col = flow_mat[:, i]
        e_out = []
        for idx in np.argsort(-col):
            j = int(idx)
            if j == i:
                continue
            w = float(col[j])
            if w <= 0:
                break
            e_out.append([j, w])
            if len(e_out) >= top_k:
                break
        flow_out.append(e_out)
    return flow_in, flow_out, hub_scores, mean_dist

def compute_auroc(scores, labels):
    import numpy as np
    s, y = np.asarray(scores, dtype=np.float64), np.asarray(labels, dtype=np.int64)
    n_pos, n_neg = int(y.sum()), len(y) - int(y.sum())
    if n_pos == 0 or n_neg == 0:
        return None
    order = np.argsort(s)
    ranks = np.empty_like(order, dtype=np.float64)
    ranks[order] = np.arange(1, len(s) + 1, dtype=np.float64)
    sorted_s = s[order]
    i = 0
    while i < len(sorted_s):
        j = i + 1
        while j < len(sorted_s) and sorted_s[j] == sorted_s[i]:
            j += 1
        if j - i > 1:
            ranks[order[i:j]] = 0.5 * (i + 1 + j)
        i = j
    return round(float((float(ranks[y == 1].sum()) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)), 4)

def evaluate_contact_matrix(score_mat, freq_mat, min_sep=6):
    import numpy as np
    n = score_mat.shape[0]
    iu, ju = np.triu_indices(n, k=min_sep)
    if len(iu) == 0:
        return None, None
    s = score_mat[iu, ju].astype(np.float64)
    y = (freq_mat[iu, ju] >= 0.5).astype(np.int64)
    valid = np.isfinite(s) & np.isfinite(freq_mat[iu, ju])
    s, y = s[valid], y[valid]
    if len(s) == 0 or y.sum() == 0:
        return None, None
    k = min(len(s), max(1, n // 5))
    # Expected precision for a uniform tie break at the selection boundary.
    cut = np.partition(s, len(s)-k)[len(s)-k]
    fixed = s > cut
    hits = y[fixed].sum() + (k-int(fixed.sum()))*y[s == cut].mean()
    return round(float(hits/k), 4), compute_auroc(s, y)
