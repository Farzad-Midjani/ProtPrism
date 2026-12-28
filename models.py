"""Checkpoint loading and model-architecture adapters."""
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
from utils import fetch, progress

_active = None

def _find_subseq(tokens, target):
    """Find exact contiguous residue alignment inside tokenizer output tokens."""
    n = len(target)
    for start in range(len(tokens) - n + 1):
        if all(tokens[start + i].strip("▁ ") == target[i] for i in range(n)):
            return start
    return -1

def tokenize(c, folder, seq, direction="nc"):
    k = c["kind"]
    tok = folder / c["tok"]
    if k in ("esm", "fold", "bert"):
        vocab = tok.read_text("utf-8").splitlines()
        ids = [vocab.index(a) for a in seq]
        if k == "fold":
            from transformers.models.esm.openfold_utils import residue_constants as rc
            if vocab[:21] != list(rc.restypes_with_x):
                raise ValueError("The folding vocabulary has changed order")
            return ids, 0
        start, end = ("[CLS]", "[SEP]") if k == "bert" else ("<cls>", "<eos>")
        return [vocab.index(start)] + ids + [vocab.index(end)], 1
    if k == "gpt":
        from tokenizers import Tokenizer
        tk = Tokenizer.from_file(str(tok))
        t = tk.encode(seq)
        if t.tokens == ["<cls>", *list(seq), "<eos>"]:
            return t.ids, 1
        # Some tokenizer revisions leave special tokens to the caller.
        if t.tokens == list(seq) and all(tk.token_to_id(x) is not None for x in ("<cls>", "<eos>")):
            return [tk.token_to_id("<cls>"), *t.ids, tk.token_to_id("<eos>")], 1
        raise ValueError("Causal token alignment failed")
    if k == "mixtral":
        from tokenizers import Tokenizer
        tk = Tokenizer.from_file(str(tok))
        vmap = tk.get_vocab()
        dir_tok = "2" if direction == "cn" else "1"
        bos_id = vmap.get("<|bos|>", vmap.get("<s>", vmap.get("<bos>")))
        dir_id = vmap.get(dir_tok)
        if dir_id is None:
            raise ValueError("ProtGPT3 directional token missing from tokenizer.json")
        res_ids = []
        for a in seq:
            tid = vmap.get(a)
            if tid is None:
                raise ValueError("Unsupported residue for ProtGPT3: " + a)
            res_ids.append(int(tid))
        prefix = ([int(bos_id)] if bos_id is not None else []) + [int(dir_id)]
        return prefix + res_ids, len(prefix)
    if k == "progen":
        from tokenizers import Tokenizer
        tk = Tokenizer.from_file(str(tok))
        vmap = tk.get_vocab()
        start_tok = "2" if direction == "cn" else "1"
        end_tok = "1" if direction == "cn" else "2"
        enc = tk.encode(start_tok + seq + end_tok)
        off = _find_subseq(enc.tokens, list(seq))
        if off >= 1:
            return enc.ids, off
        s_id, e_id = vmap[start_tok], vmap[end_tok]
        ids = [int(s_id)] + [int(vmap[a]) for a in seq] + [int(e_id)]
        return ids, 1
    if k == "rita":
        if "X" in seq:
            raise ValueError("RITA requires the 20 standard amino acids.")
        from tokenizers import Tokenizer
        tk = Tokenizer.from_file(str(tok))
        vmap = tk.get_vocab()
        enc = tk.encode(seq)
        off = _find_subseq(enc.tokens, list(seq))
        if off >= 0:
            ids = list(enc.ids)
            if off == 0:
                bos_id = next((int(vmap[cand]) for cand in ("<EOS>", "<BOS>", "<s>", "<|endoftext|>", "<cls>") if cand in vmap), None)
                if bos_id is not None:
                    ids = [bos_id] + ids
                    off = 1
            return ids, off
        bos_id = next((int(vmap[cand]) for cand in ("<EOS>", "<BOS>", "<s>") if cand in vmap), None)
        if bos_id is None:
            raise ValueError("RITA has no recognized start token")
        ids = [bos_id] + [int(vmap[a]) for a in seq]
        return ids, 1
    if k == "ankh":
        from tokenizers import Tokenizer
        t = Tokenizer.from_file(str(tok)).encode(list(seq), is_pretokenized=True)
        if t.tokens != list(seq) + ["</s>"]:
            raise ValueError("Unexpected Ankh token alignment")
        return t.ids, 0
    import sentencepiece as spm
    sp = spm.SentencePieceProcessor(model_proto=tok.read_bytes())
    ids = sp.encode(" ".join(seq), out_type=int)
    if [sp.id_to_piece(i) for i in ids] != ["▁" + a for a in seq]:
        raise ValueError("SentencePiece alignment failed")
    if k == "albert":
        return [sp.piece_to_id("[CLS]")] + ids + [sp.piece_to_id("[SEP]")], 1
    return ids + [sp.eos_id()], 0

def local_decoder(c, folder):
    """Eager, single-chain inference. Only tensor files and JSON are read from the Hub.
    RITA uses split-half rotary coordinates and sequential residuals. ProGen2-small
    stores eight partitions of Q,V,K, with adjacent-pair RoPE and parallel residuals.
    """
    import torch
    from torch import nn
    from types import SimpleNamespace
    from safetensors.torch import load_file
    cfg = SimpleNamespace(**json.loads((folder / "config.json").read_text("utf-8")))
    parallel = c["kind"] == "progen"
    width, hidden, heads = c["width"], c["ff"], c["heads"]
    d = width // heads
    rd = cfg.rotary_dim if parallel else d

    class Attention(nn.Module):
        def __init__(self):
            super().__init__()
            if parallel:
                self.qkv_proj = nn.Linear(width, width * 3, bias=False)
                self.out_proj = nn.Linear(width, width, bias=False)
            else:
                self.key, self.query, self.value, self.proj = (nn.Linear(width, width) for _ in range(4))
                self.rotary_embedding = nn.Module()
                self.rotary_embedding.register_buffer("inv_freq", torch.empty(rd // 2))

        def forward(self, x, mask):
            b, n, _ = x.shape
            def split(y):
                return y.reshape(b, n, heads, d).transpose(1, 2)
            if parallel:
                q, v, k = map(split, self.qkv_proj(x).reshape(b, n, 8, -1).chunk(3, -1))
                freq = 10000.0 ** (-torch.arange(0, rd, 2, device=x.device).float() / rd)
            else:
                q, k, v = (split(f(x)) for f in (self.query, self.key, self.value))
                freq = self.rotary_embedding.inv_freq
            phase = torch.outer(torch.arange(n, device=x.device).float(), freq)
            angle = phase.repeat_interleave(2, dim=-1) if parallel else torch.cat((phase, phase), -1)
            cs, sn = angle.cos(), angle.sin()
            def rotate(t):
                z = t[..., :rd]
                if parallel:
                    ortho = torch.stack((-z[..., 1::2], z[..., ::2]), -1).flatten(-2)
                else:
                    a, b = z.chunk(2, -1)
                    ortho = torch.cat((-b, a), -1)
                return torch.cat((z * cs + ortho * sn, t[..., rd:]), -1)
            scores = (rotate(q) @ rotate(k).transpose(-1, -2)) / math.sqrt(d)
            att = scores.masked_fill(mask, -torch.inf).softmax(-1)
            out = (att @ v).transpose(1, 2).reshape(b, n, width)
            return (self.out_proj if parallel else self.proj)(out), att

    class Block(nn.Module):
        def __init__(self):
            super().__init__()
            if parallel:
                self.ln_1 = nn.LayerNorm(width, eps=cfg.layer_norm_epsilon)
                self.attn = Attention()
                self.mlp = nn.Module()
                self.mlp.fc_in = nn.Linear(width, hidden)
                self.mlp.fc_out = nn.Linear(hidden, width)
            else:
                self.attn_norm = nn.LayerNorm(width)
                self.self_attention = Attention()
                self.mlp_norm = nn.LayerNorm(width)
                self.mlp = nn.Sequential(nn.Linear(width, hidden), nn.GELU(approximate="tanh"), nn.Linear(hidden, width))

        def forward(self, x, mask):
            if parallel:
                z = self.ln_1(x)
                delta, att = self.attn(z, mask)
                y = self.mlp.fc_out(torch.nn.functional.gelu(self.mlp.fc_in(z), approximate="tanh"))
                return delta + y + x, att
            delta, att = self.self_attention(self.attn_norm(x), mask)
            x = x + delta
            return x + self.mlp(self.mlp_norm(x)), att

    class Decoder(nn.Module):
        def __init__(self):
            super().__init__()
            self.config = cfg
            cfg.max_position_embeddings = cfg.n_positions if parallel else cfg.max_seq_len
            t = self.transformer = nn.Module()
            emb = nn.Embedding(cfg.vocab_size, width)
            layers = nn.ModuleList(Block() for _ in range(c["depth"]))
            norm = nn.LayerNorm(width)
            if parallel:
                t.wte, t.h, t.ln_f = emb, layers, norm
            else:
                t.embedding, t.layers, t.final_norm = emb, layers, norm
            self.lm_head = nn.Linear(width, cfg.vocab_size, bias=parallel)

        def forward(self, input_ids, output_attentions=False, **kwargs):
            t = self.transformer
            x = (t.wte if parallel else t.embedding)(input_ids)
            n = x.size(1)
            mask = torch.ones(n, n, device=x.device, dtype=torch.bool).triu(1)
            hs, aa = [], []
            for block in (t.h if parallel else t.layers):
                hs.append(x)
                x, a = block(x, mask)
                if output_attentions:
                    aa.append(a)
            x = (t.ln_f if parallel else t.final_norm)(x)
            return SimpleNamespace(logits=self.lm_head(x), hidden_states=tuple(hs + [x]),
                                   attentions=tuple(aa) if aa else None)
    with torch.device("meta"):
        decoder = Decoder()
    weights = load_file(str(folder / c["weights"]), device="cpu")
    decoder.load_state_dict(weights, strict=True, assign=True)
    return decoder.float()

def load_model(key, device):
    global _active
    import torch, transformers as tr, psutil
    c = CAT[key]
    k = c["kind"]
    if _active and _active[:2] == (key, device):
        progress("Reusing the loaded model", 78)
        return _active[2:]
    _active = None
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
    if device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA is unavailable. Select CPU or check the NVIDIA driver.")
    if device == "cuda":
        fp32_est = (c["size"] * (2.0 if k in ("mixtral", "rita") else 1.0)) / 1e9 + 0.9
        need = (10.0 if k == "fold" else (5.8 if k == "t5" else fp32_est))
        if torch.cuda.mem_get_info()[0] / 1e9 < need:
            raise RuntimeError(f"Less than {need:.1f} GB of free GPU memory. Free VRAM or select CPU.")
    if k == "fold" and psutil.virtual_memory().available < 4 * 10 ** 9:
        raise RuntimeError("ESMFold needs more available memory for working tensors. Close other apps or try a smaller model.")
    folder = fetch(c)
    progress("Opening verified weights · " + device.upper(), 71)
    model_cls = {
        "esm": tr.EsmForMaskedLM, "gpt": tr.GPT2LMHeadModel, "mixtral": tr.MixtralForCausalLM,
        "progen": tr.AutoModelForCausalLM, "rita": tr.AutoModelForCausalLM,
        "bert": tr.BertModel, "albert": tr.AlbertModel,
        "ankh": tr.T5EncoderModel, "t5": tr.T5EncoderModel, "fold": tr.EsmForProteinFolding
    }[k]
    info = {}
    if k == "fold":
        from transformers.integrations.accelerate import init_empty_weights
        from transformers.modeling_utils import no_init_weights
        cfg = tr.EsmConfig.from_pretrained(str(folder), local_files_only=True)
        cfg._attn_implementation = "eager"
        with no_init_weights(), init_empty_weights():
            m = model_cls(cfg)
        m.esm.contact_head = None
        weights = torch.load(folder / c["weights"], weights_only=True, map_location="cpu", mmap=True)
        weights.pop("esm.embeddings.position_ids", None)
        weights.pop("esm.embeddings.position_embeddings.weight", None)
        m.load_state_dict(weights, strict=True, assign=True)
        if any(p.is_meta for p in m.parameters()):
            raise ValueError("Uninitialized folding parameters")
        del weights
    elif k in ("progen", "rita"):
        m = local_decoder(c, folder)
    else:
        kw = dict(local_files_only=True, use_safetensors=c["weights"].endswith(".safetensors"),
                  output_loading_info=True, attn_implementation="eager", dtype=torch.float32)
        if not c["weights"].endswith(".safetensors"):
            kw["weights_only"] = True
        if k in ("albert", "bert"):
            kw["add_pooling_layer"] = False
        try:
            m, info = model_cls.from_pretrained(str(folder), **kw)
        except TypeError:
            kw["torch_dtype"] = kw.pop("dtype")
            m, info = model_cls.from_pretrained(str(folder), **kw)
    missing = [n for n in info.get("missing_keys", []) if not n.endswith("position_ids") and "rotary" not in n.lower()]
    if key == "esm1v" and {n.removeprefix("esm.") for n in missing} == {"contact_head.regression.bias", "contact_head.regression.weight"}:
        m.esm.contact_head = None
        missing = []
    if missing or info.get("mismatched_keys") or info.get("error_msgs"):
        raise ValueError("Incomplete checkpoint for this implementation. Missing " + str(missing[:4]))
    m.eval().requires_grad_(False)
    if k == "fold":
        m.trunk.set_chunk_size(48)
        if device == "cuda":
            m.esm.half()
    m.to(device)
    _active = (key, device, m, folder)
    return m, folder

def inventory(model, kind):
    rows = []
    for name, p in model.named_parameters():
        m = re.search(r"(?:^|\.)(?:encoder\.layer|encoder\.block|transformer\.h|transformer\.layers|model\.layers|trunk\.blocks)\.(\d+)\.", name)
        block = int(m[1]) + 1 if m else None
        if name.startswith("trunk.structure_module."):
            group = "Structure module"
        elif name.startswith("trunk.blocks."):
            group = "Folding trunk"
        elif name.startswith("trunk."):
            group = "Recycle & projections"
        elif name.startswith(("transformer.wte.", "transformer.wpe.", "model.embed_tokens.", "transformer.embedding.")) or "embedding" in name or name.startswith("shared."):
            group = "Embeddings"
        elif "block_sparse_moe.gate" in name:
            group = "MoE Router gate"
        elif "block_sparse_moe.experts" in name:
            group = "MoE Experts"
        elif ".ln_" in name or "LayerNorm" in name or "layer_norm" in name or "layernorm" in name.lower() or name.endswith(".norm.weight"):
            group = "Normalization"
        elif any(a in name.lower() for a in ("attention.", "selfattention.", "self_attn.", ".attn.", "self_attention.")):
            group = "Self-attention"
        elif any(a in name for a in ("intermediate.", "output.dense", "DenseReluDense", "ffn.", "ffn_output.", ".mlp.")):
            group = "Feed-forward"
        elif "head" in name:
            group = "Output heads"
        else:
            group = "Other projections"
        owner = ("trunk" if name.startswith("trunk.blocks.") else "encoder") if m else ""
        if name.startswith("trunk.structure_module."):
            owner = "ipa"
        if "albert_layer_groups." in name:
            owner = "shared"
        if kind == "fold" and name.startswith("esm."):
            group = "ESM-2 · " + group
        rows.append([name, group, p.numel(), list(p.shape), owner, block, str(p.dtype).split(".")[-1]])
    return rows

def to_numpy(t):
    return t.detach().float().cpu().contiguous().numpy()

def branches(model, k):
    import torch.nn as nn
    if k == "gpt":
        return [(b.attn.c_proj, b.mlp.c_proj, "GELU (tanh)") for b in model.transformer.h]
    if k == "mixtral":
        return [(b.self_attn.o_proj, b.block_sparse_moe, "SiLU (MoE top-2)") for b in model.model.layers]
    if k == "progen":
        return [(b.attn.out_proj, b.mlp.fc_out, "GELU (parallel)") for b in model.transformer.h]
    if k == "rita":
        return [(b.self_attention.proj, b.mlp[2], "GELU (tanh)") for b in model.transformer.layers]
    if k == "esm":
        return [(b.attention.output.dense, b.output.dense, "GELU") for b in model.esm.encoder.layer]
    if k == "bert":
        return [(b.attention.output.dense, b.output.dense, "GELU") for b in model.encoder.layer]
    if k == "albert":
        return [(b.attention.dense, b.ffn_output, "GELU") for g in model.encoder.albert_layer_groups for b in g.albert_layers]
    if k in ("ankh", "t5"):
        return [(b.layer[0].SelfAttention.o, b.layer[-1].DenseReluDense.wo,
                 "Gated product" if model.config.is_gated_act else str(model.config.dense_act_fn))
                for b in model.encoder.block]
    return []

def final_norm_module(model, k):
    if k == "esm":
        return model.esm.encoder.emb_layer_norm_after
    if k == "gpt":
        return model.transformer.ln_f
    if k == "mixtral":
        return model.model.norm
    if k == "progen":
        return model.transformer.ln_f
    if k == "rita":
        return model.transformer.final_norm
    raise ValueError("Unsupported readout norm for " + k)

def vocabulary(c, folder, model=None):
    p = folder / c["tok"]
    if c["kind"] == "esm":
        vlist = p.read_text("utf-8").splitlines()
    else:
        from tokenizers import Tokenizer
        tk = Tokenizer.from_file(str(p))
        v = tk.get_vocab()
        max_id = max(v.values()) if v else -1
        vlist = [f"<unused_{i}>" for i in range(max_id + 1)]
        for tok_str, tid in v.items():
            vlist[tid] = tok_str
    if model is not None:
        n_out = None
        if hasattr(model, "lm_head") and hasattr(model.lm_head, "out_features"):
            n_out = int(model.lm_head.out_features)
        elif hasattr(model.config, "vocab_size"):
            n_out = int(model.config.vocab_size)
        if n_out is not None and len(vlist) < n_out:
            vlist.extend(f"<unused_{i}>" for i in range(len(vlist), n_out))
        elif n_out is not None and len(vlist) > n_out:
            vlist = vlist[:n_out]
    return vlist

def forward_traced(model, c, x, mask, need_attentions=True, need_router=False):
    k = c["kind"]
    kw = dict(input_ids=x, output_hidden_states=True, output_attentions=need_attentions, return_dict=True)
    if k != "progen":
        kw["attention_mask"] = mask
    if is_causal(c):
        kw["use_cache"] = False
    if k == "mixtral" and need_router:
        kw["output_router_logits"] = True
    out = model(**kw)
    return getattr(out, "logits", None), out.hidden_states, out.attentions, getattr(out, "router_logits", None)
