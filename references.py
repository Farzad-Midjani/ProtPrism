"""Optional structure-reference retrieval and alignment."""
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
from utils import *

def fetch_rcsb_reference(seq):
    info = KNOWN_RCSB.get(seq)
    if not info:
        return None
    pdb_id, chain_id, method = info
    PDB_CACHE.mkdir(parents=True, exist_ok=True)
    cached = PDB_CACHE / f"{pdb_id}_{chain_id}.json"
    if cached.is_file():
        try:
            obj = json.loads(cached.read_text("utf-8"))
            if obj.get("seq") == seq and len(obj.get("models", [[]])[0]) == len(seq):
                return obj
        except Exception:
            pass
    try:
        import requests
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.pdb", timeout=(5, 10), headers={"User-Agent": "ProtPrism/12.0"})
        r.raise_for_status()
        pdb_text = r.text
    except Exception:
        return None
    residues, seen = [], {}
    for line in pdb_text.splitlines():
        if line.startswith("ENDMDL") and residues:
            break
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM") or line[21:22].strip() != chain_id:
            continue
        if line[16:17].strip() not in ("", "A", "1"):
            continue
        resname, atom = line[17:20].strip(), line[12:16].strip()
        resseq = (line[22:26].strip(), line[26:27].strip())
        if rec == "HETATM" and resname not in ("MSE", "CRO"):
            continue
        try:
            xyz = [int(round(float(line[30:38]) * 1000)), int(round(float(line[38:46]) * 1000)), int(round(float(line[46:54]) * 1000))]
        except ValueError:
            continue
        if resname == "CRO":
            if atom in ("CA1", "CA2", "CA3"):
                sub = {"CA1": ("S", "1"), "CA2": ("Y", "2"), "CA3": ("G", "3")}[atom]
                key = (resseq[0], sub[1])
                if key not in seen:
                    seen[key] = {"aa": sub[0], "CA": xyz, "CB": xyz}
                    residues.append(seen[key])
            continue
        aa = AA3_TO_1.get(resname)
        if not aa or atom not in ("CA", "CB"):
            continue
        if resseq not in seen:
            seen[resseq] = {"aa": aa}
            residues.append(seen[resseq])
        seen[resseq][atom] = xyz
    pdb_seq = "".join(item["aa"] for item in residues)
    n = len(seq)
    aligned = [None] * n
    if pdb_seq == seq:
        for idx, item in enumerate(residues):
            aligned[idx] = item
    else:
        import difflib
        for a0, b0, sz in difflib.SequenceMatcher(None, seq, pdb_seq, autojunk=False).get_matching_blocks():
            for off in range(sz):
                aligned[a0 + off] = residues[b0 + off]
    if sum(1 for x in aligned if x and "CA" in x) < int(0.85 * n):
        return None
    valid_idx = [i for i, x in enumerate(aligned) if x and "CA" in x]
    model_atoms, missing_mask = [], []
    for i in range(n):
        item = aligned[i]
        if item and "CA" in item:
            ca, cb = item["CA"], item.get("CB")
            model_atoms.append(ca + cb if (cb and seq[i] != "G") else ca)
            missing_mask.append(False)
        else:
            nearest = min(valid_idx, key=lambda k: abs(k - i))
            model_atoms.append(list(aligned[nearest]["CA"]))
            missing_mask.append(True)
    obj = {"seq": seq, "pdb": pdb_id, "chain": chain_id, "method": method,
           "source": f"https://files.rcsb.org/download/{pdb_id}.pdb", "units": "0.001 Å",
           "atoms": "CA xyz followed by CB xyz except Gly", "missing": missing_mask, "models": [model_atoms]}
    try:
        cached.write_text(json.dumps(obj), encoding="utf-8")
    except OSError:
        pass
    return obj

def reference_map(seq, save, archive, meta):
    import numpy as np
    ref = json.loads((BASE / "reference.json").read_text("utf-8")).get(seq)
    if ref is None:
        ref = fetch_rcsb_reference(seq)
    if ref is None:
        return None
    if not ref.get("models") or any(len(conf) != len(seq) for conf in ref["models"]) or any(
        len(coords) not in (3, 6) for conf in ref["models"] for coords in conf):
        meta["referenceWarning"] = "Reference omitted because its residue alignment is incomplete."
        return None
    archive.writestr("reference.json", json.dumps(ref, ensure_ascii=False))
    if any(ref.get("missing", [])):
        meta["referenceWarning"] = "Some residues are unresolved in the deposited structure. Their pair scores are masked and excluded from contact metrics."
    xyz = np.array([[a[-3:] for a in conformer] for conformer in ref["models"]], dtype=np.float64) / 1000.0
    dist = np.linalg.norm(xyz[:, :, None, :] - xyz[:, None, :, :], axis=-1)
    freq = (dist < 8.0).mean(0)
    med = np.median(dist, axis=0)
    missing = ref.get("missing")
    if missing:
        m_arr = np.asarray(missing, dtype=bool)
        bad = m_arr[:, None] | m_arr[None, :]
        freq[bad] = np.nan
        med[bad] = np.nan
    np.fill_diagonal(freq, 0.0)
    save("frequency.npy", freq)
    save("median.npy", med)
    meta["ref"] = {k: v for k, v in ref.items() if k not in ("models", "seq", "missing")}
    meta["ref"].update(count=len(xyz), definition="Cβ (Gly Cα) < 8 Å. Vote ≥ 50% across deposited models.",
                       ca=[[v / 1000.0 for v in x[:3]] for x in ref["models"][0]])
    return freq
