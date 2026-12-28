"""Sequence-level biochemical descriptors."""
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

from config import KD_HYDRO

def compute_biophysics(seq):
    """Approximate free-chain descriptors: GRAVY, net charge (pH 7.4), est. pI, aromaticity, Shannon complexity."""
    n = max(1, len(seq))
    gravy = sum(KD_HYDRO.get(a, 0.0) for a in seq) / n
    arom = sum(a in "FWY" for a in seq) / n
    counts = {}
    for a in seq:
        counts[a] = counts.get(a, 0) + 1
    ent = -sum((v / n) * math.log2(v / n) for v in counts.values() if v > 0)
    def net_charge(ph):
        pos = (1.0 / (1.0 + 10.0 ** (ph - 8.0))
               + counts.get("K", 0) / (1.0 + 10.0 ** (ph - 10.5))
               + counts.get("R", 0) / (1.0 + 10.0 ** (ph - 12.5))
               + counts.get("H", 0) / (1.0 + 10.0 ** (ph - 6.0)))
        neg = (1.0 / (1.0 + 10.0 ** (3.1 - ph))
               + counts.get("D", 0) / (1.0 + 10.0 ** (3.9 - ph))
               + counts.get("E", 0) / (1.0 + 10.0 ** (4.1 - ph))
               + counts.get("C", 0) / (1.0 + 10.0 ** (8.3 - ph))
               + counts.get("Y", 0) / (1.0 + 10.0 ** (10.1 - ph)))
        return pos - neg
    lo, hi = 1.0, 14.0
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        if net_charge(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    pi_val = 0.5 * (lo + hi)
    q74 = net_charge(7.4)
    max_run = cur_run = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur_run += 1
            if cur_run > max_run:
                max_run = cur_run
        else:
            cur_run = 1
    lcr = (ent < 2.2 and len(seq) >= 12) or max_run >= 5
    if "X" in seq:
        return dict(length=len(seq), gravy=None, charge74=None, pI=None, aromaticity=None,
                    complexity=round(ent, 3), maxRun=max_run, lcrWarning=bool(lcr), unknown=seq.count("X"))
    return dict(
        length=len(seq), gravy=round(gravy, 3), charge74=round(q74, 2),
        pI=round(pi_val, 2), aromaticity=round(arom, 3),
        complexity=round(ent, 3), maxRun=max_run, lcrWarning=bool(lcr),
    )
