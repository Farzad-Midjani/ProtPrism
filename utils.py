"""I/O, integrity checks, and status reporting."""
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

from config import CACHE

def emit(**obj):
    print(json.dumps(obj, ensure_ascii=True, allow_nan=False), flush=True)

def progress(msg, pct, **extra):
    emit(phase=msg, progress=round(pct, 1), **extra)

def file_sha256(path):
    sha = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(4 << 20), b""):
            sha.update(buf)
    return sha.hexdigest()

def check_file(path, digest=None, size=None):
    if not path.is_file():
        return False
    if size and path.stat().st_size != size:
        return False
    if digest:
        return file_sha256(path) == digest
    return path.stat().st_size > 0

def fetch(c):
    import requests
    from filelock import FileLock
    folder = CACHE / c["repo"] / c["rev"]
    folder.mkdir(parents=True, exist_ok=True)
    if not re.fullmatch(r"[a-f0-9]{40}", c["rev"]) or not c.get("sha256"):
        raise ValueError("Missing checkpoint integrity information")
    items = list(c["sha256"].items())
    est_total = max(1, int(c.get("size", 1)))
    for name, digest in items:
        target = folder / name
        is_weight = name == c["weights"]
        strict_size = c["size"] if is_weight else None
        progress("Checking " + name, 4)
        with FileLock(str(target) + ".lock", timeout=600):
            if check_file(target, digest, strict_size):
                continue
            url = "https://huggingface.co/{}/resolve/{}/{}".format(c["repo"], c["rev"], name)
            part = target.with_suffix(target.suffix + ".part")
            for attempt in range(4):
                saved = part.stat().st_size if part.exists() and is_weight else 0
                if strict_size and saved >= strict_size:
                    if check_file(part, digest, strict_size):
                        part.replace(target)
                        break
                    part.unlink(missing_ok=True)
                    saved = 0
                if is_weight and shutil.disk_usage(folder).free < max(est_total - saved, 0) + (256 << 20):
                    raise OSError("Insufficient disk space for " + name + " and trace data in " + str(folder))
                headers = {"Accept-Encoding": "identity", "User-Agent": "ProtPrism/12.0"}
                if saved:
                    headers["Range"] = "bytes=" + str(saved) + "-"
                if os.environ.get("HF_TOKEN"):
                    headers["Authorization"] = "Bearer " + os.environ["HF_TOKEN"]
                try:
                    progress("Connecting to Hugging Face · " + name, 5 + 62 * min(1.0, saved / est_total))
                    with requests.get(url, headers=headers, stream=True, timeout=(20, 120)) as r:
                        if r.status_code == 404 and not is_weight and name in ("tokenizer_config.json", "special_tokens_map.json"):
                            break
                        r.raise_for_status()
                        cl = r.headers.get("Content-Length")
                        remote_len = int(cl) if (cl and cl.isdigit()) else None
                        if r.status_code == 206:
                            cr = r.headers.get("Content-Range", "")
                            if not cr.startswith("bytes " + str(saved) + "-"):
                                raise IOError("Unexpected range in Hub response")
                            expected_total = int(cr.split("/")[-1]) if "/" in cr and cr.split("/")[-1].isdigit() else (saved + remote_len if remote_len else strict_size)
                        else:
                            saved = 0
                            expected_total = remote_len or strict_size
                        cap_limit = (strict_size or expected_total or (1500 << 20)) if is_weight else (8 << 20)
                        disp_total = expected_total or est_total
                        count = saved
                        start = time.monotonic()
                        tick = 0
                        with part.open("ab" if saved else "wb") as w:
                            for data in r.iter_content(512 * 1024):
                                count += len(data)
                                if count > cap_limit:
                                    raise IOError("Unexpected file size for " + name)
                                w.write(data)
                                now = time.monotonic()
                                if is_weight and now - tick > .25:
                                    rate = (count - saved) / max(.001, now - start)
                                    progress("Downloading " + name, 5 + 62 * min(1.0, count / max(1, disp_total)),
                                             received=count, total=disp_total, rate=round(rate),
                                             eta=round(max(0, disp_total - count) / max(rate, 1)))
                                    tick = now
                    if expected_total and count != expected_total:
                        raise IOError("Partial download")
                    progress("Verifying SHA-256 · " + name, 68 if is_weight else 5)
                    got_sha = file_sha256(part)
                    if strict_size and count != strict_size:
                        raise IOError("Checkpoint size does not match the manifest")
                    if not digest or got_sha != digest:
                        part.unlink(missing_ok=True)
                        raise IOError("SHA-256 mismatch")
                    part.replace(target)
                    break
                except (requests.RequestException, OSError) as exc:
                    code = getattr(getattr(exc, "response", None), "status_code", None)
                    if code == 416:
                        part.unlink(missing_ok=True)
                    if attempt == 3 or code in (401, 403, 404):
                        reason = ("HTTP " + str(code)) if code else (type(exc).__name__ if isinstance(exc, requests.RequestException) else str(exc))
                        raise RuntimeError(f"Hub download failed ({reason}) for {c['repo']}/{name}. Check network, free disk and access. Retry to resume.") from None
                    progress("Connection interrupted · retrying", 5 + 62 * min(1.0, saved / est_total))
                    time.sleep(2 ** attempt)
    return folder
