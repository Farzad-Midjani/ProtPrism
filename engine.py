"""Line-oriented inference-process entry point."""
import gc
import json
import sys
import traceback
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import models
from operations import (run, prediction_trace, compare_residue, edge_test, query_model,
                        head_sweep, scan_sequence, generate_sequence)
from utils import emit

for raw in sys.stdin:
    try:
        job = json.loads(raw)
        if job.get("matched"):
            emit(done=True, result=prediction_trace(job))
        elif job.get("compare"):
            emit(done=True, result=compare_residue(job))
        elif job.get("edge"):
            emit(done=True, result=edge_test(job))
        elif job.get("probe"):
            emit(done=True, result=query_model(job))
        elif job.get("sweep"):
            emit(done=True, result=head_sweep(job))
        elif job.get("scan"):
            emit(done=True, result=scan_sequence(job))
        elif job.get("generate"):
            emit(done=True, result=generate_sequence(job))
        else:
            emit(done=True, steps=run(job))
    except Exception as exc:
        traceback.print_exc(file=sys.stderr)
        emit(error=type(exc).__name__ + ": " + str(exc)[:650])
        if isinstance(exc, MemoryError) or (isinstance(exc, RuntimeError) and "out of memory" in str(exc).lower()):
            models._active = None
            gc.collect()
