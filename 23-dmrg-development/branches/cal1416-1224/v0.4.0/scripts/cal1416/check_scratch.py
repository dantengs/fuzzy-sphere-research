"""Check the solver's actual TemporaryDirectory root on a compute node before a large AB run.

Run with TMPDIR set to the SLURM_TMPDIR that will be used by pinned.sbatch.
This cannot guarantee space will remain available during a job.
"""
import argparse
import json
import math
import os
from pathlib import Path
import shutil
import socket
import tempfile


def check(root, min_free_gib):
    root = Path(root).resolve(strict=True)
    if not root.is_dir() or not math.isfinite(min_free_gib) or min_free_gib < 0:
        raise ValueError("invalid scratch directory or space estimate")
    if Path(tempfile.gettempdir()).resolve() != root:
        raise ValueError("TemporaryDirectory would use another path")
    free = shutil.disk_usage(root).free / 2**30
    if free < min_free_gib:
        raise ValueError(f"only {free:.1f} GiB available on {root}")
    block = os.urandom(1024**2)
    with tempfile.TemporaryDirectory(prefix="dqcp14-") as work:
        scratch = Path(work).resolve()
        if scratch.parent != root:
            raise ValueError("incorrect scratch root")
        test = scratch/"readback"
        with test.open("xb") as stream:
            for _ in range(32):
                stream.write(block)
            stream.flush()
            os.fsync(stream.fileno())
        with test.open("rb") as stream:
            if any(stream.read(len(block)) != block for _ in range(32)) or stream.read(1):
                raise OSError("scratch readback failed")
    if scratch.exists():
        raise OSError("test file cleanup failed")
    return dict(host=socket.gethostname(), path=str(root), verified_mib=32, free_gib=free,
                required_gib=min_free_gib, job=os.environ.get("SLURM_JOB_ID"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--min-free-gib", type=float, required=True)
    args = parser.parse_args()
    print(json.dumps(check(args.scratch, args.min_free_gib), ensure_ascii=False))
