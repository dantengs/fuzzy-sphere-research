"""Copy only the real connected singlet and current from authenticated curves."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

MAIN = Path("cont_general/r1/attempt-43228/N8")


def emit(path, digest, dest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError("curve hash mismatch")
    arrays = {}
    with np.load(path, allow_pickle=False) as source:
        for key, dims in (("conn", (12, 3, 3)), ("j", (12,))):
            a = source[key]
            if a.shape != dims or a.dtype.kind not in "fc" or not np.isfinite(a.real).all():
                raise ValueError("invalid source " + key)
            arrays[key] = np.ascontiguousarray(a.real, dtype=np.float64)
    with dest.open("xb") as f:
        np.savez(f, **arrays)


if __name__ == "__main__":
    stage = sys.argv[1]
    target = Path("rank8")/stage/"inputs"
    if stage == "ab":
        seal = json.loads((MAIN/"sealed.json").read_text())
        for name, n in (("a", 200), ("b", 300)):
            key = f"main/curve{n}.npz"
            emit(MAIN/key, seal[key], target/(name+".npz"))
    elif stage == "c":
        emit(Path(sys.argv[2]), sys.argv[3], target/"c.npz")
    else:
        raise ValueError("unexpected handoff")
