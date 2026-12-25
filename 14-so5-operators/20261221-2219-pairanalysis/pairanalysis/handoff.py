"""Prepare the two exact-depth handoffs. Only read connected matrices and the original current."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np


def curve(path, key, shape):
    with np.load(path, allow_pickle=False) as z:
        x = z[key]
        if x.shape != shape or x.dtype.kind not in "fc" or not np.isfinite(x.real).all():
            raise ValueError("invalid handoff array")
        return np.ascontiguousarray(x.real, dtype=np.float64)


def isolate(n, source, old, out):
    m = len(range(0, n, 2))
    sealed = json.loads((source/"sealed.json").read_text())
    for name, length in (("a", 200), ("b", 300)):
        fields = {}
        for mode, file in (("mirror", f"curve{length}.npz"), ("fixed", f"P{length//50}.npz")):
            key = f"main/{mode}/{file}"
            path = source/key
            if hashlib.sha256(path.read_bytes()).hexdigest() != sealed[key]:
                raise ValueError("unverified pair curve")
            fields[mode] = curve(path, "conn", (12, m, m))
        fields["j"] = curve(old/f"curve{length}.npz", "j", (12,))
        with (out/(name+".npz")).open("xb") as f:
            np.savez(f, **fields)


if __name__ == "__main__":
    isolate(int(sys.argv[1]), *map(Path, sys.argv[2:]))
