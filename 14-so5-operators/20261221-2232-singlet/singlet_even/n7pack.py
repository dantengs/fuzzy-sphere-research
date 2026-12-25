"""N=7 immutable handoff. The two main curves are bound to the producer's seal."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


def get(archive, field, shape):
    x = archive[field]
    if x.shape != shape or x.dtype.kind not in "fc" or not np.isfinite(x.real).all():
        raise ValueError("incompatible handoff")
    return np.ascontiguousarray(x.real,dtype=np.float64)


if __name__=="__main__":
    root = Path(sys.argv[1])
    seal = json.loads((root/"sealed.json").read_text())
    for tag, length in (("a",200),("b",300)):
        name = f"main/curve{length}.npz"
        if sha256((root/name).read_bytes()).hexdigest() != seal[name]:
            raise ValueError("source changed")
        with np.load(root/name, allow_pickle=False) as archive:
            c = get(archive, "conn", (12,4,4))
            j = get(archive, "j", (12,))
        with (Path(sys.argv[2])/(tag+".npz")).open("xb") as f:
            np.savez(f,conn=c,j=j)
