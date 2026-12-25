"""Whitelist-only handoff. Do not import fitting, simulation or ED code here."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np


SOURCES = {
    "exact": {"a": "../ed01/continuum/curve200.npz",
              "b": "../ed01/continuum/curve300.npz",
              "c": "../ed01/step/curve200.npz"},
    "mc": {"mc": "../mc01/combined.npz"},
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def isolate(stage, task):
    if stage == "mc":
        # This release is supplied separately following independent review.
        release = json.loads(Path("release.json").read_text())
        gate = Path(release["gate"])
        if digest(gate) != release["sha256"] or json.loads(gate.read_text())["passed"] is not True:
            raise RuntimeError("independent positive exact gate required")
    root = task / "inputs"
    root.mkdir()
    receipt = {}
    for key, source in SOURCES[stage].items():
        leading = (65,) if stage == "mc" else ()
        shapes = {"two": leading+(12, 3, 3), "j": leading+(12,)}
        data = {}
        with np.load(source, allow_pickle=False) as archive:
            for name, shape in shapes.items():
                z = archive[name]
                if z.shape != shape or z.dtype.kind not in "fc":
                    raise ValueError(f"invalid source layout {key}/{name} {z.shape} {z.dtype}")
                data[name] = np.ascontiguousarray(z.real, dtype=np.float64)
                if not np.isfinite(data[name]).all():
                    raise ValueError(f"nonfinite source {key}/{name}")
        target = root / (key + ".npz")
        with target.open("xb") as f:
            np.savez(f, **data)
        target.chmod(0o400)
        receipt[key] = dict(source=source, fields=["two.real", "j.real"],
                            shape=shapes, sha256=digest(target))
    manifest = root / "receipt.json"
    with manifest.open("x") as f:
        json.dump(receipt, f, sort_keys=True, indent=2, allow_nan=False)
    manifest.chmod(0o400)


if __name__ == "__main__":
    isolate(sys.argv[1], Path(sys.argv[2]))
