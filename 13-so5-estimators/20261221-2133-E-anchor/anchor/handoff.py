"""Whitelist raw fields, isolate ED and previously used MC, never import estimators."""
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
        release = json.loads(Path("release.json").read_text())
        gate = Path(release["gate"])
        if digest(gate) != release["sha256"] or json.loads(gate.read_text())["passed"] is not True:
            raise RuntimeError("manual release and positive independent exact gate required")
    target = task / "inputs"
    target.mkdir()
    receipt = {}
    for label, location in SOURCES[stage].items():
        leading = (65,) if stage == "mc" else ()
        shapes = {"conn": leading+(12, 3, 3), "j": leading+(12,)}
        data = {}
        source = Path(location)
        before = source.stat()
        with np.load(source, allow_pickle=False) as archive:
            for key, shape in shapes.items():
                value = archive[key]
                if value.shape != shape or value.dtype.kind not in "fc":
                    raise ValueError("unexpected source layout: " + label + "/" + key)
                data[key] = np.ascontiguousarray(value.real, dtype=np.float64)
                if not np.isfinite(data[key]).all():
                    raise ValueError("nonfinite source: " + label + "/" + key)
        after = source.stat()
        if (before.st_ino, before.st_mtime_ns, before.st_size) != (
                after.st_ino, after.st_mtime_ns, after.st_size):
            raise RuntimeError("source changed during handoff")
        output = target / (label + ".npz")
        with output.open("xb") as f:
            np.savez(f, **data)
        output.chmod(0o400)
        receipt[label] = dict(source=location, fields=["conn.real", "j.real"], shapes=shapes,
                              source_mtime_ns=before.st_mtime_ns, sha256=digest(output))
    manifest = target / "receipt.json"
    with manifest.open("x") as f:
        json.dump(receipt, f, indent=2, allow_nan=False, sort_keys=True)
    manifest.chmod(0o400)


if __name__ == "__main__":
    isolate(sys.argv[1], Path(sys.argv[2]))
