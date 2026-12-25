"""Re-run and validate the authenticated raw operand archive for one control."""
from hashlib import sha256
import json
import numpy as np
import control


def run(label, source, out):
    assert {p.name for p in source.iterdir()} == {"audit.json", "raw.npz"}
    report = json.loads((source/"audit.json").read_bytes())
    assert report["job"] == label and report["passed"] is True and report["complete"] is True
    assert control.replay(label, source) is True
    with np.load(source/"raw.npz", allow_pickle=False) as evidence:
        assert len(evidence.files) == len(set(evidence.files))
        keys = set(report["checks"])
        assert keys
        for suffix in ("_lhs", "_rhs"):
            assert keys == {k[:-4] for k in evidence.files if k.endswith(suffix)}
        for k in keys:
            check = report["checks"][k]
            assert check["passed"] is True
            x, y = evidence[k+"_lhs"], evidence[k+"_rhs"]
            assert x.shape == y.shape and 0 <= check["tol"] <= 1e-10
            np.testing.assert_allclose(x, y, rtol=check["tol"], atol=check["tol"], equal_nan=False)
    with (out/"audit.json").open("x") as f:
        json.dump({"job": label, "status": "verified", "checks": sorted(keys),
                   "raw_sha256": sha256((source/"raw.npz").read_bytes()).hexdigest(),
                   "report_sha256": sha256((source/"audit.json").read_bytes()).hexdigest()}, f)
