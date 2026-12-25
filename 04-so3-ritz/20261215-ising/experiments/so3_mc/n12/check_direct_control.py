"""Replay small-system controls, validate every archived pair and rerun the evidence checks."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import direct_control as dc


def run(label, source, out):
    assert {p.name for p in source.iterdir()} == {"raw.npz", "audit.json"}
    verdict = dc.recheck(label, source)
    assert verdict["evidence_verified"] and verdict["controls_passed"]
    audit = json.loads((source/"audit.json").read_bytes())
    assert audit["status"] == "COMPLETE" and audit["moment_accepts_short_strata"] is False
    with TemporaryDirectory(dir=out) as tmp:
        replay = Path(tmp)
        dc.run(label, replay)
        assert dc.recheck(label, replay)["controls_passed"]
        with np.load(source/"raw.npz", allow_pickle=False) as a, np.load(
                replay/"raw.npz", allow_pickle=False) as b:
            assert sorted(a.files) == sorted(b.files)
            assert len(set(a.files)) == len(a.files)
            for name in a.files:
                first, second = a[name], b[name]
                assert first.dtype == second.dtype and first.shape == second.shape
                assert first.tobytes() == second.tobytes()
            for key, row in audit["checks"].items():
                x, y = a[key+"_got"], a[key+"_ref"]
                assert x.shape == y.shape
                if row["mode"] == "exact":
                    np.testing.assert_array_equal(x, y)
                else:
                    if row["mode"] == "complex":
                        x, y = x[..., 0]+1j*x[..., 1], y[..., 0]+1j*y[..., 1]
                    np.testing.assert_allclose(x, y, rtol=dc.TOL, atol=dc.TOL, equal_nan=False)
    with (out/"audit.json").open("x") as f:
        json.dump(dict(label=label, status="VERIFIED", checks=sorted(audit["checks"]),
                       report_sha256=sha256((source/"audit.json").read_bytes()).hexdigest(),
                       raw_sha256=audit["raw"]["sha256"]), f)
