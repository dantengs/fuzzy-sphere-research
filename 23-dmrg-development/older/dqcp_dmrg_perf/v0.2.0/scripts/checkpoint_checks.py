"""Measure an immutable prediction in a separate process. No reference reads."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from fsdmrg import checkpoint, verify_reduced


def verify(role, freeze, config):
    src = Path(role)
    raw = (src/"result.json").read_bytes()
    r = json.loads(raw)
    ident = {k: r[k] for k in ("version", "freeze_id", "target", "config", "sector", "seed")}
    cfg = json.loads(Path(config).read_text())
    if (cfg != ident["config"] or freeze != ident["freeze_id"]
            or role.removesuffix("_resume") != ident["target"]
            or role.endswith("_resume") != r["resumed"]):
        raise ValueError("wrong trial or role")
    if cfg["N"] > 8 and (cfg.get("verification") != "sealed_checkpoint"
                         or r.get("verification_pending") is not True):
        raise ValueError("not a deferred checkpoint")
    out = Path("verify_"+role)
    d, kets = checkpoint.final_states(src, ident, r["records"], out/"scratch")
    last = r["records"][-1]
    checks = verify_reduced.verify(d, kets, np.array(last["coeff"]), cfg["N"], cfg["g"],
                                   ident["target"] == "current")
    result = dict(freeze_id=freeze, role=role, method="reduced_qr", checks=checks,
                  prediction_sha256=hashlib.sha256(raw).hexdigest())
    if cfg["N"] <= 8:  # Open differential replay. Never replace inline measurements.
        rows = last["checks"]
        if len(checks) != len(rows) or any(a.keys() != b.keys() for a,b in zip(checks,rows)):
            raise ValueError("incomplete verification")
        errors = [abs(a[k]-b[k]) for a,b in zip(checks, rows) for k in a]
        if not all(x <= 1e-10 for x in errors):
            raise ValueError("open replay disagrees with Fock check")
        result["max_abs_change"] = max(errors)
    with (out/"result.json").open("x") as f:
        json.dump(result, f, allow_nan=False)


if __name__ == "__main__":
    verify(*sys.argv[1:])
