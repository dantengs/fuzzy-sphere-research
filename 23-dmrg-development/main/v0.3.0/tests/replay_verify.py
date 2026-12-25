"""Open checkpoint diagnostic only. Run each backend in a fresh Slurm process.

PYTHONPATH=. python tests/replay_verify.py RELEASED_TRIAL pair|current SCRATCH [--csr]
PYTHONPATH=. python tests/replay_verify.py OPEN_DIAGNOSTICS current SCRATCH --reduced --diagnostic keep2
PYTHONPATH=. python tests/replay_verify.py open-JOB-core32 pair SCRATCH --reduced --open-pair --skip-wide
"""
import argparse
import hashlib
import json
import re
import resource
import time
from pathlib import Path

import numpy as np

from fsdmrg import checkpoint, ed


def main():
    p = argparse.ArgumentParser()
    p.add_argument("trial", type=Path)
    p.add_argument("role", choices=["pair", "current"])
    p.add_argument("scratch", type=Path)
    backend = p.add_mutually_exclusive_group()
    backend.add_argument("--csr", action="store_true")
    backend.add_argument("--reduced", action="store_true")
    p.add_argument("--skip-wide", action="store_true", help="omit QR when no rows would be removed")
    p.add_argument("--open-pair", action="store_true", help="use an open performance directory directly")
    p.add_argument("--diagnostic", choices=["control", "keep2", "svd"])
    args = p.parse_args()
    root = args.trial / (args.diagnostic or args.role)
    if args.skip_wide and not args.reduced:
        raise ValueError("skip-wide is specific to the reduced backend")
    if args.open_pair:
        root = args.trial.resolve()
        if (args.diagnostic or args.role != "pair" or not args.reduced
                or (root/"result.json").is_symlink() or (root/"checkpoints").is_symlink()
                or args.scratch.resolve().is_relative_to(root)
                or not re.fullmatch(r"open-[0-9]+-(core32|dav24|dav48)", root.name)):
            raise ValueError("expected a released pair performance run")
    elif args.diagnostic:
        if not args.reduced or args.role != "current":
            raise ValueError("expected a reduced recheck of an open J diagnostic")
    else:
        release = json.loads((args.trial / "reveal/comparison.json").read_text())
        if not release["passed"]:
            raise ValueError("use a released passing trial")
    raw = (root / "result.json").read_bytes()
    src = json.loads(raw)
    identity = {k: src[k] for k in ("version", "freeze_id", "target", "config", "sector", "seed")}
    if args.open_pair:
        if (identity["freeze_id"] != "open-performance" or identity["target"] != "pair"
                or identity["config"]["N"] not in (7, 8) or src["resumed"]):
            raise ValueError("expected open N=7 or 8 pair")
    elif args.diagnostic:
        identity.update({k:src[k] for k in ("open_diagnostic", "parent_freeze_id")})
        if (identity["open_diagnostic"] != args.diagnostic or identity["target"] != "current"
                or identity["config"]["N"] != 8 or identity["freeze_id"] is not None
                or identity["parent_freeze_id"] !=
                "e9b81350c902d215611a1c207ce8d1b6eda885025af4869e94f08380a9cf9774"):
            raise ValueError("wrong diagnostic source")
    elif identity["freeze_id"] != release["freeze_id"] or identity["target"] != args.role:
        raise ValueError("wrong source")
    cfg = identity["config"]
    current = args.role == "current"
    d, states = checkpoint.final_states(root, identity, src["records"], args.scratch)
    if args.reduced:
        from fsdmrg.verify_reduced import verify
    else:
        from fsdmrg.verify_state import verify
    if args.csr:
        ed.apply_columns = lambda op, st, x: ed.matrix(op, st) @ x
    coeff = np.asarray(src["records"][-1]["coeff"])
    start = time.monotonic()
    opts = {"skip_wide": True} if args.skip_wide else {}
    checks = verify(d, states, coeff, cfg["N"], cfg["g"], current, **opts)
    elapsed = time.monotonic() - start
    original = (src["records"][-1]["checks"] if args.diagnostic or args.open_pair
                else release["runs"][args.role]["final"])
    if len(checks) != len(original):
        raise ValueError("root count mismatch")
    error = 0.
    failed_residuals = []
    for i, (row, ref) in enumerate(zip(checks, original)):
        if row.keys() != ref.keys():
            raise ValueError("incomplete measurements")
        for k in row:
            if not (np.isfinite(row[k]) and np.isfinite(ref[k])) or abs(row[k]-ref[k]) > 1e-10:
                raise ValueError(f"failed to reproduce {k}")
            if k.endswith("_residual"):
                if (abs(row[k]) > 1e-6) != (abs(ref[k]) > 1e-6):
                    raise ValueError(f"root {i}: {k} crossed the residual threshold")
                if abs(row[k]) > 1e-6:
                    failed_residuals.append([i, k])
            error = max(error, abs(row[k]-ref[k]))
    print(json.dumps(dict(N=cfg["N"], role=args.role, csr=args.csr, reduced=args.reduced, diagnostic=args.diagnostic,
                          skip_wide=args.skip_wide, result_sha256=hashlib.sha256(raw).hexdigest(),
                          failed_residuals=failed_residuals,
                          peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          verify_s=elapsed, max_change=error, checks=checks), allow_nan=False))


if __name__ == "__main__":
    main()
