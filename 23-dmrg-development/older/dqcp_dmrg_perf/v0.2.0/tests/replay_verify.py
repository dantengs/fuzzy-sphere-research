"""Open checkpoint diagnostic only. Run each backend in a fresh Slurm process.

PYTHONPATH=. python tests/replay_verify.py RELEASED_TRIAL pair|current SCRATCH [--csr]
PYTHONPATH=. python tests/replay_verify.py OPEN_DIAGNOSTICS current SCRATCH --reduced --diagnostic keep2
"""
import argparse
import json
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
    p.add_argument("--diagnostic", choices=["control", "keep2", "svd"])
    args = p.parse_args()
    root = args.trial / (args.diagnostic or args.role)
    if args.diagnostic:
        if not args.reduced or args.role != "current":
            raise ValueError("expected a reduced recheck of an open J diagnostic")
    else:
        release = json.loads((args.trial / "reveal/comparison.json").read_text())
        if not release["passed"]:
            raise ValueError("use a released passing trial")
    src = json.loads((root / "result.json").read_text())
    identity = {k: src[k] for k in ("version", "freeze_id", "target", "config", "sector", "seed")}
    if args.diagnostic:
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
    checks = verify(d, states, coeff, cfg["N"], cfg["g"], current)
    elapsed = time.monotonic() - start
    original = (src["records"][-1]["checks"] if args.diagnostic else release["runs"][args.role]["final"])
    if len(checks) != len(original):
        raise ValueError("root count mismatch")
    error = 0.
    for row, ref in zip(checks, original):
        if row.keys() != ref.keys():
            raise ValueError("incomplete measurements")
        for k in row:
            if not np.isfinite(row[k]) or abs(row[k]-ref[k]) > 1e-10:
                raise ValueError(f"failed to reproduce {k}")
            error = max(error, abs(row[k]-ref[k]))
    print(json.dumps(dict(N=cfg["N"], role=args.role, csr=args.csr, reduced=args.reduced, diagnostic=args.diagnostic,
                          peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          verify_s=elapsed, max_change=error, checks=checks), allow_nan=False))


if __name__ == "__main__":
    main()
