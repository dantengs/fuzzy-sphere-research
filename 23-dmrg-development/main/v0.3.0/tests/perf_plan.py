"""Open performance diagnostics only. No predictions, reference data or job submission.

    python tests/perf_plan.py 4 --list
    python tests/perf_plan.py 4 core16-mkl2

core32 is shared by all comparisons, including the full bond-dimension ladder.
Each m<M> uses a fresh prefix. paired.solve adds its two zero-noise sweeps.
These cases cannot certify a blind trial or establish the minimum M off-grid.
"""
import argparse
import json
import os
from copy import deepcopy
from pathlib import Path


def cases(dims=()):
    """Return overrides from core32. Supply the input ladder to list shorter runs."""
    plan = {f"core{t}": {"threads": t} for t in (4, 16, 32, 48, 64, 96)}
    for t in (4, 16, 32):
        for mkl in (2, 4):
            plan[f"core{t}-mkl{mkl}"] = dict(threads=t, n_mkl_threads=mkl)
    for size in (24, 32, 48):
        plan[f"dav{size}"] = dict(subspace=size)
    for storage in ("local", "tmpfs"):
        plan[storage] = dict(scratch=storage)
    plan["noise-mid"] = dict(lowmem_noise=False, midmem_noise=True)
    plan["noise-normal"] = dict(lowmem_noise=False)
    for i, m in enumerate(dims[:-1]):
        plan[f"m{m}"] = dict(dims=list(dims[:i+1]))
    return plan


def restart_choices(subspace):
    return {16: (2, 4, 6, 8), 24: (2, 4)}.get(subspace, ())


def case_config(base_cfg, case_name):
    """Resolve one open case without changing the input, seeds or tolerances."""
    if base_cfg["N"] not in (4, 5, 6, 7, 8):
        raise ValueError("only released controls")
    if base_cfg["N"] == 8 and case_name not in ("core32", "dav24", "dav32", "dav48"):
        raise ValueError("N=8 is open only for the pair subspace comparison")
    cfg = deepcopy(base_cfg)
    cfg.update(threads=32, n_mkl_threads=1, subspace=16,
               lowmem_noise=True, midmem_noise=False, scratch="shared")
    cfg.update(cases(base_cfg["dims"])[case_name])
    if os.getenv("PERF_CENTRAL"):
        cfg["scratch"] = "local"
    if os.getenv("PERF_RETAIN"):
        if (os.getenv("PERF_CENTRAL") != "native" or cfg["N"] not in (7, 8)
                or case_name not in ("core32", "dav24")
                or os.environ["PERF_RETAIN"] not in map(str, restart_choices(cfg["subspace"]))):
            raise ValueError("restart test requires an open pair control")
        cfg["restart_keep"] = int(os.environ["PERF_RETAIN"])
    scratch = cfg.pop("scratch")
    return cfg, scratch


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int, choices=(4, 5, 6, 7, 8, 10, 12))
    parser.add_argument("case", nargs="?")
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    if args.list == bool(args.case):
        parser.error("specify exactly one case or --list")
    if args.N > 8 and not args.list:
        parser.error("N > 8 is plan-only")
    base = Path(__file__).resolve().parents[1] / "configs" / f"blind_N{args.N}.json"
    cfg = json.loads(base.read_text())
    if cfg["N"] != args.N:
        parser.error("size mismatch")
    if args.list:
        print(*cases(cfg["dims"]), sep="\n")
    elif args.case not in cases(cfg["dims"]):
        parser.error("unknown case for this N, see --list")
    else:
        config, scratch = case_config(cfg, args.case)
        print(json.dumps(dict(case=args.case, config=config, scratch=scratch)))
