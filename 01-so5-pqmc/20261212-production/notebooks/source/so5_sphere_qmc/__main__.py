"""Run one ED/AFQMC comparison or a reproducible small-size benchmark group."""

import argparse
import json
import os
import platform
import sys
from pathlib import Path

import numpy as np
import scipy

from .afqmc import run
from .correlators import build_time_pairs
from .critical_analysis import _line_through_pair, _weighted_line_fit
from .ed import exact
from .parallel import run_parallel


def _build_comparison(reference, sample, angular=False):
    differences = {}
    for observable in (("energy", "m2", "s1", "correlation_ratio") if angular else ("energy", "m2")):
        ref_v = reference.get(observable)
        samp_v = sample.get(observable)
        if ref_v is None or samp_v is None:
            differences[observable] = None
            continue
        delta = samp_v - ref_v
        se = sample.get(observable + "_se")
        differences[observable] = {"qmc_minus_ed": delta, "delta_over_se": delta / se if se else None}
    return differences


def compare(
    n, g, theta, slices, warmup, sweeps, chains, seed, step, method, backend,
    angular=False, bridge_weight=0.0,
):
    reference = exact(n, g, theta, angular=angular)
    sample = run(
        n, g, theta, slices, warmup, sweeps, chains, seed, step, method, backend,
        angular=angular, bridge_weight=bridge_weight,
    )
    return {"ed": reference, "qmc": sample, "comparison": _build_comparison(reference, sample, angular=angular)}


def linear_limit(rows, observable):
    """Weighted independent-chain fit O(dt) = intercept + slope*dt."""
    ordered = sorted(rows, key=lambda r: float(r["qmc"]["dt"]), reverse=True)
    x = np.array([float(row["qmc"]["dt"]) for row in ordered], dtype=float)
    y = np.array([float(row["qmc"][observable]) for row in ordered], dtype=float)
    se = np.array([float(row["qmc"][observable + "_se"]) for row in ordered], dtype=float)
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y)) and np.all(np.isfinite(se)) and np.all(se > 0.0)):
        raise ValueError(f"linear_limit for {observable} requires finite data and strictly positive SEs")
    if len(np.unique(x)) < 2 or abs(x[-2] - x[-1]) < 1e-15:
        raise ValueError("linear_limit requires distinct dt values")
    design = np.column_stack((np.ones(len(ordered)), x))
    fit = _weighted_line_fit(design, y, se)
    if fit is None:
        raise ValueError("rank-deficient dt design matrix in linear_limit")
    estimate, se_beta, chi2 = fit
    finest_intercept, _ = _line_through_pair(y[-2], x[-2], y[-1], x[-1])
    return {
        "intercept": float(estimate[0]),
        "intercept_se": se_beta[0],
        "slope": float(estimate[1]),
        "chi2": chi2,
        "dof": len(ordered) - 2,
        "ed": ordered[0]["ed"][observable],
        "finest_two_intercept": finest_intercept,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--group",
        choices=["n2", "n3", "n4", "n5", "pcn", "repeat3", "repeat5"],
        help="fixed benchmark preset; compatible only with --backend, --angular, --bridge-weight and --out",
    )
    p.add_argument("--n", type=int, default=None)
    p.add_argument("--g", type=float, default=None)
    p.add_argument("--theta", type=float, default=None)
    p.add_argument("--slices", type=int, default=None)
    p.add_argument("--warmup", type=int, default=None)
    p.add_argument("--sweeps", type=int, default=None)
    p.add_argument("--chains", type=int, default=None)
    p.add_argument("--workers", type=int, default=None)
    p.add_argument("--seed", type=int, default=None)
    p.add_argument("--step", type=float, default=None)
    p.add_argument("--method", choices=["mala", "pcn"], default=None)
    p.add_argument("--backend", choices=["dense", "banded"], default="banded")
    p.add_argument("--auto-tune-step", action="store_true", help="enable per-chain warmup step adaptation")
    p.add_argument("--bridge-weight", type=float, default=0.0, help="optional two-bridge unitary weight (0 disables)")
    p.add_argument("--angular", action="store_true", help="measure S0, S1 and their correlation ratio")
    p.add_argument("--multipoles", action="store_true", help="measure longitudinal/transverse/isotropic L=0,1,2")
    p.add_argument("--correlators", action="store_true", help="measure 9-channel unequal-time correlators")
    p.add_argument("--tau-max", type=float, default=None)
    p.add_argument("--tau-step", type=int, default=None, help="slice step stride for correlator displacements (>= 1)")
    p.add_argument("--measure-every", type=int, default=None)
    p.add_argument("--n-anchors", type=int, default=None)
    p.add_argument("--batch-sweeps", type=int, default=None)
    p.add_argument("--checkpoint-dir", type=Path, default=None)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--qmc-only", action="store_true", help="skip ED for a custom run, including N > 5")
    p.add_argument("--out", type=Path)
    args = p.parse_args()

    if args.group:
        unsupported = []
        for flag, val in (
            ("--n", args.n), ("--g", args.g), ("--theta", args.theta), ("--slices", args.slices),
            ("--warmup", args.warmup), ("--sweeps", args.sweeps), ("--chains", args.chains),
            ("--workers", args.workers), ("--seed", args.seed), ("--step", args.step),
            ("--method", args.method), ("--tau-max", args.tau_max), ("--tau-step", args.tau_step),
            ("--measure-every", args.measure_every), ("--n-anchors", args.n_anchors),
            ("--batch-sweeps", args.batch_sweeps), ("--checkpoint-dir", args.checkpoint_dir),
        ):
            if val is not None:
                unsupported.append(flag)
        for flag, enabled in (
            ("--auto-tune-step", args.auto_tune_step),
            ("--multipoles", args.multipoles),
            ("--correlators", args.correlators),
            ("--resume", args.resume),
            ("--qmc-only", args.qmc_only),
        ):
            if enabled:
                unsupported.append(flag)
        if unsupported:
            p.error(f"--group preset does not accept custom option(s): {', '.join(unsupported)}")
    else:
        args.n = 2 if args.n is None else args.n
        args.g = 1.0 if args.g is None else args.g
        args.theta = 0.5 if args.theta is None else args.theta
        args.slices = 16 if args.slices is None else args.slices
        args.warmup = 100 if args.warmup is None else args.warmup
        args.sweeps = 600 if args.sweeps is None else args.sweeps
        args.chains = 16 if args.chains is None else args.chains
        args.workers = 1 if args.workers is None else args.workers
        args.seed = 37075 if args.seed is None else args.seed
        args.step = 0.8 if args.step is None else args.step
        args.method = "mala" if args.method is None else args.method
        args.tau_max = 0.6 if args.tau_max is None else args.tau_max
        args.tau_step = 2 if args.tau_step is None else args.tau_step
        args.measure_every = 1 if args.measure_every is None else args.measure_every
        args.n_anchors = 1 if args.n_anchors is None else args.n_anchors

        if args.resume and args.checkpoint_dir is None:
            p.error("--resume requires --checkpoint-dir")
        if args.workers < 1:
            p.error("--workers must be >= 1")
        if args.slices < 2 or args.slices % 2 != 0:
            p.error("--slices must be an even integer >= 2")
        if args.tau_step < 1:
            p.error("--tau-step must be >= 1")
        if args.n_anchors < 1:
            p.error("--n-anchors must be >= 1")
        if args.measure_every < 1:
            p.error("--measure-every must be >= 1")
        if not np.isfinite(args.tau_max) or args.tau_max < 0.0:
            p.error("--tau-max must be finite and >= 0")

    tau_steps = None
    if args.correlators and not args.group:
        dt = args.theta / args.slices
        max_steps = min(args.slices // 2, int(np.floor(args.tau_max / dt + 1e-12)))
        tau_steps = list(range(0, max_steps + 1, args.tau_step))
        if not tau_steps:
            p.error("--correlators yielded an empty lag grid")

    if args.group:
        sizes = {"n2": 2, "n3": 3, "n4": 4, "n5": 5, "pcn": 3, "repeat3": 3, "repeat5": 5}
        n = sizes[args.group]
        g = 0.8642902899515241 if n == 5 else 1.0
        method = "pcn" if args.group == "pcn" else "mala"
        steps = {2: 0.95, 3: 0.82, 4: 0.74, 5: 0.67}
        step = 0.95 if method == "pcn" else steps[n]
        grid = [16] if method == "pcn" else [8, 16, 32]
        repeat = args.group.startswith("repeat")
        rows = []
        for l in grid:
            seed = 370750 + 1000 * n + l + (10000 if method == "pcn" else 0)
            rows.append(
                compare(
                    n, g, 0.5, l, 200 if repeat else 150, 3000 if repeat else 1200,
                    16, seed + (100000 if repeat else 0), step, method, args.backend,
                    args.angular, bridge_weight=args.bridge_weight,
                )
            )
            print(f"completed N={n}, slices={l}, {method}", file=sys.stderr, flush=True)
    else:
        # --qmc-only strictly controls whether ED is computed and NEVER changes QMC routing or RNG.
        use_parallel = bool(
            args.workers > 1 or args.batch_sweeps is not None or args.checkpoint_dir is not None
        )
        do_mp = bool(args.multipoles or args.correlators)
        if use_parallel:
            qmc_res = run_parallel(
                args.n, args.g, args.theta, args.slices, args.warmup, args.sweeps,
                args.chains, args.seed, args.step, method=args.method, backend=args.backend,
                workers=args.workers, batch_sweeps=args.batch_sweeps,
                checkpoint_dir=args.checkpoint_dir, resume=args.resume,
                angular=args.angular, multipoles=do_mp,
                correlator_tau_steps=tau_steps, measure_every=args.measure_every,
                n_anchors=args.n_anchors, auto_tune_step=args.auto_tune_step,
                bridge_weight=args.bridge_weight,
            )
        else:
            qmc_res = run(
                args.n, args.g, args.theta, args.slices, args.warmup, args.sweeps,
                args.chains, args.seed, args.step, method=args.method, backend=args.backend,
                angular=args.angular, multipoles=do_mp,
                correlator_tau_steps=tau_steps, measure_every=args.measure_every,
                n_anchors=args.n_anchors, auto_tune_step=args.auto_tune_step,
                bridge_weight=args.bridge_weight,
            )
        row = {"qmc": qmc_res}
        if not args.qmc_only and args.n <= 5:
            if args.correlators:
                from .ed_correlators import exact_correlators
                dt = args.theta / args.slices
                _, step_map = build_time_pairs(args.slices, tau_steps, n_anchors=args.n_anchors)
                time_pairs_by_tau = [
                    [(t1 * dt, t2 * dt) for t1, t2 in step_map[d]] for d in tau_steps
                ]
                ed_ref = exact_correlators(
                    args.n, args.g, args.theta, [d * dt for d in tau_steps],
                    time_pairs_by_tau=time_pairs_by_tau,
                )
                row["ed"] = ed_ref
                row["comparison"] = _build_comparison(
                    {"energy": ed_ref["energy"], "m2": ed_ref["multipoles"]["s0_para"]},
                    qmc_res,
                    angular=False,
                )
            else:
                ed_ref = exact(args.n, args.g, args.theta, angular=args.angular)
                row["ed"] = ed_ref
                row["comparison"] = _build_comparison(ed_ref, qmc_res, angular=args.angular)
        rows = [row]

    output = {
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
        },
        "rows": rows,
    }
    if len(rows) >= 3 and all("ed" in r for r in rows):
        output["linear_dt_limit"] = {obs: linear_limit(rows, obs) for obs in ("energy", "m2")}
    document = json.dumps(output, ensure_ascii=False, indent=2, allow_nan=False)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(document + "\n", encoding="utf-8")
    else:
        print(document)


if __name__ == "__main__":
    main()
