"""Run one ED/AFQMC comparison or a reproducible small-size benchmark group."""

import argparse
import json
import os
import platform
from pathlib import Path

import numpy as np
import scipy

from .afqmc import run
from .ed import exact
from .parallel import run_parallel


def compare(n, g, theta, slices, warmup, sweeps, chains, seed, step, method, backend, angular=False):
    reference = exact(n, g, theta, angular=angular)
    sample = run(n, g, theta, slices, warmup, sweeps, chains, seed, step, method, backend, angular=angular)
    differences = {}
    for observable in (("energy", "m2", "s1", "correlation_ratio") if angular else ("energy", "m2")):
        if reference[observable] is None or sample[observable] is None:
            differences[observable] = None
            continue
        delta = sample[observable] - reference[observable]
        se = sample[observable + "_se"]
        differences[observable] = {"qmc_minus_ed": delta, "delta_over_se": delta / se if se else None}
    return {"ed": reference, "qmc": sample, "comparison": differences}


def linear_limit(rows, observable):
    """Weighted independent-chain fit O(dt) = intercept + slope*dt."""
    x = np.array([row["qmc"]["dt"] for row in rows])
    y = np.array([row["qmc"][observable] for row in rows])
    se = np.array([row["qmc"][observable + "_se"] for row in rows])
    design = np.column_stack((np.ones(len(rows)), x))
    weighted = design / se[:, None]
    cov = np.linalg.inv(weighted.T @ weighted)
    estimate = cov @ (weighted.T @ (y / se))
    residual = (y - design @ estimate) / se
    return {
        "intercept": float(estimate[0]),
        "intercept_se": float(np.sqrt(cov[0, 0])),
        "slope": float(estimate[1]),
        "chi2": float(residual @ residual),
        "dof": len(rows) - 2,
        "ed": rows[0]["ed"][observable],
        "finest_two_intercept": float((x[-2] * y[-1] - x[-1] * y[-2]) / (x[-2] - x[-1])),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--group",
        choices=["n2", "n3", "n4", "n5", "pcn", "repeat3", "repeat5"],
        help="fixed benchmark preset; can be used with --backend, --angular and --out",
    )
    p.add_argument("--n", type=int, default=2)
    p.add_argument("--g", type=float, default=1.0)
    p.add_argument("--theta", type=float, default=0.5)
    p.add_argument("--slices", type=int, default=16)
    p.add_argument("--warmup", type=int, default=100)
    p.add_argument("--sweeps", type=int, default=600)
    p.add_argument("--chains", type=int, default=16)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--seed", type=int, default=37075)
    p.add_argument("--step", type=float, default=0.8)
    p.add_argument("--method", choices=["mala", "pcn"], default="mala")
    p.add_argument("--backend", choices=["dense", "banded"], default="banded")
    p.add_argument("--angular", action="store_true", help="measure S0, S1 and their correlation ratio")
    p.add_argument("--multipoles", action="store_true", help="measure longitudinal/transverse/isotropic L=0,1,2")
    p.add_argument("--correlators", action="store_true", help="measure 9-channel unequal-time correlators")
    p.add_argument("--tau-max", type=float, default=0.6)
    p.add_argument("--tau-step", type=int, default=2, help="slice step stride for correlator displacements")
    p.add_argument("--measure-every", type=int, default=1)
    p.add_argument("--n-anchors", type=int, default=1)
    p.add_argument("--batch-sweeps", type=int, default=None)
    p.add_argument("--checkpoint-dir", type=Path, default=None)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--qmc-only", action="store_true", help="skip ED for a custom run, including N > 5")
    p.add_argument("--out", type=Path)
    args = p.parse_args()

    if args.group and args.qmc_only:
        p.error("--qmc-only is for custom runs")

    tau_steps = None
    if args.correlators:
        dt = args.theta / args.slices
        max_steps = min(args.slices // 2, int(round(args.tau_max / dt)))
        tau_steps = list(range(0, max_steps + 1, max(1, args.tau_step)))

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
                    16, seed + (100000 if repeat else 0), step, method, args.backend, args.angular,
                )
            )
            print(f"completed N={n}, slices={l}, {method}", flush=True)
    elif args.qmc_only or args.workers > 1 or args.correlators or args.multipoles or args.checkpoint_dir:
        qmc_res = run_parallel(
            args.n, args.g, args.theta, args.slices, args.warmup, args.sweeps,
            args.chains, args.seed, args.step, method=args.method, backend=args.backend,
            workers=args.workers, batch_sweeps=args.batch_sweeps,
            checkpoint_dir=args.checkpoint_dir, resume=args.resume,
            angular=args.angular, multipoles=args.multipoles or args.correlators,
            correlator_tau_steps=tau_steps, measure_every=args.measure_every,
            n_anchors=args.n_anchors,
        )
        row = {"qmc": qmc_res}
        if not args.qmc_only and args.n <= 5:
            if args.correlators:
                from .ed_correlators import exact_correlators
                row["ed"] = exact_correlators(
                    args.n, args.g, args.theta, [d * (args.theta / args.slices) for d in tau_steps]
                )
            else:
                row["ed"] = exact(args.n, args.g, args.theta, angular=args.angular)
        rows = [row]
    else:
        rows = [
            compare(
                args.n, args.g, args.theta, args.slices, args.warmup, args.sweeps,
                args.chains, args.seed, args.step, args.method, args.backend, args.angular,
            )
        ]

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
