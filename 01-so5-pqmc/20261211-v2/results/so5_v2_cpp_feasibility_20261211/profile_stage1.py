"""Time the Stage 1 g=1 main-arm worker on one shortened chain.

Run from any directory with the project's Python dependencies installed:
    python -B profile_stage1.py --output new_profile.json

The default sizes are 8 and 12. Each chain gets one warmup sweep, six more
sweeps and three all-channel measurements; the physical plans come directly
from the production campaign. Times exclude Numba warmup and plan generation.
"""

import argparse
from collections import defaultdict
from contextlib import contextmanager, redirect_stdout
from functools import wraps
import json
import os
from pathlib import Path
import platform
import sys
import tempfile
from time import perf_counter


def cpu_name():
    if os.name == "nt":
        import winreg

        with winreg.OpenKey(
            winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0"
        ) as key:
            return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    return platform.processor() or platform.machine()


@contextmanager
def collect_timings(targets):
    samples = defaultdict(list)
    stack = []
    originals = []

    def timed(function, label):
        @wraps(function)
        def call(*args, **kwargs):
            stack.append(label)
            start = perf_counter()
            try:
                return function(*args, **kwargs)
            finally:
                samples["/".join(stack)].append(perf_counter() - start)
                stack.pop()
        return call

    try:
        for owner, name in targets:
            function = getattr(owner, name)
            originals.append((owner, name, function))
            setattr(owner, name, timed(function, name))
        yield samples
    finally:
        for owner, name, function in originals:
            setattr(owner, name, function)


def run(sizes):
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ.setdefault(
        "NUMBA_CACHE_DIR", str(Path(tempfile.gettempdir()) / "dqcp_v2_cpp_review_numba_cache")
    )
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import numba
    import numpy
    import scipy
    import threadpoolctl
    from dqcp_v2 import _dd_linalg, correlators, parallel, propagator, sampler, stabilization
    from dqcp_v2 import cluster_stage1_campaign as campaign

    targets = (
        (sampler.SlicePCNSampler, "__init__"),
        (sampler.SlicePCNSampler, "sweep"),
        (propagator.QuadratureStrang2, "layer"),
        (sampler, "bridge_log_weights"),
        (stabilization, "_qr_history"),
        (parallel, "measure_spin_all"),
        (stabilization, "unequal_time_greens_qr_many"),
        (_dd_linalg, "refine_unequal_greens_dd_single"),
        (correlators, "measure_spin_singlets"),
        (correlators, "spin_channels_multiplet"),
        (correlators, "equal_time_spin_blocks"),
    )
    with threadpoolctl.threadpool_limits(limits=1):
        warmup_start = perf_counter()
        with redirect_stdout(sys.stderr):
            campaign.warmup_numba_jit()
        warmup_seconds = perf_counter() - warmup_start
        result = {
            "environment": {
                "cpu": cpu_name(), "os": platform.platform(), "python": platform.python_version(),
                "numpy": numpy.__version__, "scipy": scipy.__version__, "numba": numba.__version__,
                "threadpoolctl": threadpoolctl.__version__, "blas_threads": 1, "processes": 1,
                "numpy_blas": next((lib["internal_api"] + " " + lib["version"]
                                    for lib in threadpoolctl.threadpool_info()
                                    if "numpy" in lib.get("filepath", "").lower()), None),
            },
            "jit_warmup_seconds_excluded": round(warmup_seconds, 2),
            "scope": "Worker wall time. Nested timers are inclusive. Per-call samples are retained for stages called fewer than eight times. Excludes checkpoint I/O and ensemble analysis.",
            "runs": [],
        }
        with collect_timings(targets) as samples:
            for n in sizes:
                point = f"N{n}_g1.0"
                spec = campaign.STAGE1_SPECS[point]
                plan = campaign.build_point_plans(spec)["main"]
                config = {
                    "n": n, "g": plan["g"], "dt": plan["dt"], "slices": plan["slices"],
                    "chain_ids": (0,), "root_seed": spec["seed_base"] + 1,
                    "task_id": f"stage1_{point}_main", "pairs": plan["pairs"], "block_length": 1,
                    "warmup": 1, "step": 0.30, "processes": 1, "all_channels": True,
                    "sampler": "slice_pcn", "bridge_weight": 0.25, "measure_every": 2,
                    "propagator_kind": "quadrature_strang2", "relatives": tuple(plan["relatives"]),
                    "collective_step": 0.25,
                }
                samples.clear()
                start = perf_counter()
                parallel.run_singlet_chains(**config)
                elapsed = perf_counter() - start
                timings = {
                    path: {
                        "calls": len(values), "seconds": round(sum(values), 5),
                        "samples_seconds": [round(item, 5) for item in values] if len(values) < 8 else None,
                    } for path, values in samples.items()
                }
                result["runs"].append({
                    "n": n, "g": config["g"], "dt": config["dt"], "theta": round(plan["theta"], 12),
                    "slices": config["slices"], "pair_count": len(config["pairs"]),
                    "relatives": plan["relatives"], "chain_id": 0, "root_seed": config["root_seed"],
                    "task_id": config["task_id"], "warmup_sweeps": 1, "additional_sweeps": 6,
                    "measure_every": 2, "measurements": 3, "block_length": 1,
                    "worker_wall_seconds": elapsed, "timings": timings,
                })
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, choices=(8, 12), nargs="+", default=(8, 12))
    parser.add_argument("--output", type=Path, help="JSON destination (defaults to stdout)")
    args = parser.parse_args()
    report = json.dumps(run(args.sizes), indent=2, allow_nan=False) + "\n"
    if args.output is None:
        sys.stdout.write(report)
    else:
        args.output.write_text(report, encoding="utf-8")
