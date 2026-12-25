"""Slurm replay of each CPU optimization on complete Stage-1 main-arm chains."""
import argparse
from collections import defaultdict
from contextlib import ExitStack
import hashlib
import json
import os
from pathlib import Path
import platform
import socket
from time import perf_counter
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_info, threadpool_limits

from dqcp_v2 import cluster_stage1_campaign as campaign
from dqcp_v2 import parallel, sampler, so5_pqmc, stabilization
from dqcp_v2.propagator import QuadratureStrang2


STAGES = {
    "baseline": ("numba", "reference", "reference"),
    "layer": ("cpp", "reference", "reference"),
    "bridge": ("cpp", "shared", "reference"),
    "greens": ("cpp", "shared", "cached"),
}
RAW_TOL = 1e-9  # Mixed absolute/relative bound on paired raw arrays.


def write_json(path, data):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def run_stage(args):
    backend, bridge, greens = STAGES[args.stage]
    if args.stage in ("baseline", "layer", "bridge", "greens"):
        os.environ.update(DQCP_V2_SAMPLER_BACKEND="python", DQCP_V2_MEASUREMENT_BACKEND="python")
    os.environ.update(DQCP_V2_LAYER_BACKEND=backend, DQCP_V2_BRIDGE_QR=bridge,
                      DQCP_V2_GREEN_QR=greens)
    point = "N%d_g1.0" % args.n
    spec = campaign.STAGE1_SPECS[point]
    plan = campaign.build_point_plans(spec)["main"]
    count = 2 if args.n == 8 else 1
    ids = tuple(range(args.replica * count, (args.replica + 1) * count))
    warmup = 1 if args.short else spec["warmup_main"]
    length = 1 if args.short else spec["block_length"]
    every = spec["measure_every"]
    dst = args.out / ("N%d_r%d" % (args.n, args.replica)) / args.stage
    dst.mkdir(parents=True, exist_ok=True)
    source = Path(parallel.__file__).parent
    # Explicit selection is also checked after dispatch, including the old
    # Numba-only package used to make an independent frozen-source baseline.
    prop = QuadratureStrang2(args.n, 1., spec["dt"])
    actual = getattr(prop, "backend", "numba" if prop.use_numba else "numpy")
    if actual != backend:
        raise ValueError("requested %s, loaded %s" % (backend, actual))
    campaign.warmup_numba_jit()
    series = defaultdict(list)
    sweep = sampler.SlicePCNSampler.sweep
    measure = parallel.measure_spin_all
    green = stabilization.unequal_time_greens_qr_many
    weights = sampler.bridge_log_weights
    midpoint_fallbacks = []
    progress_every = 100

    def record_bridge(*pargs, **kwargs):
        result = weights(*pargs, **kwargs)
        flags = result.get("reference_fallback")
        if flags is not None and len(flags) == count and np.any(flags):
            midpoint_fallbacks.append({"completed_sweeps": len(series["target"]),
                                       "batch_indices": np.flatnonzero(flags).tolist()})
        return result

    def record_sweep(obj):
        mask = sweep(obj)
        series["accepted_bits"].append(np.packbits(mask, axis=-1))
        series["target"].append(obj.log_target.copy())
        series["collective_step"].append(obj.collective_steps.copy())
        if obj.sweeps % progress_every == 0:
            print("sweep", obj.sweeps, flush=True)
        return mask

    def record_green(*pargs, **kwargs):
        result = green(*pargs, **kwargs)
        idx = result["dd_promoted_chains"]
        series["dd_flags"].append(np.isin(np.arange(count), idx))
        return result

    def record_measure(*pargs, **kwargs):
        result = measure(*pargs, **kwargs)
        for key in ("one_point", "two_point"):
            series["singlet_" + key].append(result["singlet"][key])
        rows = result["spin_channels"]
        for key in rows[0]["two_point"]:
            series["pair_" + key].append(np.stack([r["two_point"][key] for r in rows], axis=1))
        return result

    with ExitStack() as stack:
        stack.enter_context(patch.object(sampler, "bridge_log_weights", record_bridge))
        stack.enter_context(patch.object(sampler.SlicePCNSampler, "sweep", record_sweep))
        stack.enter_context(patch.object(parallel, "measure_spin_all", record_measure))
        stack.enter_context(patch.object(stabilization, "unequal_time_greens_qr_many", record_green))
        start = perf_counter()
        run = parallel.run_singlet_chains(n=args.n, g=1., dt=spec["dt"], slices=plan["slices"],
            root_seed=spec["seed_base"] + 1, task_id="stage1_" + point + "_main", chain_ids=ids,
            pairs=plan["pairs"], block_length=length, warmup=warmup, measure_every=every,
            step=.30, sampler="slice_pcn", bridge_weight=.25, collective_step=.25,
            processes=1, chains_per_worker=count, all_channels=True,
            propagator_kind="quadrature_strang2", relatives=tuple(plan["relatives"]))
        seconds = perf_counter() - start
    checkpoint = dst / "checkpoint.npz"
    ck_hash = so5_pqmc.save_batch_checkpoint(run, checkpoint)
    trace = dst / "trace.npz"
    np.savez(trace, **{k: np.stack(v) for k, v in series.items()})
    expected_sweeps = warmup + 3 * length * every
    if len(series["target"]) != expected_sweeps or len(series["dd_flags"]) != 3 * length:
        raise ValueError("incomplete sweep or measurement series")
    src_hash = {p.name: digest(p) for p in (source / (k + ".py") for k in
                ("sampler", "stabilization", "propagator", "parallel", "correlators", "_dd_linalg"))}
    library = os.environ.get("DQCP_V2_LAYER_LIB")
    data = dict(n=args.n, stage=args.stage, replica=args.replica, chain_ids=ids, seed=spec["seed_base"]+1,
        task_id="stage1_" + point + "_main", slices=plan["slices"], pair_count=len(plan["pairs"]),
        warmup=warmup, block_length=length, measure_every=every, total_sweeps=expected_sweeps,
        measurements=3*length, dd_chain_measurements=int(np.sum(series["dd_flags"])),
        host=socket.gethostname(), job=os.environ.get("SLURM_JOB_ID"), cpu=list(os.sched_getaffinity(0)),
        python=platform.python_version(), numpy=np.__version__, blas=threadpool_info(),
        backend=actual, bridge=bridge, green=greens, elapsed_s=seconds, source_sha256=src_hash,
        midpoint_fallback_calls=midpoint_fallbacks,
        library_sha256=digest(Path(library)) if actual=="cpp" else None,
        checkpoint_sha256=ck_hash, trace_sha256=digest(trace))
    write_json(dst / "timing.json", data)
    print(args.stage, args.n, seconds, flush=True)


def compare_pair(first, second):
    info = {}
    ok = True
    for file in ("checkpoint", "trace"):
        with np.load(first / (file + ".npz")) as a, np.load(second / (file + ".npz")) as b:
            if set(a.files) != set(b.files):
                raise ValueError("raw array keys differ")
            for k in a.files:
                if k.startswith("worst_"):
                    continue  # Argmax of tied roundoff diagnostics is not an observable.
                x, y = a[k], b[k]
                if x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():
                    raise ValueError("invalid raw array " + k)
                exact = x.dtype.kind in "iub" or k in ("final_fields", "final_step", "collective_step")
                err = np.abs(x.astype(float) - y.astype(float)) if x.dtype.kind in "iub" else np.abs(x-y)
                scaled = float(np.max(err / np.maximum(1., np.maximum(np.abs(x), np.abs(y)))))
                passed = scaled == 0. if exact else scaled <= RAW_TOL
                info[file + "/" + k] = dict(max_abs=float(err.max()), max_scaled=scaled, passed=passed)
                if k == "accepted_bits":
                    info[file + "/" + k]["different_decisions"] = int(np.unpackbits(x ^ y).sum())
                ok = ok and passed
    return {"passed": ok, "arrays": info}


def compare(args):
    parent = args.out / ("N%d_r%d" % (args.n, args.replica))
    times = {s: json.loads((parent / s / "timing.json").read_text()) for s in STAGES}
    keys = ("n", "replica", "chain_ids", "seed", "task_id", "slices", "pair_count",
            "warmup", "block_length", "measure_every", "total_sweeps", "measurements", "host")
    for s, meta in times.items():
        if tuple(meta[key] for key in keys) != tuple(times["baseline"][key] for key in keys):
            raise ValueError("configuration mismatch in " + s)
        for kind in ("trace", "checkpoint"):
            if digest(parent / s / (kind + ".npz")) != meta[kind + "_sha256"]:
                raise ValueError("checksum mismatch: " + s + "/" + kind)
    cases = [("baseline", "layer"), ("layer", "bridge"), ("bridge", "greens"), ("baseline", "greens")]
    differences = {a + "_to_" + b: compare_pair(parent/a, parent/b) for a,b in cases}
    write_json(parent/"comparison.json", dict(stages=times, tolerance=RAW_TOL, differences=differences))
    if not all(v["passed"] for v in differences.values()):
        raise SystemExit("raw replay failed; see comparison.json")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--n", type=int, choices=(8,12), required=True)
    cli.add_argument("--replica", type=int, choices=(0,1), required=True)
    cli.add_argument("--stage", choices=tuple(STAGES)+("compare",), required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--short", action="store_true")
    args = cli.parse_args()
    if os.environ.get("SLURM_JOB_ID") and args.stage != "compare":
        cpus = sorted(os.sched_getaffinity(0))
        sibling_groups = {Path("/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list" % cpu)
                          .read_text().strip() for cpu in cpus}
        if len(sibling_groups) != 1:
            raise RuntimeError("expected one physical CPU in the Slurm step, got CPUs %s" % cpus)
        os.sched_setaffinity(0, {cpus[0]})
    with threadpool_limits(limits=1):
        if args.stage == "compare":
            compare(args)
        else:
            run_stage(args)
