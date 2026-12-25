"""Independent current-channel chains on matched Stage-1 projection geometries."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
import hashlib
import json
import multiprocessing
import os
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .cluster_stage1_campaign import STAGE1_SPECS, build_point_plans
from .correlators import measure_spin_current
from .native.runtime import compute_provenance, resolve_measurement
from .propagator import make_propagator
from .sampler import SlicePCNSampler
from .so5_pqmc import _add_backend_arguments, _execution_backend


WINDOWS = {"N8_g1.0": (0.48, 0.80, 1.00), "N12_g1.0": (0.60, 1.00, 1.24)}
ARMS = ("main", "dt_half", "theta_deep", "init_zeros")


def build_current_plan(point, arm, *, tau_max=None, fit_min=None, fit_max=None):
    """Reuse coarse Stage-1 anchors; reflect extensions about the same midpoint."""
    sp = STAGE1_SPECS[point]
    stage1 = build_point_plans(sp)
    main = stage1["main"]
    dt = main["dt"]
    n_slices = main["slices"]
    lo, hi, end = WINDOWS[point]
    lo = lo if fit_min is None else fit_min
    hi = hi if fit_max is None else fit_max
    end = end if tau_max is None else tau_max
    if not 0 < lo < hi < end or not np.all(np.isfinite((lo, hi, end))):
        raise ValueError("fit interval and diagnostic tail must be ordered and finite")
    for t in (lo, hi, end):
        if abs(round(t / dt) * dt - t) > 1e-10:
            raise ValueError("window endpoints must lie on the coarse time grid")
    if round((hi-lo)/dt) < 5 or round((end-hi)/dt) < 3:
        raise ValueError("need at least six fit times and three later diagnostic times")
    grouped = {}
    for a, b in main["pairs"]:
        grouped.setdefault(b - a, []).append((a, b))
    last = max(grouped)
    first_half = sorted(grouped[last])[:main["n_anchors"] // 2]
    for lag in range(last + 1, round(end / dt) + 1):
        first = [a - (lag - last + 1)//2 for a, _ in first_half]
        starts = sorted(first + [n_slices - a - lag for a in first])
        if starts[0] <= 0 or len(set(starts)) != main["n_anchors"]:
            raise ValueError("extended lag has insufficient exterior projection or anchors")
        grouped[lag] = [(a, a + lag) for a in starts]
    factor = 2 if arm == "dt_half" else 1
    slices = stage1[arm]["slices"]
    shift = (slices // factor - n_slices) // 2
    if 2*shift != slices // factor - n_slices:
        raise ValueError("cannot center anchors exactly")
    coarse_lags = list(range(round(end / dt) + 1))
    pairs = [[factor * (a + shift), factor * (b + shift)]
             for lag in coarse_lags for a,b in grouped[lag]]
    return {"N": sp["N"], "g": sp["g"], "dt": dt/factor, "slices": slices,
            "theta": slices * dt/factor, "pairs": pairs, "lags": [factor*l for l in coarse_lags],
            "taus": [i*dt for i in coarse_lags], "n_anchors": main["n_anchors"],
            "exterior_time": min(min(a, slices-b) for a,b in pairs)*dt/factor,
            "current_fit_window": [lo, hi], "pilot_ej": sp["pilot_ej"]}


def _make_layer(config, backend=None):
    p = config["plan"]
    options = {} if backend is None else {"backend": backend}
    return make_propagator(config["propagator_kind"], p["N"], p["g"], p["dt"], **options)


def _run_chain(config, cid, raw_dir, *, prop=None, sampler_backend=None,
               measurement_backend=None, execution_backend=None):
    p = config["plan"]
    if prop is None:
        prop = _make_layer(config)
    pairs = tuple(map(tuple, p["pairs"]))
    kwargs = {k: config[k] for k in ("step", "warmup", "bridge_weight", "bridge_theta0",
                                      "bridge_geometry", "collective_step", "init_mode")}
    measurement_backend = resolve_measurement(measurement_backend)
    s = SlicePCNSampler(prop, p["slices"], config["seed"], config["task_id"], (cid,),
                        sampler_backend=sampler_backend, **kwargs)
    if execution_backend is not None:
        execution_backend.update(compute_provenance(s.sampler_backend, measurement_backend))
    block_length = config["block_length"]
    every = config["measure_every"]
    n_measure = 3*block_length
    n_pairs = len(pairs)
    sums = np.zeros((3, n_pairs), dtype=complex)
    weights = np.zeros(n_measure)
    accept = np.zeros(n_measure)
    by_lag = np.zeros((n_measure, len(p["taus"])), dtype=complex)
    worst = {"max_condition": 0., "max_cut_logdet_spread": 0.}
    worst_sweep = dict.fromkeys(worst, -1)
    dd_measurements = 0
    sweep = 0
    phase = "warmup"
    try:
        for _ in range(config["warmup"]):
            sweep += 1
            s.sweep()
        for i in range(n_measure):
            phase = "update"
            for _ in range(every):
                sweep += 1
                accept[i] += s.sweep().mean() / every
            phase = "measure"
            weight = float(s.reweight[0])
            measured = measure_spin_current(s.layers, pairs, measurement_backend=measurement_backend)
            val = measured["current_J"][0]
            if not np.isfinite(val).all() or not np.isfinite(weight) or weight <= 0:
                raise FloatingPointError("nonfinite current or nonpositive reweighting factor")
            weights[i] = weight
            sums[i//block_length] += weight*val
            by_lag[i] = val.reshape(len(p["taus"]), p["n_anchors"]).mean(axis=1)
            dd_measurements += int(0 in measured["dd_promoted_chains"])
            for name in worst:
                score = float(measured[name][0])
                if not np.isfinite(score):
                    raise FloatingPointError(f"nonfinite {name}")
                if worst_sweep[name] < 0 or score > worst[name]:
                    worst[name], worst_sweep[name] = score, sweep
    except (FloatingPointError, np.linalg.LinAlgError) as exc:
        failure = Path(raw_dir) / f"failure_{cid:05d}.npz"
        np.savez_compressed(failure, fields=s.fields[0], chain_id=cid, sweep=sweep, phase=phase,
                            error=str(exc), config=json.dumps(config))
        raise RuntimeError(f"chain {cid} failed during {phase} at sweep {sweep}: {exc}; saved {failure}") from exc
    out = {"chain_ids": np.asarray([cid]), "series_weight": weights[None],
           "series_accept": accept[None], "series_current_J_by_lag": by_lag[None],
           "final_step": s.steps.copy(), "final_collective_step": s.collective_steps.copy()}
    for b in range(3):
        prefix = f"B{b+1}"
        out[prefix+"_channel_current_J"] = sums[b:b+1]
        out[prefix+"_count"] = np.array([block_length])
        out[prefix+"_weight_numerator"] = np.array([weights[b*block_length:(b+1)*block_length].sum()])
    for name, val in worst.items():
        out["worst_"+name+"_scores"] = np.array([val])
        out["worst_"+name+"_sweeps_including_warmup"] = np.array([worst_sweep[name]])
    out["dd_promoted_measurements"] = np.array([dd_measurements])
    if execution_backend is not None:
        # The current-only contraction never computes the tensor channel.
        execution_backend.update(reference_replays=int(s.reference_replays),
                                 near_replays=int(s.near_replays), tensor_refinements=0)
    return out


def _save_chain(config, cid, raw_dir, layer_backend=None, sampler_backend=None, measurement_backend=None):
    with threadpool_limits(limits=1):
        prop = _make_layer(config, layer_backend)
        execution_backend = _execution_backend(getattr(prop, "backend", "numpy"),
                                               getattr(prop, "native_library", None))
        result = _run_chain(config, cid, raw_dir, prop=prop, sampler_backend=sampler_backend,
                            measurement_backend=measurement_backend, execution_backend=execution_backend)
    path = Path(raw_dir) / f"chain_{cid:05d}.npz"
    temporary = path.with_suffix(".tmp.npz")
    np.savez_compressed(temporary, **result)
    temporary.replace(path)
    return {"chain_ids": [cid], "path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "execution_backend": execution_backend}


@contextmanager
def _writer_lock(path):
    """The kernel releases this lock when a job exits, including after preemption."""
    with path.open("a+b") as handle:
        if os.name == "nt":
            import msvcrt
            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def run_arm(config, out_dir, workers, chain_start, chains, *, layer_backend=None,
            sampler_backend=None, measurement_backend=None):
    if workers < 1 or chains < 1 or chain_start < 0:
        raise ValueError("positive worker/chain counts and a nonnegative first chain ID required")
    pt = config["point"]
    dest = Path(out_dir).resolve() / "points" / pt
    dest.mkdir(parents=True, exist_ok=True)
    path = dest / f"{pt}_{config['arm']}.json"
    raw = dest / (path.stem + "_raw")
    raw.mkdir(exist_ok=True)
    ids = list(range(chain_start, chain_start+chains))
    config = json.loads(json.dumps(config))
    with _writer_lock(path.with_suffix(".lock")):
        if path.exists():
            doc = json.loads(path.read_text(encoding="utf8"))
            if config.get("source_sha256") != doc.get("source_sha256"):
                raise ValueError("current run source configuration differs; use the original code "
                                 "to resume this manifest or use a separate --out-dir for the new sources")
            if any(doc.get(k) != v for k,v in config.items()):
                raise ValueError("current run configuration differs from existing manifest")
        else:
            doc = {**config, "checkpoint_files": [], "planned_chain_ids": [], "completed_chain_ids": []}
        doc["planned_chain_ids"] = sorted(set(doc["planned_chain_ids"]).union(ids))
        records = {}
        for record in doc["checkpoint_files"]:
            [cid] = record["chain_ids"]
            if cid in records or hashlib.sha256(Path(record["path"]).read_bytes()).hexdigest() != record["sha256"]:
                raise ValueError(f"duplicate chain or checksum mismatch at chain {cid}")
            records[cid] = record
        def flush(status):
            doc.update(status=status, completed_chain_ids=sorted(records),
                       checkpoint_files=[records[c] for c in sorted(records)])
            tmp = path.with_suffix(".tmp.json")
            tmp.write_text(json.dumps(doc, indent=2, allow_nan=False)+"\n", encoding="utf8")
            tmp.replace(path)
        pending = sorted(set(doc["planned_chain_ids"]) - records.keys())
        flush("RUNNING")
        if pending:
            with ProcessPoolExecutor(max_workers=min(workers,len(pending)),
                                     mp_context=multiprocessing.get_context("spawn")) as pool:
                tasks = {pool.submit(_save_chain, config, cid, str(raw), layer_backend,
                                     sampler_backend, measurement_backend): cid for cid in pending}
                errors = {}
                for future in as_completed(tasks):
                    cid = tasks[future]
                    try:
                        records[cid] = future.result()
                    except Exception as exc:
                        errors[str(cid)] = str(exc)
                    doc["failed_chain_errors"] = errors
                    flush("RUNNING")
                    print(f"{pt} {config['arm']} chains {len(records)}/{len(doc['planned_chain_ids'])}", flush=True)
                if errors:
                    flush("INCOMPLETE_FAILED_CHAINS")
                    raise RuntimeError(f"{len(errors)} chains failed; inspect {path}")
        flush("COMPLETED_CURRENT_ARM")
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--point", choices=tuple(WINDOWS), required=True)
    ap.add_argument("--arm", choices=ARMS, required=True)
    ap.add_argument("--out-dir", type=Path)
    ap.add_argument("--workers", type=int, default=1)
    _add_backend_arguments(ap)
    ap.add_argument("--chains", type=int)
    ap.add_argument("--chain-start", type=int, default=0)
    ap.add_argument("--warmup", type=int)
    ap.add_argument("--block-length", type=int)
    ap.add_argument("--measure-every", type=int)
    ap.add_argument("--tau-max", type=float)
    ap.add_argument("--fit-min", type=float)
    ap.add_argument("--fit-max", type=float)
    ap.add_argument("--print-plan", action="store_true")
    args = ap.parse_args()
    point, arm = args.point, args.arm
    plan = build_current_plan(point, arm, tau_max=args.tau_max, fit_min=args.fit_min, fit_max=args.fit_max)
    sp = STAGE1_SPECS[point]
    base_warmup = {"main":"warmup_main","dt_half":"warmup_dt_half"}.get(arm,"warmup_ctrl")
    source_files = ("current_campaign", "correlators", "sampler", "propagator", "model", "operators",
                    "stabilization", "_dd_linalg")
    sources = {s: hashlib.sha256(Path(__file__).with_name(s+".py").read_bytes()).hexdigest() for s in source_files}
    for source in sorted(Path(__file__).with_name("native").glob("*.py")):
        sources["native." + source.stem] = hashlib.sha256(source.read_bytes()).hexdigest()
    config = {"schema": "dqcp-v2-current-arm-v1", "point": point, "arm": arm, "plan": plan,
              "N": plan["N"], "g": plan["g"], "dt": plan["dt"], "theta": plan["theta"], "slices": plan["slices"],
              "seed": sp["seed_base"], "task_id": f"current_gap_v1_{point}_{arm}",
              "propagator_kind": "quadrature_strang2", "sampler": "slice_pcn", "field_dist": "gaussian",
              "init_mode": "zeros" if arm == "init_zeros" else "gaussian",
              "step": 0.30, "collective_step": 0.25, "bridge_weight": 0.25, "bridge_theta0": 0.9,
              "bridge_geometry": "orbital_rotating", "source_sha256": sources,
              "warmup": sp[base_warmup] if args.warmup is None else args.warmup,
              "block_length": sp["block_length"] if args.block_length is None else args.block_length,
              "measure_every": sp["measure_every"] if args.measure_every is None else args.measure_every}
    chains = sp["chains_main" if arm == "main" else "chains_ctrl"] if args.chains is None else args.chains
    if config["warmup"] < 0 or min(config["block_length"], config["measure_every"], chains, args.workers) < 1:
        ap.error("invalid sampling controls")
    if args.print_plan:
        print(json.dumps({"point":point, "arm":arm, "chains":chains, "warmup":config["warmup"],
                          "dt":plan["dt"], "slices":plan["slices"], "theta":plan["theta"],
                          "exterior_time":plan["exterior_time"], "fit":plan["current_fit_window"],
                          "tau_max":plan["taus"][-1], "n_pairs":len(plan["pairs"])}))
        return
    if not args.out_dir:
        ap.error("--out-dir is required for sampling")
    print(run_arm(config, args.out_dir, args.workers, args.chain_start, chains,
                  layer_backend=args.layer_backend, sampler_backend=args.sampler_backend,
                  measurement_backend=args.measurement_backend), flush=True)


if __name__ == "__main__":
    main()
