"""Blind native CUDA coupling scans, independent-mesh Richardson tuning and ED comparison.

For large spheres the common provisional g grid brackets 1.0 and the projection
depth is 2.30 sqrt(N) rounded up to even coarse slices. Projection eligibility
is decided from measured data by cluster.g_cal_analysis.
"""
import argparse
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_g_calibration as reference
from cluster import run_cpp_high_rank_spectrum as hr
from cpp_cpu.operators import calibration_operators, operator_plan_fingerprint, operator_spec
from cuda_gpu import run_cuda_gpu
from cuda_gpu.calibration_shards import archive_path, merge_task, publish_result, shard_path, store_raw

geometry = reference.geometry
validate_geometry = reference.validate_geometry


def build_suite(suite="ed_g_cal", *, chains=8, warmup=250, sweeps=800,
                n_anchors=8, devices=(0,), chunk_chains=None,
                point_n=None, point_g=None, point_label=None):
    devices = list(devices)
    if (not devices or any(type(i) is not int or i < 0 for i in devices)
            or (chunk_chains is not None and (type(chunk_chains) is not int or chunk_chains < 1))):
        raise ValueError("invalid CUDA device ordinals or chunk size")
    if suite == "large_n_g_cal":
        base = reference.build_suite(chains=chains, warmup=warmup, sweeps=sweeps, n_anchors=n_anchors)[0][0]
        tasks, pairs = [], []
        for n in (16, 20, 24):
            theta = round(.08 * math.ceil(2.30 * math.sqrt(n) / .08), 2)
            buffer, lags, _ = geometry(n, theta, .04, n_anchors)
            for g in (.88, .95, 1.01, 1.08, 1.16):
                label = f"N{n:02d}_g{round(g*100):03d}"
                ids = []
                for factor in (1, 2):
                    dt = .04/factor
                    tid = label + f"_dt{round(dt*100):02d}"
                    ids.append(tid)
                    tasks.append(dict(base, suite=suite, task_id=tid, n=n, theta=theta, g=g,
                        slices=round(theta/dt), dt=dt, min_buffer=buffer*factor,
                        correlator_tau_steps=[lag*factor for lag in lags], anchor_grid_step=factor,
                        seed=2027120300 + len(tasks)*10007,
                        step=min(.95, max(.15, 1.35*n**(-.38)*(.05/dt)**.25))))
                pairs.append((label, *ids))
    elif suite in ("ed_g_cal", "ed_g_cal_n8_deep", "ed_g_cal_n12_deep", "ed_g_cal_point"):
        tasks, pairs = reference.build_suite(suite=suite, chains=chains, warmup=warmup, sweeps=sweeps,
            n_anchors=n_anchors, point_n=point_n, point_g=point_g, point_label=point_label)
    else:
        raise ValueError("unknown suite " + suite)
    for cfg in tasks:
        del cfg["workers"], cfg["batch_sweeps"]
        specs = calibration_operators(cfg["n"])
        cfg.update(engine="cuda_gpu", backend="cuda_gpu", devices=devices, chunk_chains=chunk_chains,
                   operator_preset="calibration",
                   operator_plan_fingerprint=operator_plan_fingerprint(specs, n=cfg["n"],
                                                                       avg_spatial=cfg["avg_spatial"]))
    return tasks, pairs


def run_task(cfg, specs, payload, out, shard_index=None, shard_count=1, runner=None):
    sampled = hr.sampling_plan(cfg, "unsharded" if shard_index is None else "shard",
                               shard_count, shard_index)
    fp = hr.fingerprint(cfg, payload)
    sid = hr.sampling_fingerprint(cfg, payload, sampled)
    plan_id = cfg["operator_plan_fingerprint"]
    path = (Path(out) / (cfg["task_id"] + ".json") if shard_index is None else
            shard_path(cfg, out, shard_index, shard_count))
    if path.exists():
        result = hr.load_validated(path, fp, sampled)
        if shard_index is not None and hr.file_digest(archive_path(path,sid)) != result["provenance"]["raw_sha256"]:
            raise ValueError("GPU raw shard digest mismatch")
        return result
    opts = {key: val for key, val in cfg.items() if key not in
            ("task_id", "suite", "dt", "engine", "backend", "operator_preset", "operator_plan_fingerprint")}
    opts.update(operators=specs, seed=sampled["seeds"][0], chains=sampled["chains"][0])
    prov = dict(task=cfg, operators=payload, schema=1, engine="cuda_gpu", fingerprint=fp,
                operator_plan_fingerprint=plan_id, sampling=sampled, sampling_fingerprint=sid)
    runner = run_cuda_gpu if runner is None else runner
    if shard_index is None:
        result = runner(**opts)
    else:
        result, raw = runner(**opts, _return_raw=True)
        if raw["correlator_data"]["operator_plan_fingerprint"] != plan_id:
            raise ValueError("native operator plan fingerprint mismatch")
        archive = archive_path(path,sid)
        store_raw(archive, raw, sid, plan_id)
        prov.update(shard_index=shard_index, shard_count=shard_count, raw_sha256=hr.file_digest(archive))
    # Per-chain arrays live in the binary shard; the public analysis file is JSON.
    corr = result.pop("correlator_data", None)
    if (corr or result).get("operator_plan_fingerprint") != plan_id:
        raise ValueError("native operator plan fingerprint mismatch")
    result.update(task_id=cfg["task_id"], status="completed", operator_plan_fingerprint=plan_id, provenance=prov)
    return publish_result(path, result)


def _campaign_plan(tasks, payloads, args):
    common = ["python", "-B", "-m", "cuda_gpu.run_gpu_g_calibration", "--suite", args.suite,
              "--out-dir", str(args.out_dir), "--devices", ",".join(map(str, args.devices))]
    for name in ("chains", "sweeps", "warmup", "n_anchors", "shard_count", "chunk_chains"):
        value = getattr(args, name)
        if value is not None:
            common += ["--" + name.replace("_", "-"), str(value)]
    rows, commands = [], []
    for cfg in tasks:
        sampling = []
        for index in range(args.shard_count):
            cmd = common + ["--only-task", cfg["task_id"]]
            mode = "shard" if args.shard_count > 1 or args.shard_index is not None else "unsharded"
            if mode == "shard":
                cmd += ["--shard-index", str(index)]
            commands.append(cmd)
            sampling.append(hr.sampling_plan(cfg, mode, args.shard_count, index if mode == "shard" else None))
        payload = payloads[cfg["task_id"]]
        rows.append(dict(task=cfg, operators=payload, fingerprint=hr.fingerprint(cfg, payload),
                         sampling=sampling, geometry=validate_geometry(cfg)))
    analysis = common + ["--analyze", "--reconcile-richardson"]
    if args.shard_count > 1 or args.shard_index is not None:
        analysis.append("--merge-shards")
    for tid in args.only_task or []:
        analysis += ["--only-task", tid]
    for path in args.ed_reference:
        analysis += ["--ed-reference", str(path)]
    return dict(schema=1, suite=args.suite, sampled_table=rows,
                production_commands=commands, merge_analysis_command=analysis)


def _devices(text):
    try:
        values = [int(x) for x in text.split(",")]
        if min(values) < 0:
            raise ValueError
        return values
    except ValueError as exc:
        raise argparse.ArgumentTypeError("devices must be comma-separated nonnegative ordinals") from exc


def reconcile(selected, results, out):
    """Extrapolate validated complete mesh runs with disjoint Philox seed sets."""
    from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
    records, rich = [], []
    for label, coarse_id, fine_id in selected:
        coarse, fine = results[coarse_id], results[fine_id]
        runs = [coarse, fine]
        sampling = [r["provenance"]["sampling"] for r in runs]
        if any(s["mode"] == "shard" for s in sampling) or set(sampling[0]["seeds"]) & set(sampling[1]["seeds"]):
            raise ValueError("independent mesh reconciliation requires complete runs with disjoint seeds")
        value = richardson_extrapolate_dt(coarse, fine)
        paths = [Path(out)/(r["task_id"]+".json") for r in runs]
        value.update(uncertainty_policy="independent meshes; all task/shard seeds verified disjoint",
            source_diagnostics={r["task_id"]: r.get("correlators", {}) for r in runs},
            provenance=dict(engine="cuda_gpu", sources=list(map(str,paths)),
                source_sha256=[hr.file_digest(p) for p in paths],
                source_fingerprints=[r["provenance"]["sampling_fingerprint"] for r in runs],
                independent_mesh_sampling=sampling))
        hr.atomic_json(Path(out)/(label+"_richardson.json"), value)
        records.append(dict(pair=label, status="completed", result=value))
        rich.append(dict(result=value, coarse=coarse, fine=fine))
    return records, rich


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=["ed_g_cal", "ed_g_cal_n8_deep", "ed_g_cal_n12_deep", "ed_g_cal_point", "large_n_g_cal"], default="ed_g_cal")
    parser.add_argument("--point-n", type=int, default=None)
    parser.add_argument("--point-g", type=float, default=None)
    parser.add_argument("--point-label", type=str, default=None)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--only-task", action="append")
    parser.add_argument("--devices", type=_devices, default=[0])
    parser.add_argument("--ed-reference", type=Path, action="append", default=[])
    parser.add_argument("--write-plan", type=Path)
    for name, default in (("chains",8), ("sweeps",800), ("warmup",250), ("n-anchors",8),
                          ("chunk-chains",None), ("shard-count",1), ("shard-index",None)):
        parser.add_argument("--" + name, type=int, default=default)
    for name in ("merge-shards", "reconcile-richardson", "list-tasks", "analyze"):
        parser.add_argument("--" + name, action="store_true")
    args = parser.parse_args(argv)
    try:
        tasks, pairs = build_suite(args.suite, chains=args.chains, sweeps=args.sweeps, warmup=args.warmup,
            devices=args.devices, chunk_chains=args.chunk_chains, n_anchors=args.n_anchors,
            point_n=args.point_n, point_g=args.point_g, point_label=args.point_label)
        ids = {cfg["task_id"] for cfg in tasks}
        if args.only_task and (len(set(args.only_task)) != len(args.only_task) or set(args.only_task)-ids):
            raise ValueError("duplicate or unknown task selection")
        tasks = [cfg for cfg in tasks if not args.only_task or cfg["task_id"] in args.only_task]
        reading = args.merge_shards or args.reconcile_richardson or args.analyze
        if args.shard_count < 1 or args.chains // args.shard_count < 2:
            raise ValueError("each shard requires at least two chains")
        if len(args.devices) > args.chains // args.shard_count:
            raise ValueError("each CUDA worker requires at least one chain")
        if args.shard_index is not None and (reading or not 0 <= args.shard_index < args.shard_count):
            raise ValueError("invalid production shard index or conflicting analysis stage")
        if args.shard_count > 1 and args.shard_index is None and not (reading or args.write_plan or args.list_tasks):
            raise ValueError("sharded production requires --shard-index")
        if args.ed_reference and not (args.analyze or args.write_plan):
            raise ValueError("--ed-reference requires --analyze after tuning")
        for cfg in tasks:
            validate_geometry(cfg)
    except ValueError as exc:
        parser.error(str(exc))
    specs = {cfg["task_id"]: calibration_operators(cfg["n"]) for cfg in tasks}
    payloads = {tid: [operator_spec(op) for op in ops] for tid, ops in specs.items()}
    if args.write_plan:
        hr.atomic_json(args.write_plan, _campaign_plan(tasks, payloads, args))
    if args.list_tasks:
        print("\n".join(specs))
    if args.write_plan or args.list_tasks:
        return 0
    results, failures, records = {}, [], []
    for cfg in tasks:
        tid = cfg["task_id"]
        try:
            if args.merge_shards:
                results[tid] = merge_task(cfg, specs[tid], payloads[tid], args.out_dir, args.shard_count)
            elif reading:
                results[tid] = reference.load_campaign_result(cfg, payloads[tid], args.out_dir/(tid+".json"),
                                                              args.shard_count)
            else:
                results[tid] = run_task(cfg, specs[tid], payloads[tid], args.out_dir, args.shard_index, args.shard_count)
        except Exception as exc:
            failures.append(dict(task_id=tid, status=hr.failure_kind(exc), error=str(exc)))
    if not failures and (args.reconcile_richardson or args.analyze):
        try:
            selected = [(label, coarse, fine) for label, coarse, fine in pairs if coarse in results and fine in results]
            if args.reconcile_richardson and len(selected)*2 != len(results):
                raise ValueError("Richardson reconciliation requires both selected meshes for every pair")
            records, rich = reconcile(selected, results, args.out_dir)
            if args.analyze:
                from cluster.g_cal_analysis import analyze_calibration, load_blind_comparison
                gates = {"tau_over_alpha_max": 1.85} if args.suite in ("ed_g_cal_n8_deep", "ed_g_cal_n12_deep", "ed_g_cal_point") else None
                frozen = analyze_calibration(list(results.values()), richardson=rich, gates=gates)
                hr.atomic_json(args.out_dir/"calibration_frozen.json", frozen)
                if args.ed_reference:
                    hr.atomic_json(args.out_dir/"calibration_ed_comparison.json",
                                   load_blind_comparison(frozen, args.ed_reference))
        except Exception as exc:
            failures.append(dict(stage="analysis", status=hr.failure_kind(exc), error=str(exc)))
    tag = "_"+tasks[0]["task_id"] if len(tasks)==1 else ""
    if args.shard_index is not None:
        tag += f"_s{args.shard_index}of{args.shard_count}"
    hr.atomic_json(args.out_dir/("manifest"+tag+".json"), dict(suite=args.suite,
        invocation=list(sys.argv[1:] if argv is None else argv), completed=list(results), failures=failures,
        source_provenance=[r["provenance"] for r in results.values()], richardson=records))
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
