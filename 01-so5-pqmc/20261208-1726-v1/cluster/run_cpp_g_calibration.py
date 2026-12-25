"""Blind CPU PQMC coupling calibration; ED files are opened only after tuning freezes.

The design scale 0.20 sqrt(N) is a declared planning assumption, never an ED
input. Measured QMC alpha and diagnostics determine analysis eligibility.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from cluster import run_cpp_high_rank_spectrum as hr


def geometry(n, theta, coarse_dt, n_anchors=8, *, target_tau_over_alpha=0.95,
             tau_over_alpha_bounds=(0.85, 1.15), min_target_tau=0.48):
    """Use common physical lags, and retain the full reflection-symmetric span."""
    if type(n_anchors) is not int or n_anchors < 1:
        raise ValueError("n_anchors must be a positive integer")
    slices = round(theta / coarse_dt)
    if slices % 2 or not math.isclose(slices * coarse_dt, theta, abs_tol=1e-12):
        raise ValueError("projection depth must have an even integral slice count")
    alpha_design = .20 * math.sqrt(n)
    # Use a uniform physical lag step of 0.04 across N=5,8,12 so plateau
    # windows and GEVP reference times match on a common physical scale.
    min_stride = 1 if n_anchors % 2 == 0 else 2
    phys_stride = max(1, round(0.04 / coarse_dt))
    if not math.isclose(phys_stride * coarse_dt, 0.04, abs_tol=1e-12):
        phys_stride = min_stride
    lag_stride = math.lcm(min_stride, phys_stride)
    step_tau = lag_stride * coarse_dt
    target_tau = max(float(min_target_tau), float(target_tau_over_alpha) * alpha_design)
    max_lag = lag_stride * round(target_tau / step_tau)
    lo_ratio, hi_ratio = tau_over_alpha_bounds
    if max_lag * coarse_dt / alpha_design < lo_ratio:
        max_lag += lag_stride
    if not lo_ratio <= max_lag * coarse_dt / alpha_design <= hi_ratio:
        raise ValueError(f"no compatible lag in the design interval [{lo_ratio}, {hi_ratio}] alpha")
    lags = list(range(0, max_lag + 1, lag_stride))
    radius = n_anchors // 2
    desired = math.ceil((5.0 * alpha_design) / coarse_dt - 1e-12)
    available = (slices - max_lag) // 2 - radius
    buffer = min(desired, available)
    if buffer < 0 or len(lags) < 4:
        raise ValueError("infeasible geometry: insufficient exterior buffer or lag points")
    return buffer, lags, {"alpha_design": alpha_design,
        "tau_max_over_alpha_design": max_lag*coarse_dt/alpha_design,
        "scale_policy": "PQMC-only planning assumption alpha_design=0.20*sqrt(N)",
        "desired_buffer_tau": 5.0 * alpha_design,
        "min_buffer_tau": buffer * coarse_dt,
        "below_design_buffer": buffer < desired,
        "requested_anchor_span": n_anchors,
        "effective_pairs_per_even_lag": n_anchors,
        "anchor_policy": "exact reflection-symmetric coarse grid; anchors are correlated measurements, not independent samples",
        "coarse_anchor_offset_max_tau": radius * coarse_dt,
        "fine_anchor_offset_max_tau": radius * coarse_dt,
        "mesh_anchor_policy": "identical physical insertions using anchor_grid_step=1 coarse, 2 fine"}


DEEP_POINT_SPECS = {
    8: (7.68, .04, 1.485, (1.30, 1.65)),
    12: (8.96, .04, 1.386, (1.30, 1.65)),
}


def build_suite(suite="ed_g_cal", workers=1, chains=8, sweeps=800, warmup=250,
                batch_sweeps=200, n_anchors=8, measure_every=1, *,
                point_n=None, point_g=None, point_label=None):
    if suite not in ("ed_g_cal", "ed_g_cal_n8_deep", "ed_g_cal_n12_deep", "ed_g_cal_point"):
        raise ValueError("unknown suite " + suite)
    for name, value, minimum in (("workers", workers, 1), ("chains", chains, 2),
            ("sweeps", sweeps, 1), ("warmup", warmup, 0), ("batch_sweeps", batch_sweeps, 1)):
        if type(value) is not int or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if type(measure_every) is not int or measure_every != 1:
        raise ValueError("calibration requires measure_every=1")
    if suite == "ed_g_cal":
        grids = [(5, 6.24, .02, [.75, .82, .88, .94, 1.02], .95, (.85, 1.15), None),
                 (8, 7.52, .04, [.78, .84, .90, .96, 1.04], .95, (.85, 1.15), None),
                 (12, 8.32, .04, [.88, .95, 1.01, 1.08, 1.16], .95, (.85, 1.15), None),
                 (12, 6.24, .04, [1.01], .95, (.85, 1.15), None)]
        seed_base = 2026120300
    elif suite == "ed_g_cal_n8_deep":
        theta, dt_c, t_ratio, t_bounds = DEEP_POINT_SPECS[8]
        grids = [(8, theta, dt_c, [.78, .84, .90, .96, 1.04], t_ratio, t_bounds, None)]
        seed_base = 2026120410
    elif suite == "ed_g_cal_n12_deep":
        theta, dt_c, t_ratio, t_bounds = DEEP_POINT_SPECS[12]
        grids = [(12, theta, dt_c, [.88, .95, 1.01, 1.08, 1.16], t_ratio, t_bounds, None)]
        seed_base = 2026120420
    else:
        if point_n not in DEEP_POINT_SPECS or point_g is None or not math.isfinite(float(point_g)) or float(point_g) <= 0:
            raise ValueError("ed_g_cal_point requires --point-n in {8, 12} and positive finite --point-g")
        theta, dt_c, t_ratio, t_bounds = DEEP_POINT_SPECS[point_n]
        lbl = point_label or f"N{point_n:02d}_g{round(float(point_g)*10000):05d}"
        grids = [(point_n, theta, dt_c, [float(point_g)], t_ratio, t_bounds, lbl)]
        seed_base = 2026120450 + point_n * 100000 + round(float(point_g) * 10000) * 131
    tasks, pairs = [], []
    for n, theta, coarse_dt, gs, t_ratio, t_bounds, fixed_label in grids:
        buffer, lags, _ = geometry(n, theta, coarse_dt, n_anchors,
                                   target_tau_over_alpha=t_ratio, tau_over_alpha_bounds=t_bounds)
        for g in gs:
            if fixed_label is not None:
                label = fixed_label
            else:
                label = f"N{n:02d}_g{round(g*100):03d}"
                if n == 12 and theta == 6.24:
                    label += "_theta624"
            ids = []
            for factor in (1, 2):
                dt = coarse_dt / factor
                tid = label + f"_dt{round(dt*100):02d}"
                ids.append(tid)
                tasks.append(dict(task_id=tid, suite=suite, n=n, g=g, theta=theta,
                    slices=round(theta/dt), dt=dt, min_buffer=buffer*factor,
                    correlator_tau_steps=[lag*factor for lag in lags], workers=workers,
                    chains=chains, warmup=warmup, sweeps=sweeps, batch_sweeps=batch_sweeps,
                    seed=seed_base + len(tasks)*10007, method="pcn", backend="banded", engine="cpp",
                    step=min(.95,max(.15,1.35*n**(-.38)*(.05/dt)**.25)),
                    bridge_weight=.25, measure_every=1, n_anchors=n_anchors, anchor_grid_step=factor, avg_spatial=True,
                    angular=False, multipoles=True, auto_tune_step=True, bridge_theta0=.9))
            pairs.append((label, *ids))
    return tasks, pairs


def validate_geometry(cfg):
    from so5_sphere_qmc.correlators import build_time_pairs
    _, mapping = build_time_pairs(cfg["slices"], cfg["correlator_tau_steps"],
        n_anchors=cfg["n_anchors"], min_buffer=cfg["min_buffer"], anchor_grid_step=cfg["anchor_grid_step"])
    expected = cfg["n_anchors"]
    if any(len(pairs) != expected for pairs in mapping.values()):
        raise ValueError("anchor span was clipped by projection geometry")
    return {"physical_lags": [lag*cfg["dt"] for lag in mapping],
            "pair_counts": [len(pairs) for pairs in mapping.values()],
            "minimum_actual_exterior_tau": min(min(a,cfg["slices"]-b)
                for pairs in mapping.values() for a,b in pairs)*cfg["dt"]}


def campaign_plan(tasks, payloads, args):
    """Reviewable, replayable argument vectors plus immutable sampled-table identity."""
    common=["--suite",args.suite,"--preset",args.preset,"--workers",str(args.workers),
        "--chains",str(args.chains),"--warmup",str(args.warmup),"--sweeps",str(args.sweeps),
        "--batch-sweeps",str(args.batch_sweeps),"--measure-every",str(args.measure_every),
        "--n-anchors",str(args.n_anchors),"--shard-count",str(args.shard_count),
        "--out-dir",str(args.out_dir)]
    if args.suite == "ed_g_cal_point":
        common += ["--point-n", str(args.point_n), "--point-g", repr(float(args.point_g))]
        if args.point_label:
            common += ["--point-label", args.point_label]
    commands=[]
    for cfg in tasks:
        for shard in range(args.shard_count):
            commands.append(["sbatch","cluster/epyc9755_g_cal.sbatch",*common,
                "--only-task",cfg["task_id"],"--shard-index",str(shard)])
    merge=["sbatch","--dependency=afterok:<production-job-ids>","cluster/merge_g_cal.sbatch",*common]
    if args.only_task:
        for cfg in tasks:
            merge += ["--only-task",cfg["task_id"]]
    for path in args.ed_reference:
        merge += ["--ed-reference",str(path)]
    return {"schema":1,"suite":args.suite,"preset":args.preset,"ed_policy":"references opened only after tuning freezes",
        "sampled_table":[{"task":cfg,"operators":payloads[cfg["task_id"]],
            "fingerprint":hr.fingerprint(cfg,payloads[cfg["task_id"]]),
            "sampling":[hr.sampling_plan(cfg,"shard",args.shard_count,i) for i in range(args.shard_count)],
            "geometry":validate_geometry(cfg)} for cfg in tasks],
        "production_commands":commands,"merge_analysis_command":merge}


def load_campaign_result(cfg,payload,path,shard_count):
    result=hr.load_validated(path,hr.fingerprint(cfg,payload))
    sampling=result["provenance"]["sampling"]
    if sampling["mode"] == "shard" or sampling["shard_count"] != shard_count:
        raise ValueError("analysis requires a complete run with the requested shard_count")
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=["ed_g_cal", "ed_g_cal_n8_deep", "ed_g_cal_n12_deep", "ed_g_cal_point"], default="ed_g_cal")
    parser.add_argument("--point-n", type=int, default=None)
    parser.add_argument("--point-g", type=float, default=None)
    parser.add_argument("--point-label", type=str, default=None)
    parser.add_argument("--preset", choices=["calibration"], default="calibration")
    parser.add_argument("--only-task", action="append")
    parser.add_argument("--out-dir", type=Path, required=True)
    for name, default in (("workers",1),("chains",8),("sweeps",800),("warmup",250),
            ("batch-sweeps",200),("n-anchors",8),("measure-every",1),("shard-count",1),("shard-index",None)):
        parser.add_argument("--"+name, type=int, default=default)
    for name in ("merge-shards", "reconcile-richardson", "list-tasks"):
        parser.add_argument("--"+name, action="store_true")
    parser.add_argument("--analyze-calibration", "--analyze", dest="analyze", action="store_true")
    parser.add_argument("--write-plan",type=Path,help="write reviewable sampled table and submission commands without running")
    parser.add_argument("--ed-reference", type=Path, action="append", default=[])
    args = parser.parse_args(argv)
    try:
        tasks, pairs = build_suite(args.suite,args.workers,args.chains,args.sweeps,args.warmup,
            args.batch_sweeps,args.n_anchors,args.measure_every,
            point_n=args.point_n,point_g=args.point_g,point_label=args.point_label)
        ids = {t["task_id"] for t in tasks}
        if args.only_task and (len(set(args.only_task)) != len(args.only_task) or set(args.only_task)-ids):
            raise ValueError("--only-task contains duplicate or unknown task IDs")
        selected = [t for t in tasks if not args.only_task or t["task_id"] in args.only_task]
        if args.shard_count < 1 or (args.shard_index is not None and
                (not 0 <= args.shard_index < args.shard_count or args.chains//args.shard_count < 2)):
            raise ValueError("invalid shard count/index or fewer than two chains per shard")
        if args.merge_shards and args.shard_index is not None:
            raise ValueError("--merge-shards is incompatible with --shard-index")
        if (args.analyze or args.reconcile_richardson) and args.shard_index is not None:
            raise ValueError("analysis cannot consume a shard as a full run")
        if args.chains//args.shard_count < 2:
            raise ValueError("fewer than two chains per shard")
        if args.shard_count > 1 and args.shard_index is None and not (
                args.merge_shards or args.analyze or args.reconcile_richardson or args.list_tasks or args.write_plan):
            raise ValueError("--shard-count requires --shard-index or --merge-shards")
        if args.ed_reference and not (args.analyze or args.write_plan):
            raise ValueError("--ed-reference requires --analyze (blind tuning must freeze first)")
        geometry_rows = {t["task_id"]: validate_geometry(t) for t in selected}
    except ValueError as exc:
        parser.error(str(exc))
    specs, payloads = {}, {}
    for cfg in tasks:
        cfg.update(operator_preset=args.preset, operator_additions=[])
        specs[cfg["task_id"]],payloads[cfg["task_id"]] = hr.resolve_operators(cfg["n"],args.preset,[])
    if args.write_plan:
        hr.atomic_json(args.write_plan,campaign_plan(selected,payloads,args))
    if args.list_tasks or args.write_plan:
        if args.list_tasks:
            for cfg in selected:
                print(cfg["task_id"])
        return 0
    results, failures, records = [], [], []
    for cfg in selected:
        tid = cfg["task_id"]
        try:
            if args.merge_shards:
                result = hr.merge_task(cfg,specs[tid],payloads[tid],args.out_dir,args.shard_count)
            elif args.analyze or args.reconcile_richardson:
                result = load_campaign_result(cfg,payloads[tid],args.out_dir/(tid+".json"),args.shard_count)
            else:
                result = hr.run_task(cfg,specs[tid],payloads[tid],args.out_dir,args.shard_index,args.shard_count)
            results.append(result)
        except Exception as exc:
            failures.append({"task_id":tid,"status":hr.failure_kind(exc),"error":str(exc)})
    if not failures and (args.reconcile_richardson or args.analyze):
        selected_ids = {t["task_id"] for t in selected}
        selected_pairs = [p for p in pairs if p[1] in selected_ids and p[2] in selected_ids]
        try:
            records = hr.reconcile(tasks,selected_pairs,payloads,args.out_dir,independent_meshes=True)
            if args.analyze:
                from cluster.g_cal_analysis import analyze_calibration, load_blind_comparison
                by_id = {r["task_id"]:r for r in results}
                pair_ids = {p[0]:p[1:] for p in selected_pairs}
                rich = [{"result":r["result"], "coarse":by_id[pair_ids[r["pair"]][0]],
                         "fine":by_id[pair_ids[r["pair"]][1]]}
                        for r in records if r["status"] == "completed"]
                gates = {"tau_over_alpha_max": 1.85} if args.suite in ("ed_g_cal_n8_deep", "ed_g_cal_n12_deep", "ed_g_cal_point") else None
                frozen = analyze_calibration(results, richardson=rich, gates=gates)
                hr.atomic_json(args.out_dir/"calibration_frozen.json",frozen)
                if args.ed_reference:
                    compared = load_blind_comparison(frozen,args.ed_reference)
                    hr.atomic_json(args.out_dir/"calibration_ed_comparison.json",compared)
        except Exception as exc:
            failures.append({"stage":"analysis","status":hr.failure_kind(exc),"error":str(exc)})
    tag = "_"+selected[0]["task_id"] if len(selected)==1 else ""
    if args.shard_index is not None:
        tag += f"_s{args.shard_index}of{args.shard_count}"
    if args.suite == "ed_g_cal":
        geom_specs = [(5,6.24,.02,.95,(.85,1.15)),(8,7.52,.04,.95,(.85,1.15)),
                      (12,8.32,.04,.95,(.85,1.15)),(12,6.24,.04,.95,(.85,1.15))]
    elif args.suite == "ed_g_cal_n8_deep":
        geom_specs = [(8,*DEEP_POINT_SPECS[8])]
    elif args.suite == "ed_g_cal_n12_deep":
        geom_specs = [(12,*DEEP_POINT_SPECS[12])]
    else:
        geom_specs = [(args.point_n,*DEEP_POINT_SPECS[args.point_n])]
    hr.atomic_json(args.out_dir/("manifest"+tag+".json"),{"suite":args.suite,
        "preset":args.preset,"invocation":list(sys.argv[1:] if argv is None else argv),
        "sampled_table":[{"task":t,"operators":payloads[t["task_id"]],
            "fingerprint":hr.fingerprint(t,payloads[t["task_id"]])} for t in selected],
        "source_provenance":[r.get("provenance",{}) for r in results],
        "completed":[r["task_id"] for r in results],"failures":failures,"geometry":geometry_rows,
        "geometry_design":[dict(n=n,theta=theta,**geometry(n,theta,dt,args.n_anchors,
            target_tau_over_alpha=tr,tau_over_alpha_bounds=tb)[2])
            for n,theta,dt,tr,tb in geom_specs],
        "richardson":records})
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
