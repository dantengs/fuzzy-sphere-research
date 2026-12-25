"""Reproducible CPU high-rank campaigns. Existing output is reused only by exact fingerprint.

No GPU imports or implicit reference-data reads. ED references are opt-in JSON.
Shards partition total chains; every shard needs at least two chains.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"


def atomic_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    name = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=str(path.parent),
                                         prefix=path.name + ".", suffix=".tmp", delete=False) as stream:
            name = stream.name
            json.dump(payload, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(name, path)
    finally:
        if name and os.path.exists(name):
            os.unlink(name)


def fingerprint(config, operator_payload):
    payload = {"schema": 1, "task": config, "operators": operator_payload}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":"),
                                    allow_nan=False).encode("utf-8")).hexdigest()


def file_digest(path):
    digest=hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):
            digest.update(block)
    return digest.hexdigest()


def sampling_plan(cfg, mode="unsharded", count=1, index=None):
    if mode not in ("unsharded", "shard", "merged") or count < 1:
        raise ValueError("invalid sampling mode/count")
    if mode == "unsharded" and (count != 1 or index is not None):
        raise ValueError("invalid unsharded sampling")
    if mode == "merged" and index is not None:
        raise ValueError("invalid merged shard index")
    if mode == "shard" and (index is None or not 0 <= index < count):
        raise ValueError("invalid shard index")
    if mode != "unsharded" and cfg["chains"] // count < 2:
        raise ValueError("fewer than two chains per shard")
    indices = [index] if mode == "shard" else list(range(count))
    return {"mode": mode, "shard_count": count, "shard_index": index,
            "seeds": [cfg["seed"] + 1000003 * i for i in indices],
            "chains": [cfg["chains"] // count + int(i < cfg["chains"] % count) for i in indices]}


def sampling_fingerprint(cfg, payload, sampling):
    return fingerprint(dict(cfg, sampling=sampling), payload)


def load_validated(path, expected, requested_sampling=None):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("provenance", {}).get("fingerprint") != expected:
        raise ValueError("task/operator fingerprint mismatch: " + str(path))
    provenance=data["provenance"]
    if fingerprint(provenance.get("task"),provenance.get("operators")) != expected:
        raise ValueError("stored provenance fingerprint mismatch: " + str(path))
    sampling = provenance.get("sampling", {})
    canonical = sampling_plan(provenance["task"], sampling.get("mode"),
                              sampling.get("shard_count", 0), sampling.get("shard_index"))
    if sampling != canonical or (requested_sampling is not None and sampling != requested_sampling):
        raise ValueError("sampling provenance mismatch: " + str(path))
    if provenance.get("sampling_fingerprint") != sampling_fingerprint(
            provenance["task"], provenance["operators"], sampling):
        raise ValueError("sampling fingerprint mismatch: " + str(path))
    if sampling["mode"] == "merged":
        sources = provenance.get("raw_shards", [])
        if provenance.get("raw_shards_fingerprint") != fingerprint(sources, []):
            raise ValueError("raw shard provenance fingerprint mismatch")
        if len(sources) != sampling["shard_count"] or any(
                source.get("seed") != sampling["seeds"][i] or source.get("index") != i
                or source.get("chains") != sampling["chains"][i] or not source.get("sha256")
                or source.get("sampling_fingerprint") != sampling_fingerprint(
                    provenance["task"], provenance["operators"],
                    sampling_plan(provenance["task"], "shard", sampling["shard_count"], i))
                for i, source in enumerate(sources)):
            raise ValueError("raw shard provenance mismatch")
    if data.get("status") != "completed":
        raise ValueError("output is not completed: " + str(path))
    return data


def build_suite(suite, workers=1, chains=8, sweeps=None, warmup=None, batch_sweeps=50, measure_every=1, n_anchors=1):
    if type(n_anchors) is not int or n_anchors < 1:
        raise ValueError("n_anchors must be a positive integer")
    rows = []
    if suite == "smoke":
        geometry = [("smoke", 6, 1.0, .32, .04, 1, [0, 2])]
    elif suite == "ed_verify":
        geometry = [("N05", 5, .8642902899515241, 5.20, .02, 112, [0,2,4,6,8,10,12,14,16,20,24,28]),
                    ("N08", 8, .8903705662882018, 6.56, .04, 71, list(range(0,15,2)))]
    elif suite == "large_sphere":
        # Banach-verified projection depths for bridge_weight=0.25 across 192-512 chains.
        geometry = [("N12", 12, 1.0092383457693275, 6.24, .04, 65, list(range(0,15,2))),
                    ("N16", 16, 1., 7.20, .04, 75, list(range(0,15,2))),
                    ("N20", 20, 1., 8.08, .04, 84, list(range(0,15,2))),
                    ("N24", 24, 1., 7.20, .04, 75, list(range(0,15,2))),
                    ("N32", 32, 1., 7.20, .04, 75, list(range(0,15,2)))]
    else:
        raise ValueError("unknown suite " + suite)
    pairs = []
    for label, n, g, theta, dt, buffer, lags in geometry:
        dual = suite == "ed_verify" or n == 12
        ids = []
        for factor in ([1, 2] if dual else [1]):
            mesh = dt / factor
            tid = label + "_dt" + str(int(round(mesh * 100))).zfill(2)
            ids.append(tid)
            rows.append(dict(task_id=tid, suite=suite, n=n, g=g, theta=theta,
                             slices=int(round(theta / mesh)), dt=mesh,
                             min_buffer=buffer * factor, correlator_tau_steps=[x * factor for x in lags],
                             workers=workers, chains=chains, warmup=warmup if warmup is not None else (2 if suite == "smoke" else 250),
                             sweeps=sweeps if sweeps is not None else (4 if suite == "smoke" else 400),
                             batch_sweeps=batch_sweeps,
                             seed=120300 + 100*n + factor, method="pcn", backend="banded", engine="cpp",
                             step=min(.95,max(.15,1.35*n**(-.38)*(.05/mesh)**.25)),
                             bridge_weight=.25, measure_every=int(measure_every), n_anchors=n_anchors, avg_spatial=True,
                             angular=False, multipoles=True, auto_tune_step=True, bridge_theta0=.9))
            if n_anchors > 1:
                from so5_sphere_qmc.correlators import build_time_pairs
                rows[-1]["anchor_grid_step"] = factor
                build_time_pairs(rows[-1]["slices"], rows[-1]["correlator_tau_steps"],
                                 min_buffer=rows[-1]["min_buffer"], n_anchors=n_anchors,
                                 anchor_grid_step=factor)
        if dual:
            pairs.append((label, ids[0], ids[1]))
    return rows, pairs


def failure_kind(exc):
    certificate_messages=("no strict Banach contraction","unresolved occupied overlap",
                          "layer violates J identity","full-space frame lost orthogonality")
    if isinstance(exc, FloatingPointError) and any(message in str(exc) for message in certificate_messages):
        return "certificate_failure"
    return "unexpected_failure"


def run_task(cfg, specs, payload, out_dir, shard_index=None, shard_count=1, runner=None):
    if runner is None:
        from so5_sphere_qmc.parallel import run_parallel
        runner = run_parallel
    cfg = dict(cfg)
    provenance = {"fingerprint": fingerprint(cfg, payload), "task": cfg,
                  "operators": payload, "engine": "cpp", "schema": 1}
    sampling = sampling_plan(cfg, "shard" if shard_index is not None else "unsharded",
                             shard_count, shard_index)
    provenance["sampling"] = sampling
    provenance["sampling_fingerprint"] = sampling_fingerprint(cfg, payload, sampling)
    tid = cfg["task_id"]
    path = Path(out_dir) / (tid + ".json")
    kwargs = {k:v for k,v in cfg.items() if k not in ("task_id", "suite", "dt", "operator_preset", "operator_additions",
                                                    "branch", "frozen_fss_source")}
    if shard_index is not None:
        if not 0 <= shard_index < shard_count or cfg["chains"] // shard_count < 2:
            raise ValueError("invalid shard index/count or fewer than two chains per shard")
        provenance.update(shard_index=shard_index, shard_count=shard_count)
        provenance["execution_fingerprint"]=fingerprint(
            dict(cfg,shard_index=shard_index,shard_count=shard_count),payload)
        path = Path(out_dir) / "shards" / (tid + "_s%dof%d.json" % (shard_index, shard_count))
        kwargs["chains"] = cfg["chains"] // shard_count + (shard_index < cfg["chains"] % shard_count)
        kwargs["seed"] += 1000003 * shard_index
        kwargs["shard_export_path"] = str(path.with_suffix(".pkl.gz"))
    if path.exists():
        data = load_validated(path, provenance["fingerprint"], sampling)
        if shard_index is not None:
            if any(data["provenance"].get(k) != provenance[k] for k in ("shard_index", "shard_count")):
                raise ValueError("shard identity mismatch")
            if data["provenance"].get("execution_fingerprint") != provenance["execution_fingerprint"]:
                raise ValueError("shard execution fingerprint mismatch")
            if not path.with_suffix(".pkl.gz").exists():
                raise ValueError("missing raw shard")
            if file_digest(path.with_suffix(".pkl.gz")) != data["provenance"].get("raw_sha256"):
                raise ValueError("raw shard digest mismatch")
        return data
    path.parent.mkdir(parents=True, exist_ok=True)
    kwargs["checkpoint_dir"] = str(Path(out_dir) / "checkpoints" / tid / provenance["sampling_fingerprint"])
    kwargs["resume"] = True
    result = runner(**kwargs, operators=specs)
    if shard_index is not None:
        provenance["raw_sha256"] = file_digest(path.with_suffix(".pkl.gz"))
    result.update(task_id=tid, status="completed", provenance=provenance)
    result.setdefault("dt", cfg["dt"])
    atomic_json(path, result)
    return result


def merge_task(cfg, specs, payload, out_dir, count, merger=None):
    if merger is None:
        from so5_sphere_qmc.parallel import merge_shard_files
        merger = merge_shard_files
    expected = fingerprint(cfg, payload)
    sampling = sampling_plan(cfg, "merged", count)
    destination = Path(out_dir) / (cfg["task_id"] + ".json")
    if destination.exists():
        return load_validated(destination, expected, sampling)
    paths = []
    sources = []
    for index in range(count):
        path = Path(out_dir) / "shards" / (cfg["task_id"] + "_s%dof%d.json" % (index,count))
        data = load_validated(path, expected, sampling_plan(cfg, "shard", count, index))
        if data["provenance"].get("shard_index") != index or data["provenance"].get("shard_count") != count:
            raise ValueError("shard identity mismatch")
        if data["provenance"].get("execution_fingerprint") != fingerprint(
                dict(cfg,shard_index=index,shard_count=count),payload):
            raise ValueError("shard execution fingerprint mismatch")
        raw = path.with_suffix(".pkl.gz")
        if not raw.exists():
            raise ValueError("missing raw shard " + str(raw))
        if file_digest(raw) != data["provenance"].get("raw_sha256"):
            raise ValueError("raw shard digest mismatch " + str(raw))
        paths.append(raw)
        sources.append({"path": str(raw), "sha256": data["provenance"]["raw_sha256"],
                        "index": index, "seed": sampling["seeds"][index],
                        "chains": sampling["chains"][index],
                        "sampling_fingerprint": data["provenance"]["sampling_fingerprint"]})
    result = merger(paths, operators=specs)
    result.update(status="completed", task_id=cfg["task_id"], provenance={
        "fingerprint":expected, "task":cfg, "operators":payload, "engine":"cpp", "schema":1,
        "sampling": sampling, "sampling_fingerprint": sampling_fingerprint(cfg, payload, sampling),
        "raw_shards": sources, "raw_shards_fingerprint": fingerprint(sources, [])})
    atomic_json(destination,result)
    return result


def reconcile(tasks, pairs, payloads, out_dir, *, independent_meshes=False):
    if not pairs:
        return []
    from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
    by_id = {task["task_id"]:task for task in tasks}
    records = []
    for label, coarse_id, fine_id in pairs:
        paths = [Path(out_dir)/(tid+".json") for tid in (coarse_id,fine_id)]
        if not all(path.exists() for path in paths):
            records.append({"pair":label,"status":"missing_partner"})
            continue
        runs = [load_validated(path, fingerprint(by_id[tid],payloads[tid]))
                for tid,path in zip((coarse_id,fine_id),paths)]
        a,b = sorted(runs,key=lambda r:r["dt"],reverse=True)
        if independent_meshes:
            seed_sets=[set(r["provenance"]["sampling"]["seeds"]) for r in (a,b)]
            if seed_sets[0] & seed_sets[1]:
                raise ValueError("independent mesh reconciliation requires disjoint seeds across every shard")
            if any(r["provenance"]["sampling"]["mode"] == "shard" for r in (a,b)):
                raise ValueError("independent mesh reconciliation requires complete runs")
        rich = richardson_extrapolate_dt(a,b)
        if not independent_meshes:
            rich.pop("dimension_covariance", None)
        denom = a["dt"]-b["dt"]
        for group in ("observables","gaps","dimensions"):
            for key, entry in rich.get(group,{}).items():
                if independent_meshes or not isinstance(entry,dict) or entry.get("se") is None:
                    continue
                def source(run):
                    corr = run.get("correlators", {})
                    if group == "observables":
                        if key == "alpha_qmc":
                            return corr.get("self_calibrated", {}).get("alpha_qmc_se")
                        if key == "A_phi":
                            return corr.get("A_phi_se")
                        return run.get(key + "_se", (run.get("multipoles") or {}).get(key + "_se"))
                    if group == "gaps":
                        return corr.get("channels", {}).get(key, {}).get("gap_se")
                    return corr.get("self_calibrated", {}).get("dimensions", {}).get(key, {}).get("Delta_se")
                ea,eb=source(a),source(b)
                if ea is None or eb is None:
                    raise ValueError(f"missing source uncertainty for extrapolated {group}/{key}")
                entry["se_independent"] = entry["se"]
                entry["se"] = (abs(b["dt"] * ea) + abs(a["dt"] * eb)) / denom
                entry["slope_se"] = (abs(ea) + abs(eb)) / denom
                entry["uncertainty_policy"] = "absolute weighted sum"
        rich["uncertainty_policy"] = ("independent meshes; all task/shard seeds verified disjoint" if independent_meshes
                                      else "absolute weighted sum; cross-mesh covariance unavailable")
        rich["source_diagnostics"]={r["task_id"]:r.get("correlators",{}) for r in runs}
        rich["provenance"]={"source_fingerprints":[r["provenance"]["sampling_fingerprint"] for r in runs],
                            "source_sha256": [file_digest(p) for p in paths],
                            "sources":[str(p) for p in paths],"engine":"cpp"}
        if independent_meshes:
            rich["provenance"]["independent_mesh_sampling"] = [r["provenance"]["sampling"] for r in runs]
        atomic_json(Path(out_dir)/(label+"_richardson.json"),rich)
        records.append({"pair":label,"status":"completed", "result": rich})
    return records


def dimension_composites(dimensions):
    """Conservative linear combinations: no unmeasured covariance assumption."""
    combinations = {
        "dt3_minus_t3": {"dt3": 1, "t3": -1},
        "dt4_minus_t4": {"dt4": 1, "t4": -1},
        "dT_minus_T": {"dT": 1, "tensor_T": -1},
        "hook21_minus_phi_plus_T": {"hook_21": 1, "phi_perp": -1, "tensor_T": -1},
        "hook31_minus_phi_plus_t3": {"hook_31": 1, "phi_perp": -1, "t3": -1},
    }
    ranks = ["phi_perp", "tensor_T", "t3", "t4", "t5", "t6"]
    for i, name in enumerate(ranks):
        combinations[name + "_per_rank"] = {name: 1.0 / (i + 1)}
        if i:
            combinations[name + "_minus_" + ranks[i - 1]] = {name: 1, ranks[i - 1]: -1}
        if 0 < i < len(ranks) - 1:
            combinations[name + "_second_difference"] = {ranks[i - 1]: 1, name: -2, ranks[i + 1]: 1}
    result = {}
    for label, terms in combinations.items():
        entries = [dimensions.get(key, {}) for key in terms]
        if any(entry.get("value") is None or entry.get("se") is None for entry in entries):
            continue
        result[label] = {"value": sum(terms[key] * dimensions[key]["value"] for key in terms),
                         "se": sum(abs(terms[key]) * dimensions[key]["se"] for key in terms),
                         "terms": terms, "uncertainty_policy": "absolute weighted sum; covariance unavailable"}
    return result


def ed_entries(ed):
    if not ed:
        return []
    if "runs" in ed:
        return ed["runs"]
    # Legacy extractor schema is keyed by N; require coupling metadata instead
    # of silently identifying a reference by sphere size alone.
    return [dict(value, n=int(key), g=value.get("g", value.get("g_star")))
            for key, value in ed.items() if str(key).isdigit() and isinstance(value, dict)]


def compare_ed(channels, dimensions, references, n, g):
    matches = [r for r in references if r.get("n", r.get("N")) == n and r.get("g", r.get("g_star")) == g]
    if len(matches) != 1:
        return {"status": "unmatched", "reason": "requires unique exact N,g reference"}
    compared = {}
    for key in set(channels) | set(dimensions):
        ref = matches[0].get("channels", {}).get("phi" if key == "phi_perp" else key, {})
        row = {}
        for quantity, entry in (("gap", channels.get(key, {})), ("Delta", dimensions.get(key, {}))):
            value, se = entry.get("value"), entry.get("se")
            if value is not None and ref.get(quantity) is not None:
                difference = value - ref[quantity]
                row[quantity] = {"qmc": value, "se": se, "ed": ref[quantity], "difference": difference,
                                 "z": difference / se if se is not None and se > 0 else None}
        if row:
            compared[key] = row
    return {"status": "matched", "channels": compared}


def extract_summary(results, ed=None, richardson=None):
    summary=[]
    for result in results:
        row={"task_id":result["task_id"],"provenance":result["provenance"],
             "observables":{"energy":{"value":result.get("energy"),"se":result.get("energy_se")}},
             "correlators":result.get("correlators",{})}
        corr = result.get("correlators", {})
        dimensions = {key: {"value": value.get("Delta"), "se": value.get("Delta_se")}
                      for key, value in corr.get("self_calibrated", {}).get("dimensions", {}).items()}
        channels = {key: {"value": value.get("gap"), "se": value.get("gap_se")}
                    for key, value in corr.get("channels", {}).items()}
        row["dimension_composites"] = dimension_composites(dimensions)
        if ed is not None:
            row["ed_comparison"] = compare_ed(channels, dimensions, ed_entries(ed), result.get("n"), result.get("g"))
        summary.append(row)
    rich_rows = {}
    for record in richardson or []:
        if record.get("status") != "completed":
            continue
        rich = dict(record["result"])
        rich["dimension_composites"] = dimension_composites(rich.get("dimensions", {}))
        if ed is not None:
            rich["ed_comparison"] = compare_ed(rich.get("gaps", {}), rich.get("dimensions", {}),
                                               ed_entries(ed), rich.get("n"), rich.get("g"))
        rich_rows[record["pair"]] = rich
    return {"runs":summary, "richardson": rich_rows,
            "ed_policy":"compare gaps to gaps and dimensions to dimensions; exact n,g match required"}


def finite_theta_ed(result):
    """Compare the projected energy and centered correlators on the measured time grid."""
    import numpy as np
    from so5_sphere_qmc.ed_correlators import exact_correlators
    from so5_sphere_qmc.correlators import build_time_pairs
    from cpp_cpu.operators import higher_order_operators, operator_spec
    cfg=result["provenance"]["task"]
    if cfg["n"] > 5:
        return {"status":"unsupported", "reason":"direct ED restricted to N <= 5"}
    _, mapping=build_time_pairs(cfg["slices"],cfg["correlator_tau_steps"],
                               n_anchors=cfg["n_anchors"],min_buffer=cfg["min_buffer"],
                               **({"anchor_grid_step": cfg["anchor_grid_step"]} if "anchor_grid_step" in cfg else {}))
    taus=[step*cfg["dt"] for step in sorted(mapping)]
    pairs=[[(a*cfg["dt"],b*cfg["dt"]) for a,b in mapping[step]] for step in sorted(mapping)]
    reference=exact_correlators(cfg["n"],cfg["g"],cfg["theta"],taus,
                               time_pairs_by_tau=pairs,higher_order=True)
    comparisons={}
    skipped={}
    corr=result.get("correlators",{})
    canonical={op.name: operator_spec(op) for op in higher_order_operators(cfg["n"])}
    requested={op["name"]: op for op in result["provenance"]["operators"]}
    for name,channel in corr.get("channels",{}).items():
        if name not in canonical or requested.get(name) != canonical[name]:
            skipped[name] = "operator specification differs from ED"
            continue
        measured_taus = channel.get("taus", corr.get("taus", []))
        if len(measured_taus) != len(taus) or not np.allclose(measured_taus, taus, rtol=1e-12, atol=1e-14):
            skipped[name] = "time grid mismatch"
            continue
        if name == "singlet_S":
            labels = channel.get("labels", [])
            observed = np.asarray(channel.get("C_matrix"), dtype=float)
            target = np.asarray(reference.get("singlet_S_matrix"), dtype=float)
            shape = (len(taus), len(labels), len(labels))
            if not labels or labels != reference.get("singlet_labels") or target.shape != shape:
                skipped[name] = "missing or incompatible singlet matrix basis"
                continue
            target = (target + target.swapaxes(-2, -1)) / 2
            errors = channel.get("C_matrix_se")
            convention = "symmetric connected matrix in the common singlet basis"
        else:
            shape = (len(taus),)
            observed = np.asarray(channel.get("C"), dtype=float)
            target = np.asarray(reference["channels"].get(name), dtype=float)
            errors = channel.get("C_se")
            convention = "connected" if name == "phi_para" else "two-point"
        if observed.shape != shape or target.shape != shape or not (
                np.isfinite(observed).all() and np.isfinite(target).all()):
            skipped[name] = "incompatible ED/QMC curve"
            continue
        comparisons[name] = {"qmc_C": observed.tolist(), "ed_C": target.tolist(), "qmc_C_se": errors,
                             "difference": (observed - target).tolist(), "convention": convention}
    return {"status":"completed","reference":reference,"time_pairs_by_tau":pairs,
            "energy_difference":None if result.get("energy") is None else result["energy"]-reference["energy"],
            "comparison_policy":"finite-Theta energy to energy; continuum ED retains QMC time-step bias",
            "correlator_comparison":comparisons,
            "skipped_channels":skipped,
            "qmc_channels":result.get("correlators",{}).get("channels",{})}


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite",choices=("smoke","ed_verify","large_sphere"),default="smoke")
    parser.add_argument("--preset",choices=("standard","higher_order","extended","calibration","onebody_towers"),default="higher_order")
    parser.add_argument("--add-operator", action="append", default=[],
                        help="Add a spec such as t6, ins:dt5:5:1:tz, or a JSON operator object")
    parser.add_argument("--only-n",type=int,action="append")
    parser.add_argument("--only-task",action="append")
    for name,default in (("workers",1),("chains",8),("sweeps",None),("warmup",None),("batch-sweeps",50),("measure-every",1),("n-anchors",1),("shard-count",1),("shard-index",None)):
        parser.add_argument("--"+name,type=int,default=default)
    for name in ("merge-shards","reconcile-richardson","extract-summary"):
        parser.add_argument("--"+name,action="store_true")
    parser.add_argument("--out-dir",type=Path,required=True)
    parser.add_argument("--ed-reference",type=Path)
    parser.add_argument("--compute-ed",action="store_true",help="compute finite-Theta ED for N <= 5")
    args=parser.parse_args(argv)
    tasks,pairs=build_suite(args.suite,args.workers,args.chains,args.sweeps,args.warmup,args.batch_sweeps,args.measure_every,args.n_anchors)
    specs,payloads={},{}
    for cfg in tasks:
        cfg["operator_preset"]=args.preset
        cfg["operator_additions"]=args.add_operator
        specs[cfg["task_id"]],payloads[cfg["task_id"]]=resolve_operators(cfg["n"],args.preset,args.add_operator)
    selected=[t for t in tasks if (not args.only_n or t["n"] in args.only_n) and
              (not args.only_task or t["task_id"] in args.only_task)]
    if not selected:
        parser.error("no tasks selected")
    if args.shard_count < 1 or (args.merge_shards and args.shard_index is not None):
        parser.error("invalid shard options")
    if args.shard_count > 1 and args.shard_index is None and not args.merge_shards and not (args.extract_summary or args.reconcile_richardson or args.compute_ed):
        parser.error("--shard-count requires --shard-index or --merge-shards")
    failures=[]
    results=[]
    analysis_only=args.reconcile_richardson or args.extract_summary or args.compute_ed
    for cfg in selected:
        tid=cfg["task_id"]
        try:
            if args.merge_shards:
                result=merge_task(cfg,specs[tid],payloads[tid],args.out_dir,args.shard_count)
            elif analysis_only:
                result=load_validated(args.out_dir/(tid+".json"),fingerprint(cfg,payloads[tid]))
            else:
                result=run_task(cfg,specs[tid],payloads[tid],args.out_dir,args.shard_index,args.shard_count)
            results.append(result)
        except Exception as exc:
            failure={"task_id":tid,"status":failure_kind(exc),"error_type":type(exc).__name__,"error":str(exc)}
            failures.append(failure)
            atomic_json(args.out_dir/(tid+"_failure.json"),failure)
    reconciled=[]
    if args.reconcile_richardson or args.extract_summary or (args.shard_index is None and not failures):
        try:
            reconciled=reconcile(tasks,pairs,payloads,args.out_dir)
        except Exception as exc:
            failures.append({"status":failure_kind(exc),"stage":"reconcile","error":str(exc)})
    if args.extract_summary or args.compute_ed:
        ed=json.loads(args.ed_reference.read_text(encoding="utf-8")) if args.ed_reference else None
        summary=extract_summary(results,ed,reconciled)
        if args.compute_ed or (args.suite == "ed_verify" and ed is None):
            for result in results:
                try:
                    summary.setdefault("finite_theta_ed",{})[result["task_id"]]=finite_theta_ed(result)
                except Exception as exc:
                    failures.append({"stage":"ed","status":failure_kind(exc),"error":str(exc)})
        atomic_json(args.out_dir/"summary.json",summary)
    manifest_name="manifest.json" if args.shard_index is None else "manifest_s%dof%d.json"%(args.shard_index,args.shard_count)
    atomic_json(args.out_dir/manifest_name,{"engine":"cpp","suite":args.suite,"preset":args.preset,
        "completed":[r["task_id"] for r in results],"failures":failures,"richardson":reconciled})
    return 1 if failures else 0


def resolve_operators(n,preset,extra):
    from cpp_cpu import operators as op
    factory={"standard":op.standard_operators,"higher_order":op.higher_order_operators,
             "extended":op.extended_high_rank_operators,"calibration":op.calibration_operators,
             "onebody_towers":op.onebody_tower_operators}[preset]
    specs=tuple(factory(n,avg_spatial=True))
    specs+=tuple(op.parse_operator_spec(text) for text in extra)
    return specs, [op.operator_spec(spec) for spec in specs]


if __name__ == "__main__":
    raise SystemExit(main())
