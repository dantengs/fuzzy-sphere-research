"""Frozen-FSS bracket spectroscopy. Planning never reads ED or submits jobs."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from cluster import run_cpp_high_rank_spectrum as hr
from cluster.run_cpp_g_calibration import geometry, validate_geometry, load_campaign_result

SUITES = {
    "bracket_smoke": ([4, 5], "calibration"),
    "bracket_onebody": ([12, 16, 20, 24, 32], "onebody_towers"),
    "bracket_full": ([12, 16, 20, 24], "calibration"),
    "bracket_large": ([16, 24, 32, 48], "onebody_towers"),
}
BRANCHES = ("minus", "center", "plus")


def validate_bracket(values):
    if not isinstance(values, (list, tuple)) or len(values) != 3:
        raise ValueError("gc_bracket must contain exactly three couplings")
    if any(isinstance(x, bool) or not isinstance(x, (float, int)) or not math.isfinite(x) for x in values):
        raise ValueError("gc_bracket must contain finite numbers")
    lo, mid, hi = map(float, values)
    if not 0 < lo < mid < hi <= 4:
        raise ValueError("require 0 < g_minus < g_center < g_plus <= 4")
    return [lo, mid, hi]


def load_frozen_fss(path):
    """Validate the freeze gate before using any coupling from a report."""
    path = Path(path)
    raw = path.read_bytes()
    report = json.loads(raw)
    if not isinstance(report, dict) or report.get("tuning_frozen") is not True or report.get("ed_used") is not False:
        raise ValueError("frozen FSS requires tuning_frozen is True and ed_used is False")
    summary = report.get("summary", {})
    if not isinstance(summary, dict) or summary.get("status") != "ok":
        raise ValueError("frozen FSS summary status must be ok")
    validate_bracket(summary.get("gc_bracket"))
    dg = summary.get("dg")
    if isinstance(dg, bool) or not isinstance(dg, (int, float)) or not math.isfinite(dg) or dg <= 0:
        raise ValueError("frozen FSS dg must be positive and finite")
    return {"path": str(path.resolve()), "sha256": hashlib.sha256(raw).hexdigest(),
            "summary": summary, "tuning_frozen": True, "ed_used": False}


def resolve_source(frozen_fss=None, couplings=None, allow_manual_couplings=False,
                   suite="bracket_onebody", local_test_reason=None):
    if (frozen_fss is None) == (couplings is None):
        raise ValueError("specify exactly one of --frozen-fss or --couplings")
    if frozen_fss is not None:
        if allow_manual_couplings or local_test_reason:
            raise ValueError("manual flags cannot accompany --frozen-fss")
        return load_frozen_fss(frozen_fss)
    if not allow_manual_couplings:
        raise ValueError("manual couplings require --allow-manual-couplings")
    if suite != "bracket_smoke" and not (local_test_reason and local_test_reason.strip()):
        raise ValueError("manual production-sized plans require --local-test-reason justification")
    gs = validate_bracket(couplings)
    summary = {"status": "ok", "gc_bracket": gs, "gc": gs[1],
               "dg": max(gs[1]-gs[0], gs[2]-gs[1]), "gc_stat": None}
    return {"path": None, "sha256": hr.fingerprint(summary, []), "summary": summary,
            "manual_local_test": True, "local_test_reason": local_test_reason or "bracket_smoke",
            "tuning_frozen": True, "ed_used": False}


def build_suite(suite="bracket_onebody", couplings=None, workers=1, chains=8,
                sweeps=None, warmup=None, batch_sweeps=50, sizes=None, preset=None,
                c_theta=None, dt=.04, dual_dt=False, dual_dt_n=(), n_anchors=None,
                fss_lmax=None, source_digest="", frozen_fss_source=None):
    if suite not in SUITES:
        raise ValueError("unknown suite")
    gs = validate_bracket(couplings)
    ns = list(SUITES[suite][0] if sizes is None else sizes)
    if not ns or len(set(ns)) != len(ns) or any(type(n) is not int or n < 3 for n in ns):
        raise ValueError("sizes must be distinct integers >=3")
    ns.sort()
    preset = preset or SUITES[suite][1]
    if preset not in ("calibration", "onebody_towers"):
        raise ValueError("unsupported operator preset")
    anchors = (2 if suite == "bracket_smoke" else 8) if n_anchors is None else n_anchors
    sweeps = (4 if suite == "bracket_smoke" else 800) if sweeps is None else sweeps
    warmup = (2 if suite == "bracket_smoke" else 250) if warmup is None else warmup
    for key, val, minimum in (("workers", workers, 1), ("chains", chains, 2),
            ("sweeps", sweeps, 1), ("warmup", warmup, 0), ("batch_sweeps", batch_sweeps, 1),
            ("n_anchors", anchors, 1)):
        if type(val) is not int or val < minimum:
            raise ValueError(key + " out of range")
    projection_factor = 2.6 if c_theta is None else c_theta
    if not math.isfinite(dt) or dt <= 0 or not math.isfinite(projection_factor) or projection_factor <= 0:
        raise ValueError("dt and c_theta must be positive finite values")
    if anchors % 2:
        raise ValueError("n_anchors must be even for the fixed 0.04 reflection-symmetric grid")
    stride = round(.04 / dt)
    if stride < 1 or not math.isclose(stride*dt, .04, abs_tol=1e-12):
        raise ValueError("dt must divide the common physical lag stride 0.04")
    if fss_lmax is not None and (type(fss_lmax) is not int or fss_lmax < 1):
        raise ValueError("fss_lmax must be >=1")
    if set(dual_dt_n)-set(ns):
        raise ValueError("dual-dt-n must belong to selected sizes")
    tasks = []
    for n in ns:
        slices = 2*round((.64 if suite == "bracket_smoke" and c_theta is None else projection_factor*math.sqrt(n))/(2*dt))
        if slices % stride:
            raise ValueError("rounded projection depth does not lie on common 0.04 anchor grid")
        theta = slices*dt
        buffer, lags, _ = geometry(n, theta, dt, anchors, min_target_tau=0.)
        buffer = min(buffer, ((slices-max(lags))//(2*stride)-anchors//2)*stride)
        if buffer < 0:
            raise ValueError("infeasible common-grid anchor span")
        for branch, g in zip(BRANCHES, gs):
            for factor in ([1, 2] if (n in dual_dt_n if dual_dt_n else dual_dt) else [1]):
                mesh = dt/factor
                identity = {"suite": suite, "n": n, "branch": branch, "g": g,
                            "dt": mesh, "theta": theta, "preset": preset, "source": source_digest,
                            "n_anchors": anchors, "fss_lmax": fss_lmax}
                digest = hr.fingerprint(identity, [])
                tid = f"N{n:02d}_{branch}_g{g:.8g}_strang4_dt{mesh:.6g}_{digest[:16]}"
                cfg = dict(task_id=tid, suite=suite, n=n, g=g, theta=theta,
                    slices=slices*factor, dt=mesh, min_buffer=buffer*factor,
                    correlator_tau_steps=[x*factor for x in lags], workers=workers, chains=chains,
                    warmup=warmup, sweeps=sweeps, batch_sweeps=batch_sweeps,
                    seed=int(digest[:12], 16), method="pcn", backend="banded", engine="cpp",
                    step=min(.95,max(.15,1.35*n**(-.38)*(.05/mesh)**.25)),
                    bridge_weight=.25, bridge_theta0=.9, auto_tune_step=True,
                    measure_every=1, n_anchors=anchors, anchor_grid_step=stride*factor, avg_spatial=True,
                    angular=False, multipoles=False, propagator="strang4",
                    fss_lmax=n-1 if fss_lmax is None else min(fss_lmax, n-1),
                    branch=branch, frozen_fss_source=frozen_fss_source,
                    operator_preset=preset, operator_additions=[])
                validate_geometry(cfg)
                tasks.append(cfg)
    if len({t["task_id"] for t in tasks}) != len(tasks):
        raise ValueError("task identity collision")
    if len({t["seed"] for t in tasks}) != len(tasks):
        raise ValueError("task seed collision")
    return tasks


def compare_ed(frozen, paths):
    if not isinstance(frozen, dict) or frozen.get("tuning_frozen") is not True or frozen.get("ed_used") is not False:
        raise ValueError("ED comparison requires tuning_frozen is True and ed_used is False")
    references = []; entries = []
    for path in paths:
        raw = Path(path).read_bytes()
        data = json.loads(raw)
        references.append({"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "data": data})
        entries.extend(hr.ed_entries(data))
    comparisons = []
    for point in frozen.get("per_point", []):
        row = {"n": point.get("n"), "g": point.get("g"), "branch": point.get("branch")}
        for normalization in ("delta_J2", "free_r"):
            match = hr.compare_ed(point.get("gaps", {}), point.get(normalization, {}),
                                  entries, point.get("n"), point.get("g"))
            if match.get("status") == "matched" and not match.get("channels"):
                match["status"] = "no_matching_spectrum"
            row[normalization] = match
        comparisons.append(row)
    matched = any(row[norm].get("status") == "matched" for row in comparisons for norm in ("delta_J2", "free_r"))
    return {"tuning_frozen": True, "tuning_modified": False, "blind_report": frozen,
            "references": references, "comparisons": comparisons,
            "status": "matched" if matched else "no_matching_spectrum",
            "policy": "post-freeze only; unique exact N,g; gaps to gaps and dimensions to dimensions"}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--suite", choices=sorted(SUITES), default="bracket_onebody")
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--frozen-fss", type=Path)
    p.add_argument("--couplings", nargs=3, type=float)
    p.add_argument("--allow-manual-couplings", action="store_true")
    p.add_argument("--local-test-reason")
    p.add_argument("--sizes", nargs="+", type=int)
    p.add_argument("--preset", choices=("calibration", "onebody_towers"))
    for name, default in (("workers", 1), ("chains", 8), ("sweeps", None), ("warmup", None),
            ("batch-sweeps", 50), ("n-anchors", None), ("shard-count", 1), ("shard-index", None), ("fss-lmax", None)):
        p.add_argument("--"+name, type=int, default=default)
    p.add_argument("--c-theta", type=float, help="Theta/sqrt(N); default 2.6 (smoke: fixed Theta=.64)")
    p.add_argument("--dt", type=float, default=.04)
    p.add_argument("--dual-dt", action="store_true")
    p.add_argument("--dual-dt-n", nargs="+", type=int, default=[])
    p.add_argument("--only-task", action="append", default=[])
    p.add_argument("--only-n", type=int, action="append", default=[])
    p.add_argument("--only-branch", choices=BRANCHES, action="append", default=[])
    for name in ("list-tasks", "merge-shards", "analyze"):
        p.add_argument("--"+name, action="store_true")
    p.add_argument("--write-plan", type=Path)
    p.add_argument("--anisotropy-threshold", type=float, default=.01)
    p.add_argument("--ed-reference", type=Path, action="append", default=[])
    p.add_argument("--frozen-spectroscopy", "--frozen-spec", dest="frozen_spec", type=Path)
    a = p.parse_args(argv)
    try:
        source = resolve_source(a.frozen_fss, a.couplings, a.allow_manual_couplings, a.suite, a.local_test_reason)
        tasks = build_suite(a.suite, source["summary"]["gc_bracket"], a.workers, a.chains,
            a.sweeps, a.warmup, a.batch_sweeps, a.sizes, a.preset, a.c_theta, a.dt,
            a.dual_dt, a.dual_dt_n, a.n_anchors, a.fss_lmax, source["sha256"], source)
        if set(a.only_task)-{t["task_id"] for t in tasks} or len(set(a.only_task)) != len(a.only_task):
            raise ValueError("unknown or duplicate task")
        if set(a.only_n)-{t["n"] for t in tasks}:
            raise ValueError("unknown only-n")
        tasks = [t for t in tasks if (not a.only_task or t["task_id"] in a.only_task)
            and (not a.only_n or t["n"] in a.only_n)
            and (not a.only_branch or t["task_id"].split("_")[1] in a.only_branch)]
        if not tasks:
            raise ValueError("empty task selection")
        if a.shard_count < 1 or a.chains//a.shard_count < 2:
            raise ValueError("need at least two chains per shard")
        streams = [t["seed"]+1000003*i for t in tasks for i in range(a.shard_count)]
        if len(set(streams)) != len(streams):
            raise ValueError("task/shard random stream collision")
        if a.shard_index is not None and (not 0 <= a.shard_index < a.shard_count or a.merge_shards or a.analyze):
            raise ValueError("invalid shard index or conflicting mode")
        if a.shard_count > 1 and a.shard_index is None and not (a.merge_shards or a.analyze or a.list_tasks or a.write_plan or a.ed_reference):
            raise ValueError("specify --shard-index or --merge-shards")
        if not math.isfinite(a.anisotropy_threshold) or a.anisotropy_threshold <= 0:
            raise ValueError("anisotropy threshold must be finite positive")
        if a.ed_reference and not a.frozen_spec:
            raise ValueError("--ed-reference requires --frozen-spectroscopy")
    except ValueError as exc:
        p.error(str(exc))
    # This explicit mode reads no references until the serialized freeze passes.
    if a.ed_reference:
        frozen = json.loads(a.frozen_spec.read_text(encoding="utf-8"))
        hr.atomic_json(a.out_dir/"bracket_ed_comparison.json", compare_ed(frozen, a.ed_reference))
        return 0
    specs, payloads = {}, {}
    for t in tasks:
        specs[t["task_id"]], payloads[t["task_id"]] = hr.resolve_operators(t["n"], t["operator_preset"], [])
    invocation = list(sys.argv[1:] if argv is None else argv)
    if a.write_plan:
        # Preserve every campaign argument while dropping execution-only switches.
        remove = {"--write-plan": 1, "--list-tasks": 0, "--analyze": 0, "--merge-shards": 0,
                  "--shard-index": 1, "--only-task": 1, "--workers": 1}
        common = []; i = 0
        while i < len(invocation):
            token = invocation[i]; key = token.split("=", 1)[0]
            if key in remove:
                i += 1 + (remove[key] if "=" not in token else 0)
            else:
                common.append(token); i += 1
        # Templates supply allocation-sized workers only for ad hoc calls. A plan
        # always pins the parsed value, including the CLI default of one worker.
        common.extend(("--workers", str(a.workers)))
        mode = "shard" if a.shard_count > 1 else "unsharded"
        hr.atomic_json(a.write_plan, {"schema": 1, "frozen_fss_source": source,
            "sampled_table": [{"task": t, "operators": payloads[t["task_id"]],
                "fingerprint": hr.fingerprint(t, payloads[t["task_id"]]), "geometry": validate_geometry(t),
                "sampling": [hr.sampling_plan(t, mode, a.shard_count, i if mode == "shard" else None)
                             for i in range(a.shard_count)]} for t in tasks],
            "production_commands": [["sbatch", "cluster/epyc9755_bracket_spec.sbatch", *common,
                "--only-task", t["task_id"], *(["--shard-index", str(i)] if a.shard_count > 1 else [])]
                for t in tasks for i in range(a.shard_count)],
            "analysis_command": ["sbatch", "--dependency=afterok:<all-production-job-ids>",
                "cluster/analyze_bracket_spec.sbatch", *common,
                *[item for tid in a.only_task for item in ("--only-task", tid)],
                *(["--merge-shards"] if a.shard_count > 1 else []), "--analyze"]})
    if a.list_tasks:
        for t in tasks:
            print(t["task_id"])
    if a.list_tasks or a.write_plan:
        return 0
    results = []; failures = []
    for t in tasks:
        tid = t["task_id"]
        try:
            if a.merge_shards:
                r = hr.merge_task(t, specs[tid], payloads[tid], a.out_dir, a.shard_count)
            elif a.analyze:
                r = load_campaign_result(t, payloads[tid], a.out_dir/(tid+".json"), a.shard_count)
            else:
                r = hr.run_task(t, specs[tid], payloads[tid], a.out_dir, a.shard_index, a.shard_count)
            branch = tid.split("_")[1]
            r.update(n=t["n"], g=t["g"], branch=branch)
            results.append(r)
        except Exception as exc:
            failures.append({"task_id": tid, "error": str(exc), "status": hr.failure_kind(exc)})
        if not (a.analyze or a.merge_shards):
            # Every production task/shard owns its own manifest; no shared writer races.
            tag = f"_s{a.shard_index}of{a.shard_count}" if a.shard_index is not None else ""
            hr.atomic_json(a.out_dir/("bracket_manifest_"+tid+tag+".json"), {
                "frozen_fss_source": source, "task": t, "fingerprint": hr.fingerprint(t, payloads[tid]),
                "completed": tid in {r["task_id"] for r in results},
                "failures": [f for f in failures if f["task_id"] == tid], "invocation": invocation})
    if a.analyze and not failures:
        from cluster.bracket_spectroscopy_analysis import analyze_spectroscopy
        groups = {}
        for r in results:
            t = r["provenance"]["task"]
            groups.setdefault((t["propagator"], t["dt"]), []).append(r)
        for (prop, dt), rows in groups.items():
            report = analyze_spectroscopy(rows, source, anisotropy_threshold=a.anisotropy_threshold)
            hr.atomic_json(a.out_dir/f"bracket_spectroscopy_frozen_{prop}_dt{dt:.6g}.json", report)
    for mode, enabled in (("analysis", a.analyze), ("merge", a.merge_shards)):
        if enabled:
            hr.atomic_json(a.out_dir/("bracket_"+mode+"_manifest.json"), {
                "schema": 1, "frozen_fss_source": source, "invocation": invocation,
                "tasks": [{"task_id": t["task_id"],
                           "fingerprint": hr.fingerprint(t, payloads[t["task_id"]])} for t in tasks],
                "completed": [r["task_id"] for r in results], "failures": failures})
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
