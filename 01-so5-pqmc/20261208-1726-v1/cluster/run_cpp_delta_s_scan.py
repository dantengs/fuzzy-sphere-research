"""Deterministic fixed-g singlet scan; planning is local and reference-free."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_high_rank_spectrum as hr
from cluster import delta_s_design as design

CAMPAIGN = "delta_s_scan_20261207"


def execution_identity(engine):
    """Bind continuation to the reviewed Python implementation/native artifact."""
    files = ("cluster/run_cpp_delta_s_scan.py", "cluster/delta_s_design.py",
             "cluster/delta_s_chain_data.py", "so5_sphere_qmc/parallel.py",
             "so5_sphere_qmc/afqmc.py", "so5_sphere_qmc/banded.py",
             "so5_sphere_qmc/correlators.py", "so5_sphere_qmc/angular.py",
             "cpp_cpu/operators.py", "cpp_cpu/wrapper.py")
    result = {"python_sources_sha256": {p: hr.file_digest(ROOT/p) for p in files},
              "python_version": list(sys.version_info[:3]), "native_sha256": None}
    if engine == "cpp":
        native = ROOT/"cpp_cpu/libdqcp_cpu.so"
        result["native_sha256"] = hr.file_digest(native) if native.is_file() else "missing"
    return result


def guard_output(path):
    path = Path(path).resolve()
    forbidden = ("tcc_reference", "fss_campaign_", "refine_n16_32",
                 "fss_step2_controls", "fss_core_therm", "fss_phase_a",
                 "step1_audit", "cpp_cpu", "so5_sphere_qmc")
    if any(any(tag in part.lower() for tag in forbidden) for part in path.parts):
        raise ValueError("output must be outside frozen campaigns and core directories")
    return path


def operator_payload(spec):
    from cpp_cpu.operators import operator_spec
    if spec["cfg"]["engine"] == "python":
        # Public Python engine has the built-in correlator set, not the DSL.
        return [{"builtin_python_correlators": True, "test_only": True}]
    return [operator_spec(op) for op in design.operators(spec["n"])]


def task_fingerprint(spec):
    return hr.fingerprint(spec["cfg"], operator_payload(spec))


def stage_fingerprint(spec, stage):
    return hr.fingerprint(dict(spec["cfg"], sweeps=stage), operator_payload(spec))


def stages_for(spec, resume_to=None):
    stages = list(spec["sweep_stages"])
    if resume_to is None:
        return stages
    stride = stages[0]
    if isinstance(resume_to, bool) or resume_to < stages[-1] or resume_to % stride:
        raise ValueError("--resume-to must be >= final stage and a multiple of %d" % stride)
    return list(range(stride, resume_to + 1, stride))


def make_plan(specs):
    allocations = [s["resource"] for s in specs]
    finish = {p["pool"]: [p["available_after_hours"]] * p["nodes"] for p in design.POOLS}
    for r in allocations:
        finish[r["pool"]][r["node_slot"]] = max(finish[r["pool"]][r["node_slot"]], r["planned_finish_hours"])
    resources = {"schema": 1, "pools": list(design.POOLS), "allocations": allocations,
        "node_finish_hours": finish, "nominal_makespan_hours": max(max(v) for v in finish.values()),
        "limits": "Frozen full-grid LPT placement; selected subsets retain original worker/seed identity. "
                  "Node slots and release times are estimates, not Slurm reservations."}
    return {"schema": 1, "campaign": CAMPAIGN, "ed_used": False,
            "task_count": len(specs), "tasks": [dict(s, fingerprint=task_fingerprint(s),
                operators=operator_payload(s)) for s in specs],
            "resource_plan": resources,
            "raw_exactness": "Integer dyadic differences of recorded cumulative numerators; "
                "does not undo floating-point rounding during batch accumulation."}


def _checkpoint_progress(directory, cfg):
    import numpy as np
    chunks = min(cfg["workers"], cfg["chains"])
    progress = []
    for i in range(chunks):
        path = directory / ("chunk_%04d.npz" % i)
        if not path.exists():
            progress.append(None)
            continue
        with np.load(str(path), allow_pickle=False) as data:
            meta = json.loads(str(data["meta_json"].item()))
        progress.append(int(meta["done_sweeps"]))
    return progress


def validate_stage(record, spec, stage):
    import numpy as np
    if record.get("schema") != 1 or record.get("task") != spec:
        raise ValueError("stage task identity mismatch")
    if record.get("completed_sweeps") != stage or record.get("fingerprint") != stage_fingerprint(spec, stage):
        raise ValueError("stage fingerprint or sweep count mismatch")
    from cluster.delta_s_chain_data import subtract_cumulative
    data = subtract_cumulative(record["correlator_cumulative"])
    if len(data["chain_ids"]) != spec["cfg"]["chains"]:
        raise ValueError("raw correlator chain count mismatch")
    result = record["result"]
    cfg = spec["cfg"]
    chunks = sorted(record["correlator_cumulative"]["chunks"], key=lambda c: c["meta"]["chunk_id"])
    count = min(cfg["workers"], cfg["chains"])
    children = np.random.SeedSequence(cfg["seed"]).spawn(count)
    if len(chunks) != count:
        raise ValueError("raw chunk layout differs from configured workers")
    identity_keys = ("n", "g", "theta", "slices", "warmup", "step", "method", "backend",
        "engine", "auto_tune_step", "bridge_weight", "bridge_theta0", "angular", "multipoles",
        "correlator_tau_steps", "measure_every", "n_anchors", "min_buffer", "avg_spatial",
        "propagator", "fss_lmax", "anchor_grid_step")
    for i, (chunk, child) in enumerate(zip(chunks, children)):
        meta = chunk["meta"]
        if any(meta.get(k) != cfg.get(k) for k in identity_keys):
            raise ValueError("raw chunk sampling configuration mismatch")
        if (meta["chunk_id"] != i or meta["done_sweeps"] != stage
                or meta["seed_entropy"] != int(child.generate_state(1, dtype=np.uint64)[0])
                or meta["chains"] != cfg["chains"] // count + int(i < cfg["chains"] % count)):
            raise ValueError("raw chunk seed/layout/progress mismatch")
        if cfg["engine"] == "cpp":
            from cpp_cpu.operators import operator_plan_fingerprint
            if meta.get("operator_plan_fingerprint") != operator_plan_fingerprint(
                    design.operators(spec["n"]), n=spec["n"], avg_spatial=True):
                raise ValueError("raw operator plan fingerprint mismatch")
    for key in ("n", "g", "theta", "slices", "warmup", "sweeps", "chains", "seed",
                "engine", "workers", "method", "backend", "propagator", "fss_lmax"):
        expected = stage if key == "sweeps" else cfg[key]
        if result.get(key) != expected:
            raise ValueError("result identity mismatch: " + key)
    if not result.get("fss_chain_means", {}).get("exact_dyadic"):
        raise ValueError("missing exact midpoint chain data")
    from cluster.analyze_fss_phase_a import _extract_exact
    weights, _, _, _, width = _extract_exact(result)
    if len(weights) != cfg["chains"] or width != cfg["fss_lmax"]+1:
        raise ValueError("midpoint exact chain dimensions differ from task")


def run_task(spec, out_dir, resume_to=None, runner=None, exporter=None):
    """Atomic cumulative snapshots, one checkpoint lineage, no repeated warmup."""
    out = guard_output(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    tid, cfg = spec["task_id"], spec["cfg"]
    stages = stages_for(spec, resume_to)
    runtime = execution_identity(cfg["engine"])
    manifest_path = out / ("scan_manifest_" + tid + ".json")
    checkpoint = out / "checkpoints" / tid
    lock = out / ("." + tid + ".runner.lock")
    fd = os.open(str(lock), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    with os.fdopen(fd, "w") as stream:
        stream.write(str(os.getpid()))
    manifest = {"schema": 1, "campaign": CAMPAIGN, "task_id": tid, "task": spec,
                "fingerprint": task_fingerprint(spec), "requested_stages": stages,
                "completed_stages": [], "stage_files": [], "failures": [], "status": "running",
                "execution_identity": runtime}
    previous_hashes = {}
    if manifest_path.exists():
        try:
            previous = json.loads(manifest_path.read_text(encoding="utf-8"))
            if previous.get("fingerprint") != manifest["fingerprint"] or previous.get("task") != spec:
                raise ValueError("foreign manifest; refusing overwrite")
            if previous.get("execution_identity") != manifest["execution_identity"]:
                raise ValueError("continuation source/runtime/native identity changed; refusing mixed lineage")
            manifest["prior_failures"] = previous.get("prior_failures", []) + previous.get("failures", [])
            previous_hashes = {r["path"]: r["sha256"] for r in previous.get("stage_files", [])}
        except Exception:
            lock.unlink()
            raise
    stage = None
    try:
        if runner is None:
            from so5_sphere_qmc.parallel import run_parallel
            runner = run_parallel
        if exporter is None:
            from cluster.delta_s_chain_data import export_checkpoint_correlators
            exporter = export_checkpoint_correlators
        for stage in stages:
            path = out / (tid + "_cum%04d.json" % stage)
            if path.exists():
                if path.name in previous_hashes and hr.file_digest(path) != previous_hashes[path.name]:
                    raise ValueError("existing stage SHA256 differs from saved manifest")
                record = json.loads(path.read_text(encoding="utf-8"))
                validate_stage(record, spec, stage)
            else:
                progress = _checkpoint_progress(checkpoint, cfg)
                last_saved = max(manifest["completed_stages"] or [0])
                if last_saved and any(p is None or p < last_saved for p in progress):
                    raise ValueError("missing/rolled-back checkpoint: refusing repeated warmup")
                if any(p is not None and p > stage for p in progress):
                    raise ValueError("checkpoint passed missing snapshot; cumulative history cannot be reconstructed")
                kwargs = {k: v for k, v in cfg.items() if k not in ("dt", "task_id", "suite")}
                kwargs.update(sweeps=stage, checkpoint_dir=str(checkpoint), resume=True,
                              progress_label=tid + "_cum%04d" % stage)
                if cfg["engine"] == "cpp":
                    kwargs["operators"] = design.operators(spec["n"])
                result = runner(**kwargs)
                raw = exporter(checkpoint)
                record = {"schema": 1, "task": spec, "completed_sweeps": stage,
                          "fingerprint": stage_fingerprint(spec, stage), "result": result,
                          "correlator_cumulative": raw}
                validate_stage(record, spec, stage)
                hr.atomic_json(path, record)
            manifest["completed_stages"].append(stage)
            manifest["stage_files"].append({"path": path.name, "sha256": hr.file_digest(path)})
            hr.atomic_json(manifest_path, manifest)
        manifest["status"] = "completed"
    except Exception as exc:
        message = str(exc)
        manifest["status"] = "failed"
        manifest["failures"].append({"stage": stage, "exception_class": type(exc).__name__,
            "error": message, "failure_kind": hr.failure_kind(exc),
            "unresolved_bare_cut": any(s in message.lower() for s in
                ("bare cut", "bare-cut", "unresolved occupied overlap", "no strict banach contraction"))})
    finally:
        try:
            hr.atomic_json(manifest_path, manifest)
        finally:
            lock.unlink()
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-plan", type=Path)
    parser.add_argument("--list-tasks", action="store_true")
    parser.add_argument("--check-memory", action="store_true")
    parser.add_argument("--task-id", action="append")
    parser.add_argument("--out-dir", type=Path)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--engine", choices=("cpp", "python"), default="cpp")
    parser.add_argument("--resume-to", type=int)
    args = parser.parse_args(argv)
    try:
        if args.engine != "cpp" and not args.smoke:
            raise ValueError("Python engine is restricted to smoke tests")
        specs = copy.deepcopy(design.build_tasks(smoke=args.smoke))
        if args.engine == "python":
            for spec in specs:
                spec["cfg"]["engine"] = "python"
                # The Python path supports its default unit lattice only.
                if spec["cfg"]["anchor_grid_step"] != 1:
                    raise ValueError("Python smoke requires a unit anchor grid")
                spec["cfg"]["anchor_grid_step"] = None
                spec["task_id"] += "_python"
                if "task_id" in spec["cfg"]:
                    spec["cfg"]["task_id"] = spec["task_id"]
        if args.task_id:
            selected = set(args.task_id)
            if len(selected) != len(args.task_id) or selected - {s["task_id"] for s in specs}:
                raise ValueError("unknown or duplicate task ID")
            specs = [s for s in specs if s["task_id"] in selected]
        for spec in specs:
            stages_for(spec, args.resume_to)
        if args.write_plan:
            path = guard_output(args.write_plan)
            plan = make_plan(specs)
            if path.exists() and json.loads(path.read_text(encoding="utf-8")) != plan:
                raise ValueError("refusing to overwrite a different scan plan")
            hr.atomic_json(path, plan)
        if args.list_tasks:
            for s in specs:
                c = s["cfg"]
                print(";".join(str(x) for x in (s["task_id"], s["n"], s["g"], s["arch"],
                    s["constraint"], s["slurm_cpus"], s["slurm_mem"], s["slurm_time"],
                    c["dt"], c["theta"], c["slices"])))
        if args.check_memory:
            print(json.dumps({s["task_id"]: s["resource"] for s in specs}, indent=2))
        if args.write_plan or args.list_tasks or args.check_memory:
            return 0
        if args.out_dir is None:
            raise ValueError("execution requires --out-dir")
        results = [run_task(s, args.out_dir, args.resume_to) for s in specs]
        return 2 if any(r["status"] != "completed" for r in results) else 0
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
