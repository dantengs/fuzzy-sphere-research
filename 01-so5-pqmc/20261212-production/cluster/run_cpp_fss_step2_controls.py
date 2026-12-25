"""Frozen fresh Step 2 controls; no reference inputs or source checkpoint copies.

All production arms use independent deterministic task seeds. Only stages of
the same arm share checkpoint accumulators; there is no common-random-number
pairing between arms. Geometry changes never change the initial proposal step.
"""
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

CAMPAIGN = "fss_step2_controls"
THETA_FACTOR = 1.4
AXES = ("baseline", "dt_half", "theta_long", "init_zeros")
BASE_THETA = {(24, .96): 14., (24, 1.15): 11.76,
              (32, .96): 16.16, (32, 1.15): 13.6}


def _seed(task_id):
    return 100000 + int(hashlib.sha256((CAMPAIGN+":v1:"+task_id).encode()).hexdigest()[:12], 16)


def build_control_specs(smoke=False):
    """Return the immutable 16-arm production matrix or four small N=4 arms."""
    specs = []
    grid = [(4, .96, .16)] if smoke else [(n, g, BASE_THETA[n, g])
                                         for n in (24, 32) for g in (.96, 1.15)]
    for n, g, base_theta in grid:
        if smoke:
            arch, constraint, workers, mem, duration = "v3", "epyc7j13", 1, "2G", "00:20:00"
        elif n == 32:
            arch, constraint, workers, mem, duration = "v4", "epyc9755", 256, "240G", "16:00:00"
        elif g == .96:
            arch, constraint, workers, mem, duration = "v4", "xeon8474c|xeon8488c", 96, "160G", "16:00:00"
        else:
            arch, constraint, workers, mem, duration = "v3", "epyc7j13", 128, "160G", "16:00:00"
        # Frozen at the baseline dt, including for the dt_half arm.
        step = min(.95, max(.15, 1.35*n**(-.38)*(0.05/.04)**.25))
        for axis in AXES:
            mode = "zeros" if axis == "init_zeros" else "gaussian"
            tid = ("s2_smoke_N%02d_g%.2f_%s" if smoke else "s2_N%02d_g%.2f_%s") % (n, g, axis)
            dt = .02 if axis == "dt_half" else .04
            requested_theta = THETA_FACTOR*base_theta if axis == "theta_long" else base_theta
            # Python round explicitly uses nearest-even tie breaking. Work
            # from integer baseline slices so the physical half-step matches.
            baseline_slices = int(round(base_theta/.04))
            slices = (2*round(THETA_FACTOR*baseline_slices/2) if axis == "theta_long" else
                      2*baseline_slices if axis == "dt_half" else baseline_slices)
            theta = round(slices*dt, 12) if axis == "theta_long" else base_theta
            if slices % 2 or slices < 2 or g*theta > 25:
                raise ValueError("invalid frozen geometry")
            stages = [2, 4, 6] if smoke else [800, 1600, 2400]
            cfg = {"task_id": tid, "suite": CAMPAIGN+("_smoke" if smoke else ""),
                   "n": n, "g": g, "theta": theta, "slices": slices, "dt": dt,
                   "workers": workers, "chains": 4 if smoke else 256,
                   "sweeps": stages[-1], "warmup": 4 if smoke else 1500,
                   "batch_sweeps": 2 if smoke else 50, "seed": _seed(tid),
                   "method": "pcn", "backend": "banded", "engine": "cpp", "step": step,
                   "propagator": "strang4", "fss_lmax": n-1,
                   "bridge_weight": .25, "bridge_theta0": .9, "auto_tune_step": True,
                   "measure_every": 1, "angular": False, "multipoles": False,
                   "correlator_tau_steps": None, "init_mode": mode}
            geometry = {"baseline_theta": base_theta, "baseline_slices": baseline_slices,
                        "requested_theta": requested_theta, "actual_theta": theta,
                        "theta_ratio": theta/base_theta,
                        "theta_rounding_error": theta-requested_theta,
                        "slice_rounding": "nearest even slices; Python round ties-to-even",
                        "nominal_dt": dt, "effective_dt": theta/slices,
                        "dt_ulp_error": (theta/slices-dt)/math.ulp(dt), "g_theta": g*theta}
            specs.append({"task_id": tid, "axis": axis, "init_mode": mode,
                          "sweep_stages": stages, "arch": arch, "constraint": constraint,
                          "slurm_cpus": workers, "slurm_mem": mem, "slurm_time": duration,
                          "geometry": geometry, "cfg": cfg})
    return specs


def stage_provenance(spec, stage):
    if stage not in spec["sweep_stages"]:
        raise ValueError("unplanned cumulative stage")
    cfg = dict(spec["cfg"], task_id=spec["task_id"]+"_cum%04d" % stage, sweeps=stage)
    sampling = hr.sampling_plan(cfg, "unsharded", 1, None)
    return {"schema": 1, "engine": "cpp", "task": cfg, "operators": [],
            "fingerprint": hr.fingerprint(cfg, []), "sampling": sampling,
            "sampling_fingerprint": hr.sampling_fingerprint(cfg, [], sampling),
            "axis": spec["axis"], "init_mode": spec["init_mode"],
            "step2_parent_task": spec["task_id"], "step2_cumulative_stage": stage,
            "step2_all_stages": list(spec["sweep_stages"])}


def build_control_plan(specs):
    return {"schema": 1, "campaign": CAMPAIGN, "task_count": len(specs),
            "independent_arms": True, "source_checkpoints": None,
            "tasks": [dict(s, fingerprint=hr.fingerprint(s["cfg"], []),
                           stage_configs={str(st): stage_provenance(s, st)["task"] for st in s["sweep_stages"]},
                           stage_fingerprints={str(st): stage_provenance(s, st)["fingerprint"] for st in s["sweep_stages"]})
                      for s in specs]}


def _guard_output(path):
    path = Path(path).resolve()
    historical = ("fss_campaign_20261205", "fss_core_therm_n16_32", "fss_refine_n16_32",
                  "fss_phase_a_g1.15", "fss_phase_a2_g1.15", "tcc_reference",
                  "cpp_cpu", "so5_sphere_qmc")
    if any(any(tag in part.lower() for tag in historical) for part in path.parts):
        raise ValueError("output must be outside historical campaigns/reference paths")
    return path


def _validate_spec(spec):
    frozen = {s["task_id"]: s for s in build_control_specs()+build_control_specs(smoke=True)}
    if spec.get("task_id") not in frozen or spec != frozen[spec["task_id"]]:
        raise ValueError("only an unchanged frozen Step 2 task spec can execute")


def _validate_result(result, prov):
    cfg = prov["task"]
    if result.get("provenance") != prov or result.get("status") != "completed":
        raise ValueError("completed output provenance mismatch")
    for key in ("task_id", "n", "g", "theta", "slices", "warmup", "sweeps", "chains",
                "workers", "seed", "step", "method", "backend", "engine", "propagator",
                "fss_lmax", "bridge_weight", "bridge_theta0", "auto_tune_step", "init_mode"):
        if result.get(key) != cfg[key]:
            raise ValueError("output configuration mismatch: "+key)
    if not math.isfinite(result.get("dt", float("nan"))) or abs(result["dt"]-cfg["dt"]) > math.ulp(cfg["dt"]):
        raise ValueError("output effective dt differs by more than one ULP")
    from cluster.analyze_fss_phase_a import _extract_exact
    wi, _, _, _, width = _extract_exact(result)
    if len(wi) != cfg["chains"] or width != cfg["n"]:
        raise ValueError("output exact chain/spectral shape mismatch")


def run_control_task(spec, out_dir, runner=None):
    """Execute/reuse planned cumulative stages, recording partial failures.

    A task-local lock covers stage JSON and manifest writes. The sampler's
    checkpoint lock additionally protects each cumulative batch. Production
    CLI never injects a runner or changes a config.
    """
    _validate_spec(spec)
    out_dir = _guard_output(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tid = spec["task_id"]
    manifest_path = out_dir/("step2_manifest_"+tid+".json")
    manifest = {"schema": 1, "campaign": CAMPAIGN, "task_id": tid,
                "cfg_fingerprint": hr.fingerprint(spec["cfg"], []), "axis": spec["axis"],
                "init_mode": spec["init_mode"], "completed": [], "completed_stages": [],
                "stage_files": [], "failures": []}
    lock = out_dir/("."+tid+".runner.lock")
    import os
    # A conflicting owner must retain its manifest; do not write on lock failure.
    fd = os.open(str(lock), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    os.close(fd)
    # A foreign manifest is evidence, not a file this campaign may replace.
    if manifest_path.exists():
        try:
            previous = json.loads(manifest_path.read_text(encoding="utf-8"))
            if previous.get("cfg_fingerprint") != manifest["cfg_fingerprint"] or previous.get("task_id") != tid:
                raise ValueError("existing task manifest belongs to a different configuration")
            manifest["prior_failures"] = previous.get("prior_failures", []) + previous.get("failures", [])
        except Exception:
            lock.unlink()
            raise
    stage = None
    try:
        if runner is None:
            from so5_sphere_qmc.parallel import run_parallel
            runner = run_parallel
        for stage in spec["sweep_stages"]:
            prov = stage_provenance(spec, stage)
            cfg = prov["task"]
            path = out_dir/(cfg["task_id"]+".json")
            if path.exists():
                result = hr.load_validated(path, prov["fingerprint"], prov["sampling"])
                _validate_result(result, prov)
            else:
                checkpoint_dir = out_dir/"checkpoints"/tid/"shared_continuous"
                if manifest["completed_stages"]:
                    chunks = min(cfg["workers"], cfg["chains"])
                    if any(not (checkpoint_dir/("chunk_%04d.npz" % i)).is_file() for i in range(chunks)):
                        raise ValueError("missing checkpoint after completed stage; refusing fresh re-warmup")
                kwargs = {k: v for k, v in cfg.items() if k not in ("task_id", "suite", "dt")}
                kwargs.update(checkpoint_dir=str(checkpoint_dir),
                              resume=True, operators=None, progress_label=cfg["task_id"])
                result = runner(**kwargs)
                result.update(task_id=cfg["task_id"], status="completed", provenance=prov)
                # Gaussian metadata stays absent in the legacy sampler API;
                # this new campaign always records its explicit arm identity.
                result.setdefault("init_mode", cfg["init_mode"])
                _validate_result(result, prov)
                hr.atomic_json(path, result)
            manifest["completed_stages"].append(stage)
            manifest["stage_files"].append(path.name)
            hr.atomic_json(manifest_path, manifest)
        manifest["completed"] = [tid]
    except Exception as exc:
        error = str(exc)
        unresolved = any(term in error.lower() for term in ("bare cut", "bare-cut", "unresolved occupied overlap", "no strict banach contraction"))
        manifest["failures"].append({"task_id": tid, "stage": stage,
                                     "exception_class": type(exc).__name__, "error": error,
                                     "status": hr.failure_kind(exc), "unresolved_bare_cut": unresolved})
    finally:
        try:
            hr.atomic_json(manifest_path, manifest)
        finally:
            lock.unlink()
    return manifest


def select_specs(specs, task_ids=None, init_mode=None):
    selected = specs
    if task_ids:
        by_id = {s["task_id"]: s for s in specs}
        if len(task_ids) != len(set(task_ids)) or any(t not in by_id for t in task_ids):
            raise ValueError("unknown or duplicate --task-id")
        selected = [by_id[t] for t in task_ids]
        if init_mode is not None and any(s["init_mode"] != init_mode for s in selected):
            raise ValueError("--init-mode conflicts with explicitly selected task arm")
    if init_mode is not None:
        if init_mode not in ("gaussian", "zeros"):
            raise ValueError("invalid --init-mode")
        selected = [s for s in selected if s["init_mode"] == init_mode]
    if not selected:
        raise ValueError("no selected task")
    return selected


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--task-id", action="append")
    p.add_argument("--list-tasks", action="store_true")
    p.add_argument("--write-plan", type=Path)
    p.add_argument("--out-dir", type=Path)
    p.add_argument("--smoke-only", action="store_true")
    p.add_argument("--init-mode", choices=("gaussian", "zeros"), default=None)
    a = p.parse_args(argv)
    try:
        specs = select_specs(build_control_specs(a.smoke_only), a.task_id, a.init_mode)
        if a.write_plan:
            dest = _guard_output(a.write_plan)
            plan = build_control_plan(specs)
            if dest.exists() and json.loads(dest.read_text(encoding="utf-8")) != plan:
                raise ValueError("refusing to overwrite a different existing plan")
            hr.atomic_json(dest, plan)
        if a.list_tasks:
            for s in specs:
                c = s["cfg"]
                print(";".join(str(v) for v in (s["task_id"], s["axis"], s["init_mode"],
                      s["arch"], s["constraint"], s["slurm_cpus"], s["slurm_mem"], s["slurm_time"],
                      c["n"], c["g"], c["theta"], c["dt"], c["slices"])))
        if a.list_tasks or a.write_plan:
            return 0
        if a.out_dir is None:
            p.error("--out-dir required for execution; no default output or implicit overwrite")
        results = [run_control_task(s, a.out_dir) for s in specs]
        return int(any(r["failures"] for r in results))
    except (OSError, ValueError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
