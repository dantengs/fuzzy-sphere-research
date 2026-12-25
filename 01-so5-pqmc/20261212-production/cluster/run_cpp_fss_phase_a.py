"""Deterministic Phase A controlled systematics runner for FSS calibration.

Keeps the frozen C++ backend and Python core completely untouched while running
the five targeted g = 1.15 controls against the fss_production baseline:
  1. ctrl1_N32_g1.15_dt0.02     : dt 0.04 -> 0.02 at fixed Theta = 13.60 (680 slices)
  2. ctrl2_N32_g1.15_theta2x    : Theta 13.60 -> 27.20 (680 slices, c_theta ~ 4.81)
  3. ctrl3_N48_g1.15_theta2x    : Theta 16.64 -> 33.28 (832 slices, c_theta ~ 4.80)
  4. ctrl4_N32_g1.15_long_therm : independent seed, warmup 1000, sweeps 3200 in
                                  continuous cumulative stages (800,1600,2400,3200)
                                  on a shared checkpoint for exact dyadic split stats
  5. ctrl5_N32_g1.15_workers96  : exact baseline config & seed (83838007), workers 256 -> 96
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_high_rank_spectrum as hr

BASELINE_SEED_N32_G115 = 83838007
BASELINE_SEED_N48_G115 = 3371884894


def _det_seed(identity: str) -> int:
    return 100000 + int(hashlib.sha256(identity.encode("utf-8")).hexdigest()[:8], 16)


def _default_step(n: int, dt: float) -> float:
    return min(0.95, max(0.15, 1.35 * (n ** (-0.38)) * ((0.05 / dt) ** 0.25)))


def build_phase_a_specs() -> list:
    g = 1.15
    base_seed_32 = _det_seed(f"fss_v1:32:{g.hex()}:strang4:{(0.04).hex()}")
    base_seed_48 = _det_seed(f"fss_v1:48:{g.hex()}:strang4:{(0.04).hex()}")
    if base_seed_32 != BASELINE_SEED_N32_G115:
        raise AssertionError(f"unexpected N32 baseline seed {base_seed_32} != {BASELINE_SEED_N32_G115}")
    if base_seed_48 != BASELINE_SEED_N48_G115:
        raise AssertionError(f"unexpected N48 baseline seed {base_seed_48} != {BASELINE_SEED_N48_G115}")

    def make_cfg(*, task_id: str, n: int, dt: float, slices: int, workers: int,
                 chains: int, warmup: int, sweeps: int, seed: int,
                 step: float, batch_sweeps: int = 50) -> dict:
        if slices < 2 or slices % 2 != 0:
            raise ValueError(f"slices must be even >= 2, got {slices}")
        theta = round(slices * dt, 12)
        return {
            "task_id": task_id,
            "suite": "phase_a_controls",
            "n": n,
            "g": g,
            "theta": theta,
            "slices": slices,
            "dt": dt,
            "workers": workers,
            "chains": chains,
            "sweeps": sweeps,
            "warmup": warmup,
            "batch_sweeps": batch_sweeps,
            "seed": seed,
            "method": "pcn",
            "backend": "banded",
            "engine": "cpp",
            "step": step,
            "propagator": "strang4",
            "fss_lmax": n - 1,
            "bridge_weight": 0.25,
            "bridge_theta0": 0.9,
            "auto_tune_step": True,
            "measure_every": 1,
            "angular": False,
            "multipoles": False,
            "correlator_tau_steps": None,
        }

    step_32_04 = _default_step(32, 0.04)
    step_32_02 = _default_step(32, 0.02)
    step_48_04 = _default_step(48, 0.04)

    return [
        {
            "task_id": "ctrl3_N48_g1.15_theta2x",
            "order": 3,
            "baseline_task_id": "N48_g1.15_strang4_dt0.04",
            "control_knob": "theta_2x (16.64 -> 33.28, slices 416 -> 832, c_theta ~ 4.8036)",
            "slurm_cpus": 256,
            "slurm_mem": "280G",
            "slurm_time": "14:00:00",
            "est_wall_hours": 4.6,
            "sweep_stages": None,
            "cfg": make_cfg(
                task_id="ctrl3_N48_g1.15_theta2x",
                n=48, dt=0.04, slices=832,
                workers=256, chains=256, warmup=250, sweeps=800,
                seed=_det_seed("phase_a_v1:ctrl3_N48_g1.15_theta2x"),
                step=step_48_04,
            ),
        },
        {
            "task_id": "ctrl4_N32_g1.15_long_therm",
            "order": 4,
            "baseline_task_id": "N32_g1.15_strang4_dt0.04",
            "control_knob": "independent seed, warmup 250 -> 1000, sweeps 800 -> 3200 (stages 800,1600,2400,3200)",
            "slurm_cpus": 256,
            "slurm_mem": "200G",
            "slurm_time": "08:00:00",
            "est_wall_hours": 2.0,
            "sweep_stages": [800, 1600, 2400, 3200],
            "cfg": make_cfg(
                task_id="ctrl4_N32_g1.15_long_therm",
                n=32, dt=0.04, slices=340,
                workers=256, chains=256, warmup=1000, sweeps=3200,
                seed=_det_seed("phase_a_v1:ctrl4_N32_g1.15_long_therm"),
                step=step_32_04,
            ),
        },
        {
            "task_id": "ctrl1_N32_g1.15_dt0.02",
            "order": 1,
            "baseline_task_id": "N32_g1.15_strang4_dt0.04",
            "control_knob": "dt 0.04 -> 0.02 at fixed Theta = 13.60 (slices 340 -> 680)",
            "slurm_cpus": 256,
            "slurm_mem": "200G",
            "slurm_time": "06:00:00",
            "est_wall_hours": 1.0,
            "sweep_stages": None,
            "cfg": make_cfg(
                task_id="ctrl1_N32_g1.15_dt0.02",
                n=32, dt=0.02, slices=680,
                workers=256, chains=256, warmup=250, sweeps=800,
                seed=_det_seed(f"fss_v1:32:{g.hex()}:strang4:{(0.02).hex()}"),
                step=step_32_02,
            ),
        },
        {
            "task_id": "ctrl2_N32_g1.15_theta2x",
            "order": 2,
            "baseline_task_id": "N32_g1.15_strang4_dt0.04",
            "control_knob": "theta_2x (13.60 -> 27.20, slices 340 -> 680, c_theta ~ 4.8083)",
            "slurm_cpus": 256,
            "slurm_mem": "200G",
            "slurm_time": "06:00:00",
            "est_wall_hours": 1.0,
            "sweep_stages": None,
            "cfg": make_cfg(
                task_id="ctrl2_N32_g1.15_theta2x",
                n=32, dt=0.04, slices=680,
                workers=256, chains=256, warmup=250, sweeps=800,
                seed=_det_seed("phase_a_v1:ctrl2_N32_g1.15_theta2x"),
                step=step_32_04,
            ),
        },
        {
            "task_id": "ctrl5_N32_g1.15_workers96",
            "order": 5,
            "baseline_task_id": "N32_g1.15_strang4_dt0.04",
            "control_knob": "workers 256 -> 96 (same epyc9755 arch, same seed 83838007)",
            "slurm_cpus": 96,
            "slurm_mem": "120G",
            "slurm_time": "06:00:00",
            "est_wall_hours": 1.5,
            "sweep_stages": None,
            "cfg": make_cfg(
                task_id="ctrl5_N32_g1.15_workers96",
                n=32, dt=0.04, slices=340,
                workers=96, chains=256, warmup=250, sweeps=800,
                seed=base_seed_32,
                step=step_32_04,
            ),
        },
    ]


def _run_staged_task(spec: dict, out_dir: Path) -> dict:
    from so5_sphere_qmc.parallel import run_parallel

    stages = [int(s) for s in spec["sweep_stages"]]
    if not stages or stages != sorted(set(stages)) or stages[0] < 1:
        raise ValueError(f"invalid sweep_stages: {stages}")
    base_cfg = dict(spec["cfg"])
    if stages[-1] != int(base_cfg["sweeps"]):
        raise ValueError(f"final stage {stages[-1]} != sweeps {base_cfg['sweeps']}")
    batch_sweeps = int(base_cfg["batch_sweeps"])
    for st in stages:
        if st % batch_sweeps != 0:
            raise ValueError(f"stage {st} must be a multiple of batch_sweeps={batch_sweeps}")

    tid = base_cfg["task_id"]
    out_dir.mkdir(parents=True, exist_ok=True)
    shared_ckpt = out_dir / "checkpoints" / tid / "shared_continuous"
    payload = []
    stage_files = []
    final_result = None

    for st in stages:
        st_id = f"{tid}_cum{st:04d}"
        st_cfg = dict(base_cfg, task_id=st_id, sweeps=st)
        prov = {
            "fingerprint": hr.fingerprint(st_cfg, payload),
            "task": st_cfg,
            "operators": payload,
            "engine": "cpp",
            "schema": 1,
            "phase_a_parent_task": tid,
            "phase_a_control_knob": spec["control_knob"],
            "phase_a_baseline_task": spec["baseline_task_id"],
            "phase_a_cumulative_stage": st,
            "phase_a_all_stages": stages,
        }
        sampling = hr.sampling_plan(st_cfg, "unsharded", 1, None)
        prov["sampling"] = sampling
        prov["sampling_fingerprint"] = hr.sampling_fingerprint(st_cfg, payload, sampling)
        st_path = out_dir / f"{st_id}.json"
        if st_path.exists():
            print(f"[phase_a] reusing validated stage {st_path.name}", file=sys.stderr, flush=True)
            res = hr.load_validated(st_path, prov["fingerprint"], sampling)
        else:
            kwargs = {
                k: v for k, v in st_cfg.items()
                if k not in ("task_id", "suite", "dt", "operator_preset", "operator_additions")
            }
            kwargs["checkpoint_dir"] = str(shared_ckpt)
            kwargs["resume"] = True
            print(
                f"[phase_a] starting {st_id} (target sweeps={st}, warmup={st_cfg['warmup']}, "
                f"workers={st_cfg['workers']}, ckpt={shared_ckpt})",
                file=sys.stderr,
                flush=True,
            )
            res = run_parallel(**kwargs, operators=None, progress_label=st_id)
            res.update(task_id=st_id, status="completed", provenance=prov)
            res.setdefault("dt", st_cfg["dt"])
            hr.atomic_json(st_path, res)
            print(
                f"[phase_a] wrote {st_path.name} (wall_seconds={res.get('wall_seconds')})",
                file=sys.stderr,
                flush=True,
            )
        stage_files.append(st_path.name)
        final_result = res

    # Also write the canonical final result under <tid>.json referencing the cumulative stages.
    final_prov = {
        "fingerprint": hr.fingerprint(base_cfg, payload),
        "task": base_cfg,
        "operators": payload,
        "engine": "cpp",
        "schema": 1,
        "phase_a_control_knob": spec["control_knob"],
        "phase_a_baseline_task": spec["baseline_task_id"],
        "phase_a_cumulative_stages": stages,
        "phase_a_stage_files": stage_files,
    }
    final_sampling = hr.sampling_plan(base_cfg, "unsharded", 1, None)
    final_prov["sampling"] = final_sampling
    final_prov["sampling_fingerprint"] = hr.sampling_fingerprint(base_cfg, payload, final_sampling)
    canonical = dict(final_result)
    canonical["task_id"] = tid
    canonical["status"] = "completed"
    canonical["provenance"] = final_prov
    hr.atomic_json(out_dir / f"{tid}.json", canonical)
    return canonical


def run_smoke_test() -> int:
    """Verify staged checkpoint continuation matches straight-through run bit-for-bit."""
    from so5_sphere_qmc.parallel import run_parallel

    with tempfile.TemporaryDirectory(prefix="phase_a_smoke_") as tmp:
        root = Path(tmp)
        seed = _det_seed("phase_a_smoke_v1")
        cfg = {
            "task_id": "smoke_staged",
            "suite": "phase_a_smoke",
            "n": 4,
            "g": 1.15,
            "theta": 0.32,
            "slices": 8,
            "dt": 0.04,
            "workers": 2,
            "chains": 4,
            "sweeps": 8,
            "warmup": 2,
            "batch_sweeps": 2,
            "seed": seed,
            "method": "pcn",
            "backend": "banded",
            "engine": "cpp",
            "step": _default_step(4, 0.04),
            "propagator": "strang4",
            "fss_lmax": 3,
            "bridge_weight": 0.25,
            "bridge_theta0": 0.9,
            "auto_tune_step": True,
            "measure_every": 1,
            "angular": False,
            "multipoles": False,
            "correlator_tau_steps": None,
        }
        spec = {
            "task_id": "smoke_staged",
            "baseline_task_id": "none",
            "control_knob": "smoke",
            "sweep_stages": [4, 8],
            "cfg": cfg,
        }
        staged = _run_staged_task(spec, root / "staged")

        direct_kwargs = {k: v for k, v in cfg.items() if k not in ("task_id", "suite", "dt")}
        direct_kwargs["checkpoint_dir"] = str(root / "direct_ckpt")
        direct_kwargs["resume"] = False
        direct = run_parallel(**direct_kwargs, operators=None)

        ed_s = staged["fss_chain_means"]["exact_dyadic"]
        ed_d = direct["fss_chain_means"]["exact_dyadic"]
        if ed_s != ed_d:
            raise AssertionError("exact_dyadic mismatch between staged resume and straight-through run!")

        # Check exact subtraction between stage 4 and stage 8 gives positive weights and exact sum.
        s4 = json.loads((root / "staged" / "smoke_staged_cum0004.json").read_text(encoding="utf-8"))
        ed4 = s4["fss_chain_means"]["exact_dyadic"]
        we_min = min(ed4["weight_exponent"], ed_s["weight_exponent"])
        w4 = [int(v) << (ed4["weight_exponent"] - we_min) for v in ed4["weight_terms"]]
        w8 = [int(v) << (ed_s["weight_exponent"] - we_min) for v in ed_s["weight_terms"]]
        dw = [b - a for a, b in zip(w4, w8)]
        if any(x <= 0 for x in dw):
            raise AssertionError(f"non-positive incremental weights: {dw}")
        if [a + b for a, b in zip(w4, dw)] != w8:
            raise AssertionError("incremental weights do not sum back to cum8")

        if not math.isclose(staged["energy"], direct["energy"], rel_tol=0.0, abs_tol=1e-14):
            raise AssertionError(f"energy mismatch: {staged['energy']} vs {direct['energy']}")
        print("SMOKE_OK exact_dyadic_identical=True positive_segment_weights=True energy_diff=0")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir", type=Path)
    p.add_argument("--only-task", action="append", default=[])
    p.add_argument("--list-tasks", action="store_true")
    p.add_argument("--write-plan", type=Path)
    p.add_argument("--smoke", action="store_true")
    a = p.parse_args(argv)

    if a.smoke:
        return run_smoke_test()

    specs = build_phase_a_specs()
    by_id = {s["task_id"]: s for s in specs}
    if a.only_task:
        unknown = [t for t in a.only_task if t not in by_id]
        if unknown or len(a.only_task) != len(set(a.only_task)):
            p.error(f"unknown or duplicate --only-task: {a.only_task}")
        specs = [by_id[t] for t in a.only_task]

    if a.write_plan:
        a.write_plan.parent.mkdir(parents=True, exist_ok=True)
        plan = {
            "schema": 1,
            "campaign": "phase_a_systematics_g1.15",
            "tasks": [
                {
                    **{k: v for k, v in s.items() if k != "cfg"},
                    "cfg": s["cfg"],
                    "fingerprint": hr.fingerprint(s["cfg"], []),
                }
                for s in specs
            ],
        }
        hr.atomic_json(a.write_plan, plan)

    if a.list_tasks:
        for s in specs:
            print(f"{s['task_id']}\t{s['slurm_cpus']}\t{s['slurm_mem']}\t{s['slurm_time']}\t{s['est_wall_hours']}")
    if a.list_tasks or a.write_plan:
        return 0

    if a.out_dir is None:
        p.error("--out-dir is required unless --list-tasks/--write-plan/--smoke is set")

    completed = []
    failures = []
    for s in specs:
        tid = s["task_id"]
        try:
            if s["sweep_stages"] is not None:
                res = _run_staged_task(s, a.out_dir)
            else:
                res = hr.run_task(s["cfg"], None, [], a.out_dir)
            completed.append(res["task_id"])
        except Exception as exc:
            failures.append({
                "task_id": tid,
                "error": str(exc),
                "status": hr.failure_kind(exc),
            })

    tag = "_" + specs[0]["task_id"] if len(specs) == 1 else ""
    hr.atomic_json(
        a.out_dir / f"phase_a_manifest{tag}.json",
        {
            "campaign": "phase_a_systematics_g1.15",
            "completed": completed,
            "failures": failures,
            "invocation": sys.argv[1:] if argv is None else argv,
        },
    )
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
