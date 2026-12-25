"""Self-contained 28-point long-thermalization core-window FSS runner.

Covers N in {16, 20, 24, 32} x g in {0.60, 0.72, 0.82, 0.90, 0.96, 1.04, 1.30}
(designed to combine with the 4 completed thermalized g = 1.15 runs from Phase A/A2
into a full 32-point 4x8 matrix).

Key settings (all strang4, dt = 0.04, pcn, 256 chains, continuous cumulative stages
800/1600/2400 on a shared checkpoint for exact dyadic stationarity diagnostics):
  - Adaptive c_theta(g) keeping g*Theta ~ 15-17 (|A_rel| < 1% safely, far below bare-cut zone):
      0.60 -> 4.80, 0.72 -> 3.80, 0.82 -> 3.40, 0.90 -> 3.10, 0.96 -> 2.85, 1.04 -> 2.40, 1.30 -> 2.40
  - Warmup: 1000 for N in {16, 20}; 1500 for N in {24, 32}
  - Sweeps: 2400 (stages 800, 1600, 2400)
  - Heterogeneous workers: 256 (N=32, epyc9755 v4), 96 (N=24, xeon/epyc v4), 128 (N=16,20, epyc7j13 v3)
"""
from __future__ import annotations

import argparse
import hashlib
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_high_rank_spectrum as hr

CORE_NS = (32, 24, 20, 16)
CORE_GS = (0.60, 0.72, 0.82, 0.90, 0.96, 1.04, 1.30)
C_THETA_MAP = {
    0.60: 4.80,
    0.72: 3.80,
    0.82: 3.40,
    0.90: 3.10,
    0.96: 2.85,
    1.04: 2.40,
    1.30: 2.40,
}
STAGES = [800, 1600, 2400]


def _det_seed(identity: str) -> int:
    return 100000 + int(hashlib.sha256(identity.encode("utf-8")).hexdigest()[:8], 16)


def _default_step(n: int, dt: float) -> float:
    return min(0.95, max(0.15, 1.35 * (n ** (-0.38)) * ((0.05 / dt) ** 0.25)))


def build_core_therm_specs() -> list:
    dt = 0.04
    specs = []
    # Submit heaviest g (largest c_theta) first within each N
    for n in CORE_NS:
        if n == 32:
            arch, constraint, workers, mem, tlim, warmup = (
                "v4", "epyc9755", 256, "200G", "12:00:00", 1500,
            )
        elif n == 24:
            arch, constraint, workers, mem, tlim, warmup = (
                "v4", "xeon8474c|xeon8488c|epyc9755", 96, "120G", "12:00:00", 1500,
            )
        elif n == 20:
            arch, constraint, workers, mem, tlim, warmup = (
                "v3", "epyc7j13", 128, "100G", "08:00:00", 1000,
            )
        else:  # n == 16
            arch, constraint, workers, mem, tlim, warmup = (
                "v3", "epyc7j13", 128, "80G", "06:00:00", 1000,
            )

        for g in CORE_GS:
            ct = C_THETA_MAP[g]
            slices = max(2, 2 * round(ct * math.sqrt(n) / (2.0 * dt)))
            theta = round(slices * dt, 12)
            tid = f"ct_N{n:02d}_g{g:.2f}_strang4_dt0.04"
            cfg = {
                "task_id": tid,
                "suite": "core_therm_n16_32",
                "n": n,
                "g": g,
                "theta": theta,
                "slices": slices,
                "dt": dt,
                "workers": workers,
                "chains": 256,
                "sweeps": STAGES[-1],
                "warmup": warmup,
                "batch_sweeps": 50,
                "seed": _det_seed(f"core_therm_v1:{tid}"),
                "method": "pcn",
                "backend": "banded",
                "engine": "cpp",
                "step": _default_step(n, dt),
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
            specs.append({
                "task_id": tid,
                "arch": arch,
                "constraint": constraint,
                "slurm_cpus": workers,
                "slurm_mem": mem,
                "slurm_time": tlim,
                "c_theta": ct,
                "g_theta": round(g * theta, 4),
                "sweep_stages": list(STAGES),
                "cfg": cfg,
            })
    return specs


def run_staged_core_task(spec: dict, out_dir: Path) -> dict:
    from so5_sphere_qmc.parallel import run_parallel

    stages = [int(s) for s in spec["sweep_stages"]]
    base_cfg = dict(spec["cfg"])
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
            "core_therm_parent_task": tid,
            "core_therm_c_theta": spec["c_theta"],
            "core_therm_cumulative_stage": st,
            "core_therm_all_stages": stages,
        }
        sampling = hr.sampling_plan(st_cfg, "unsharded", 1, None)
        prov["sampling"] = sampling
        prov["sampling_fingerprint"] = hr.sampling_fingerprint(st_cfg, payload, sampling)
        st_path = out_dir / f"{st_id}.json"
        if st_path.exists():
            print(f"[core_therm] reusing validated {st_path.name}", file=sys.stderr, flush=True)
            res = hr.load_validated(st_path, prov["fingerprint"], sampling)
        else:
            kwargs = {
                k: v for k, v in st_cfg.items()
                if k not in ("task_id", "suite", "dt", "operator_preset", "operator_additions")
            }
            kwargs["checkpoint_dir"] = str(shared_ckpt)
            kwargs["resume"] = True
            print(
                f"[core_therm] starting {st_id} (n={st_cfg['n']}, g={st_cfg['g']}, "
                f"theta={st_cfg['theta']}, slices={st_cfg['slices']}, wu={st_cfg['warmup']}, "
                f"sweeps={st}, workers={st_cfg['workers']})",
                file=sys.stderr,
                flush=True,
            )
            res = run_parallel(**kwargs, operators=None, progress_label=st_id)
            res.update(task_id=st_id, status="completed", provenance=prov)
            res.setdefault("dt", st_cfg["dt"])
            hr.atomic_json(st_path, res)
            print(
                f"[core_therm] wrote {st_path.name} (wall_seconds={res.get('wall_seconds')})",
                file=sys.stderr,
                flush=True,
            )
        stage_files.append(st_path.name)
        final_result = res

    final_prov = {
        "fingerprint": hr.fingerprint(base_cfg, payload),
        "task": base_cfg,
        "operators": payload,
        "engine": "cpp",
        "schema": 1,
        "core_therm_c_theta": spec["c_theta"],
        "core_therm_cumulative_stages": stages,
        "core_therm_stage_files": stage_files,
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


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir", type=Path)
    p.add_argument("--only-task", action="append", default=[])
    p.add_argument("--list-tasks", action="store_true")
    p.add_argument("--write-plan", type=Path)
    a = p.parse_args(argv)

    specs = build_core_therm_specs()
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
            "campaign": "core_therm_n16_32",
            "task_count": len(specs),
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
            c = s["cfg"]
            print(
                f"{s['task_id']}\t{s['arch']}\t{s['constraint']}\t{s['slurm_cpus']}\t"
                f"{s['slurm_mem']}\t{s['slurm_time']}\t{c['n']}\t{c['g']:.2f}\t"
                f"{s['c_theta']:.2f}\t{c['slices']}\t{s['g_theta']:.2f}"
            )
    if a.list_tasks or a.write_plan:
        return 0

    if a.out_dir is None:
        p.error("--out-dir is required unless --list-tasks/--write-plan is set")

    completed = []
    failures = []
    for s in specs:
        tid = s["task_id"]
        try:
            res = run_staged_core_task(s, a.out_dir)
            completed.append(res["task_id"])
        except Exception as exc:
            failures.append({
                "task_id": tid,
                "error": str(exc),
                "status": hr.failure_kind(exc),
            })

    tag = "_" + specs[0]["task_id"] if len(specs) == 1 else ""
    hr.atomic_json(
        a.out_dir / f"core_therm_manifest{tag}.json",
        {
            "campaign": "core_therm_n16_32",
            "completed": completed,
            "failures": failures,
            "invocation": sys.argv[1:] if argv is None else argv,
        },
    )
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
