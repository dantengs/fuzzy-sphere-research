"""Deterministic Phase A2 long-thermalization & post-warmup systematics runner.

Keeps frozen C++ libdqcp_cpu.so and core Python modules untouched, and copies
Phase A checkpoints into the Phase A2 directory (never mutating Phase A).

Tasks (all at g = 1.15, strang4, pcn, 256 chains / 256 physical cores on epyc9755):
  1. a2_N48_g1.15_long_therm       : fresh run, warmup=1000, stages=[800,1600,2400,3200]
  2. a2_ctrl2_N32_g1.15_theta2x_cont: copy+resume ctrl2 (Theta=27.20) 800 -> [1600,2400]
  3. a2_ctrl1_N32_g1.15_dt0.02_cont : copy+resume ctrl1 (dt=0.02)     800 -> [1600,2400]
  4. a2_N24_g1.15_long_therm       : fresh run, warmup=1000, stages=[800,1600,2400]
  5. a2_N20_g1.15_long_therm       : fresh run, warmup=1000, stages=[800,1600,2400]
  6. a2_N16_g1.15_long_therm       : fresh run, warmup=1000, stages=[800,1600,2400]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_high_rank_spectrum as hr
from cluster.run_cpp_fss_phase_a import build_phase_a_specs, _default_step, _det_seed

DEFAULT_PHASE_A_DIR = "/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal/campaigns/fss_phase_a_g1.15"


def build_phase_a2_specs(phase_a_dir: str = DEFAULT_PHASE_A_DIR) -> list:
    pa = Path(phase_a_dir)
    pa_by_id = {s["task_id"]: s for s in build_phase_a_specs()}
    g = 1.15

    def make_fresh_cfg(*, task_id: str, n: int, slices: int, warmup: int, sweeps: int) -> dict:
        dt = 0.04
        if slices < 2 or slices % 2 != 0:
            raise ValueError(f"slices must be even >= 2, got {slices}")
        return {
            "task_id": task_id,
            "suite": "phase_a2_long_therm",
            "n": n,
            "g": g,
            "theta": round(slices * dt, 12),
            "slices": slices,
            "dt": dt,
            "workers": 256,
            "chains": 256,
            "sweeps": sweeps,
            "warmup": warmup,
            "batch_sweeps": 50,
            "seed": _det_seed(f"phase_a2_v1:{task_id}"),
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

    def make_cont_spec(*, task_id: str, order: int, src_tid: str, knob: str,
                       slurm_time: str, est_h: float, new_stages: list) -> dict:
        src_cfg = dict(pa_by_id[src_tid]["cfg"])
        src_sampling = hr.sampling_plan(src_cfg, "unsharded", 1, None)
        src_sfp = hr.sampling_fingerprint(src_cfg, [], src_sampling)
        cont_cfg = dict(src_cfg, task_id=task_id, sweeps=new_stages[-1])
        return {
            "task_id": task_id,
            "order": order,
            "fast_group": True,
            "baseline_task_id": pa_by_id[src_tid]["baseline_task_id"],
            "control_knob": knob,
            "slurm_cpus": 256,
            "slurm_mem": "200G",
            "slurm_time": slurm_time,
            "est_wall_hours": est_h,
            "initial_stage": int(src_cfg["sweeps"]),
            "sweep_stages": [int(s) for s in new_stages],
            "seed_from_ckpt": str(pa / "checkpoints" / src_tid / src_sfp),
            "seed_from_json": str(pa / f"{src_tid}.json"),
            "src_task_id": src_tid,
            "cfg": cont_cfg,
        }

    return [
        {
            "task_id": "a2_N48_g1.15_long_therm",
            "order": 1,
            "fast_group": False,
            "baseline_task_id": "N48_g1.15_strang4_dt0.04",
            "control_knob": "N=48 long therm (wu=1000, sw=3200, stages 800/1600/2400/3200)",
            "slurm_cpus": 256,
            "slurm_mem": "200G",
            "slurm_time": "20:00:00",
            "est_wall_hours": 9.1,
            "initial_stage": 0,
            "sweep_stages": [800, 1600, 2400, 3200],
            "seed_from_ckpt": None,
            "seed_from_json": None,
            "src_task_id": None,
            "cfg": make_fresh_cfg(
                task_id="a2_N48_g1.15_long_therm", n=48, slices=416, warmup=1000, sweeps=3200,
            ),
        },
        make_cont_spec(
            task_id="a2_ctrl2_N32_g1.15_theta2x_cont",
            order=2,
            src_tid="ctrl2_N32_g1.15_theta2x",
            knob="resume ctrl2 (Theta=27.20, wu=250) 800 -> 1600 -> 2400",
            slurm_time="08:00:00",
            est_h=1.8,
            new_stages=[1600, 2400],
        ),
        make_cont_spec(
            task_id="a2_ctrl1_N32_g1.15_dt0.02_cont",
            order=3,
            src_tid="ctrl1_N32_g1.15_dt0.02",
            knob="resume ctrl1 (dt=0.02, Theta=13.60, wu=250) 800 -> 1600 -> 2400",
            slurm_time="08:00:00",
            est_h=1.5,
            new_stages=[1600, 2400],
        ),
        {
            "task_id": "a2_N24_g1.15_long_therm",
            "order": 4,
            "fast_group": True,
            "baseline_task_id": "N24_g1.15_strang4_dt0.04",
            "control_knob": "N=24 long therm (wu=1000, sw=2400, stages 800/1600/2400)",
            "slurm_cpus": 256,
            "slurm_mem": "120G",
            "slurm_time": "04:00:00",
            "est_wall_hours": 0.6,
            "initial_stage": 0,
            "sweep_stages": [800, 1600, 2400],
            "seed_from_ckpt": None,
            "seed_from_json": None,
            "src_task_id": None,
            "cfg": make_fresh_cfg(
                task_id="a2_N24_g1.15_long_therm", n=24, slices=294, warmup=1000, sweeps=2400,
            ),
        },
        {
            "task_id": "a2_N20_g1.15_long_therm",
            "order": 5,
            "fast_group": True,
            "baseline_task_id": "N20_g1.15_strang4_dt0.04",
            "control_knob": "N=20 long therm (wu=1000, sw=2400, stages 800/1600/2400)",
            "slurm_cpus": 256,
            "slurm_mem": "100G",
            "slurm_time": "04:00:00",
            "est_wall_hours": 0.4,
            "initial_stage": 0,
            "sweep_stages": [800, 1600, 2400],
            "seed_from_ckpt": None,
            "seed_from_json": None,
            "src_task_id": None,
            "cfg": make_fresh_cfg(
                task_id="a2_N20_g1.15_long_therm", n=20, slices=268, warmup=1000, sweeps=2400,
            ),
        },
        {
            "task_id": "a2_N16_g1.15_long_therm",
            "order": 6,
            "fast_group": True,
            "baseline_task_id": "N16_g1.15_strang4_dt0.04",
            "control_knob": "N=16 long therm (wu=1000, sw=2400, stages 800/1600/2400)",
            "slurm_cpus": 256,
            "slurm_mem": "80G",
            "slurm_time": "04:00:00",
            "est_wall_hours": 0.25,
            "initial_stage": 0,
            "sweep_stages": [800, 1600, 2400],
            "seed_from_ckpt": None,
            "seed_from_json": None,
            "src_task_id": None,
            "cfg": make_fresh_cfg(
                task_id="a2_N16_g1.15_long_therm", n=16, slices=240, warmup=1000, sweeps=2400,
            ),
        },
    ]


def _seed_checkpoint_copy(src_ckpt: Path, dst_ckpt: Path, expected_chunks: int,
                          src_json: Path, dst_init_json: Path) -> None:
    """Copy source checkpoint directory cleanly into dst_ckpt without mutating src_ckpt."""
    marker = dst_ckpt / ".seeded_ok"
    if not marker.exists():
        if not src_ckpt.is_dir():
            raise FileNotFoundError(f"missing source checkpoint dir: {src_ckpt}")
        src_files = sorted(src_ckpt.glob("chunk_*.npz"))
        if len(src_files) != expected_chunks:
            raise RuntimeError(
                f"expected {expected_chunks} chunk_*.npz in {src_ckpt}, found {len(src_files)}"
            )
        dst_ckpt.mkdir(parents=True, exist_ok=True)
        print(
            f"[phase_a2] copying {len(src_files)} checkpoints from {src_ckpt} -> {dst_ckpt} ...",
            file=sys.stderr,
            flush=True,
        )
        for sf in src_files:
            tmp = dst_ckpt / (sf.name + ".copytmp")
            shutil.copy2(sf, tmp)
            tmp.replace(dst_ckpt / sf.name)
        marker.write_text(f"copied_from={src_ckpt}\ncount={len(src_files)}\n", encoding="utf-8")
        print(f"[phase_a2] checkpoint copy complete ({len(src_files)} files).", file=sys.stderr, flush=True)

    if not dst_init_json.exists():
        if not src_json.is_file():
            raise FileNotFoundError(f"missing source JSON: {src_json}")
        tmp_j = dst_init_json.with_suffix(".json.copytmp")
        shutil.copy2(src_json, tmp_j)
        tmp_j.replace(dst_init_json)
        print(f"[phase_a2] copied initial stage JSON -> {dst_init_json.name}", file=sys.stderr, flush=True)


def run_a2_task(spec: dict, out_dir: Path) -> dict:
    from so5_sphere_qmc.parallel import run_parallel

    stages = [int(s) for s in spec["sweep_stages"]]
    init_st = int(spec["initial_stage"])
    if not stages or stages != sorted(set(stages)) or stages[0] <= init_st:
        raise ValueError(f"invalid stages={stages} for initial_stage={init_st}")
    base_cfg = dict(spec["cfg"])
    if stages[-1] != int(base_cfg["sweeps"]):
        raise ValueError(f"final stage {stages[-1]} != sweeps {base_cfg['sweeps']}")
    bs = int(base_cfg["batch_sweeps"])
    for st in stages:
        if st % bs != 0:
            raise ValueError(f"stage {st} not divisible by batch_sweeps={bs}")

    tid = base_cfg["task_id"]
    out_dir.mkdir(parents=True, exist_ok=True)
    shared_ckpt = out_dir / "checkpoints" / tid / "shared_continuous"
    stage_files = []

    if spec["seed_from_ckpt"] is not None:
        init_json = out_dir / f"{tid}_cum{init_st:04d}.json"
        _seed_checkpoint_copy(
            Path(spec["seed_from_ckpt"]),
            shared_ckpt,
            min(int(base_cfg["workers"]), int(base_cfg["chains"])),
            Path(spec["seed_from_json"]),
            init_json,
        )
        stage_files.append(init_json.name)

    all_stages = ([init_st] if init_st > 0 else []) + stages
    payload = []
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
            "phase_a2_parent_task": tid,
            "phase_a2_control_knob": spec["control_knob"],
            "phase_a2_baseline_task": spec["baseline_task_id"],
            "phase_a2_cumulative_stage": st,
            "phase_a2_all_stages": all_stages,
            "phase_a2_seeded_from": spec["src_task_id"],
        }
        sampling = hr.sampling_plan(st_cfg, "unsharded", 1, None)
        prov["sampling"] = sampling
        prov["sampling_fingerprint"] = hr.sampling_fingerprint(st_cfg, payload, sampling)
        st_path = out_dir / f"{st_id}.json"
        if st_path.exists():
            print(f"[phase_a2] reusing validated stage {st_path.name}", file=sys.stderr, flush=True)
            res = hr.load_validated(st_path, prov["fingerprint"], sampling)
        else:
            kwargs = {
                k: v for k, v in st_cfg.items()
                if k not in ("task_id", "suite", "dt", "operator_preset", "operator_additions")
            }
            kwargs["checkpoint_dir"] = str(shared_ckpt)
            kwargs["resume"] = True
            print(
                f"[phase_a2] starting {st_id} (target sweeps={st}, warmup={st_cfg['warmup']}, "
                f"n={st_cfg['n']}, dt={st_cfg['dt']}, theta={st_cfg['theta']}, workers={st_cfg['workers']})",
                file=sys.stderr,
                flush=True,
            )
            res = run_parallel(**kwargs, operators=None, progress_label=st_id)
            res.update(task_id=st_id, status="completed", provenance=prov)
            res.setdefault("dt", st_cfg["dt"])
            hr.atomic_json(st_path, res)
            print(
                f"[phase_a2] wrote {st_path.name} (wall_seconds={res.get('wall_seconds')})",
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
        "phase_a2_control_knob": spec["control_knob"],
        "phase_a2_baseline_task": spec["baseline_task_id"],
        "phase_a2_cumulative_stages": all_stages,
        "phase_a2_stage_files": stage_files,
        "phase_a2_seeded_from": spec["src_task_id"],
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


def run_smoke_copy_resume() -> int:
    """Verify copying a finished checkpoint and resuming preserves source & matches direct run."""
    from so5_sphere_qmc.parallel import run_parallel

    with tempfile.TemporaryDirectory(prefix="phase_a2_smoke_") as tmp:
        root = Path(tmp)
        seed = _det_seed("phase_a2_smoke_v1")
        src_cfg = {
            "task_id": "src_task",
            "suite": "smoke",
            "n": 4,
            "g": 1.15,
            "theta": 0.32,
            "slices": 8,
            "dt": 0.04,
            "workers": 2,
            "chains": 4,
            "sweeps": 4,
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
        src_out = root / "src"
        hr.run_task(src_cfg, None, [], src_out)
        sfp = hr.sampling_fingerprint(src_cfg, [], hr.sampling_plan(src_cfg, "unsharded", 1, None))
        src_ckpt = src_out / "checkpoints" / "src_task" / sfp
        before_hashes = {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(src_ckpt.glob("chunk_*.npz"))
        }

        spec = {
            "task_id": "cont_task",
            "baseline_task_id": "none",
            "control_knob": "smoke_copy_resume",
            "initial_stage": 4,
            "sweep_stages": [8, 12],
            "seed_from_ckpt": str(src_ckpt),
            "seed_from_json": str(src_out / "src_task.json"),
            "src_task_id": "src_task",
            "cfg": dict(src_cfg, task_id="cont_task", sweeps=12),
        }
        cont_res = run_a2_task(spec, root / "dst")

        after_hashes = {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(src_ckpt.glob("chunk_*.npz"))
        }
        if before_hashes != after_hashes:
            raise AssertionError("source checkpoint directory was mutated!")

        dk = {k: v for k, v in src_cfg.items() if k not in ("task_id", "suite", "dt")}
        dk["sweeps"] = 12
        dk["checkpoint_dir"] = str(root / "direct_ckpt")
        dk["resume"] = False
        direct = run_parallel(**dk, operators=None)
        if cont_res["fss_chain_means"]["exact_dyadic"] != direct["fss_chain_means"]["exact_dyadic"]:
            raise AssertionError("copy-resume exact_dyadic mismatch vs direct run!")
        print("SMOKE_A2_OK src_ckpt_immutable=True copy_resume_exact_dyadic_identical=True")
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase-a-dir", default=DEFAULT_PHASE_A_DIR)
    p.add_argument("--out-dir", type=Path)
    p.add_argument("--only-task", action="append", default=[])
    p.add_argument("--list-tasks", action="store_true")
    p.add_argument("--write-plan", type=Path)
    p.add_argument("--smoke", action="store_true")
    a = p.parse_args(argv)

    if a.smoke:
        return run_smoke_copy_resume()

    specs = build_phase_a2_specs(a.phase_a_dir)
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
            "campaign": "phase_a2_long_therm_g1.15",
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
            fg = "fast" if s["fast_group"] else "slow"
            print(f"{s['task_id']}\t{s['slurm_cpus']}\t{s['slurm_mem']}\t{s['slurm_time']}\t{s['est_wall_hours']}\t{fg}")
    if a.list_tasks or a.write_plan:
        return 0

    if a.out_dir is None:
        p.error("--out-dir is required unless --list-tasks/--write-plan/--smoke is set")

    completed = []
    failures = []
    for s in specs:
        tid = s["task_id"]
        try:
            res = run_a2_task(s, a.out_dir)
            completed.append(res["task_id"])
        except Exception as exc:
            failures.append({
                "task_id": tid,
                "error": str(exc),
                "status": hr.failure_kind(exc),
            })

    tag = "_" + specs[0]["task_id"] if len(specs) == 1 else ""
    hr.atomic_json(
        a.out_dir / f"phase_a2_manifest{tag}.json",
        {
            "campaign": "phase_a2_long_therm_g1.15",
            "completed": completed,
            "failures": failures,
            "invocation": sys.argv[1:] if argv is None else argv,
        },
    )
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
