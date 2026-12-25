"""Self-contained 55-job focused N <= 32 FSS refinement runner (zero N = 48 jobs).

Builds a complete 5 x 11 long-thermalized matrix:
  N in {16, 20, 24, 28, 32}
  g in {0.60, 0.72, 0.82, 0.90, 0.96, 1.04, 1.15, 1.30, 1.45, 1.70, 2.00}

Three components (all strang4, dt = 0.04, pcn, 256 chains, exact dyadic stages):
  1. 32 continuations (N in {16,20,24,32} x g in [0.60, 1.30]):
     Copies existing live checkpoints (never mutating source directories!) and
     resumes to sweeps = 4800 (stages 3200, 4000, 4800; ctrl4 resumes 3200 -> 4000, 4800).
     Doubles production sweeps to 4800 (1.23M sweeps/point) with zero wasted warmup.
  2. 11 fresh intermediate-size N = 28 runs (g in [0.60, 2.00]):
     warmup = 1500, sweeps = 2400 (stages 800, 1600, 2400), 256c epyc9755 (v4).
  3. 12 fresh disordered-wing runs (N in {16,20,24,32} x g in {1.45, 1.70, 2.00}):
     warmup = 1000 (N=16,20) / 1500 (N=24,32), sweeps = 2400 (stages 800, 1600, 2400).
     Uses c_theta = {1.45: 2.40, 1.70: 2.05, 2.00: 1.75} keeping g*Theta <= 19.84
     (|A_rel| << 1%, far below bare-cut danger zone > 30).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_high_rank_spectrum as hr

CORE_GS = (0.60, 0.72, 0.82, 0.90, 0.96, 1.04, 1.15, 1.30)
HIGH_GS = (1.45, 1.70, 2.00)
ALL_GS = CORE_GS + HIGH_GS
C_THETA_MAP = {
    0.60: 4.80,
    0.72: 3.80,
    0.82: 3.40,
    0.90: 3.10,
    0.96: 2.85,
    1.04: 2.40,
    1.15: 2.40,
    1.30: 2.40,
    1.45: 2.40,
    1.70: 2.05,
    2.00: 1.75,
}
DEFAULT_CAMPAIGNS_ROOT = "/nfs/work/researcher/DQCP_PQMC_20261205_fss_cal/campaigns"


def _det_seed(identity: str) -> int:
    return 100000 + int(hashlib.sha256(identity.encode("utf-8")).hexdigest()[:8], 16)


def _default_step(n: int, dt: float) -> float:
    return min(0.95, max(0.15, 1.35 * (n ** (-0.38)) * ((0.05 / dt) ** 0.25)))


def _slices_for(n: int, c_theta: float, dt: float = 0.04) -> int:
    return max(2, 2 * round(c_theta * math.sqrt(n) / (2.0 * dt)))


def _make_cfg(*, task_id: str, suite: str, n: int, g: float, slices: int,
              workers: int, warmup: int, sweeps: int, seed: int) -> dict:
    dt = 0.04
    return {
        "task_id": task_id,
        "suite": suite,
        "n": n,
        "g": g,
        "theta": round(slices * dt, 12),
        "slices": slices,
        "dt": dt,
        "workers": workers,
        "chains": 256,
        "sweeps": sweeps,
        "warmup": warmup,
        "batch_sweeps": 50,
        "seed": seed,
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


def build_refine_specs(campaigns_root: str = DEFAULT_CAMPAIGNS_ROOT) -> list:
    cr = Path(campaigns_root)
    core_dir = cr / "fss_core_therm_n16_32"
    pa_dir = cr / "fss_phase_a_g1.15"
    pa2_dir = cr / "fss_phase_a2_g1.15"

    specs = []

    def add_cont(n: int, g: float):
        ct = C_THETA_MAP[g]
        slices = _slices_for(n, ct)
        tid = f"rf_N{n:02d}_g{g:.2f}_strang4_dt0.04"
        if abs(g - 1.15) < 1e-9:
            # Phase A / A2 g=1.15 runs all used workers=256 and warmup=1000 -> run on epyc9755
            arch, constraint, workers, warmup = "v4", "epyc9755", 256, 1000
            mem = "200G" if n == 32 else ("120G" if n == 24 else ("100G" if n == 20 else "80G"))
            tlim = "08:00:00" if n == 32 else "04:00:00"
            if n == 32:
                src_tid = "ctrl4_N32_g1.15_long_therm"
                src_dir = pa_dir
                seed = _det_seed("phase_a_v1:ctrl4_N32_g1.15_long_therm")
                prior_stages = [800, 1600, 2400, 3200]
                new_stages = [4000, 4800]
            else:
                src_tid = f"a2_N{n}_g1.15_long_therm"
                src_dir = pa2_dir
                seed = _det_seed(f"phase_a2_v1:{src_tid}")
                prior_stages = [800, 1600, 2400]
                new_stages = [3200, 4000, 4800]
        else:
            src_tid = f"ct_N{n:02d}_g{g:.2f}_strang4_dt0.04"
            src_dir = core_dir
            seed = _det_seed(f"core_therm_v1:{src_tid}")
            prior_stages = [800, 1600, 2400]
            new_stages = [3200, 4000, 4800]
            if n == 32:
                arch, constraint, workers, mem, tlim, warmup = "v4", "epyc9755", 256, "200G", "12:00:00", 1500
            elif n == 24:
                arch, constraint, workers, mem, tlim, warmup = "v4", "xeon8474c|xeon8488c|epyc9755", 96, "120G", "12:00:00", 1500
            elif n == 20:
                arch, constraint, workers, mem, tlim, warmup = "v3", "epyc7j13", 128, "100G", "08:00:00", 1000
            else:
                arch, constraint, workers, mem, tlim, warmup = "v3", "epyc7j13", 128, "80G", "06:00:00", 1000

        cfg = _make_cfg(
            task_id=tid, suite="refine_n16_32_cont", n=n, g=g, slices=slices,
            workers=workers, warmup=warmup, sweeps=new_stages[-1], seed=seed,
        )
        specs.append({
            "task_id": tid,
            "kind": "cont",
            "arch": arch,
            "constraint": constraint,
            "slurm_cpus": workers,
            "slurm_mem": mem,
            "slurm_time": tlim,
            "c_theta": ct,
            "g_theta": round(g * cfg["theta"], 4),
            "prior_stages": prior_stages,
            "sweep_stages": new_stages,
            "src_dir": str(src_dir),
            "src_tid": src_tid,
            "src_ckpt": str(src_dir / "checkpoints" / src_tid / "shared_continuous"),
            "cfg": cfg,
        })

    def add_fresh(n: int, g: float):
        ct = C_THETA_MAP[g]
        slices = _slices_for(n, ct)
        tid = f"rf_N{n:02d}_g{g:.2f}_strang4_dt0.04"
        if n == 32:
            arch, constraint, workers, mem, tlim, warmup = "v4", "epyc9755", 256, "200G", "12:00:00", 1500
        elif n == 28:
            arch, constraint, workers, mem, tlim, warmup = "v4", "epyc9755", 256, "180G", "12:00:00", 1500
        elif n == 24:
            arch, constraint, workers, mem, tlim, warmup = "v4", "xeon8474c|xeon8488c|epyc9755", 96, "120G", "12:00:00", 1500
        elif n == 20:
            arch, constraint, workers, mem, tlim, warmup = "v3", "epyc7j13", 128, "100G", "08:00:00", 1000
        else:
            arch, constraint, workers, mem, tlim, warmup = "v3", "epyc7j13", 128, "80G", "06:00:00", 1000

        cfg = _make_cfg(
            task_id=tid, suite="refine_n16_32_fresh", n=n, g=g, slices=slices,
            workers=workers, warmup=warmup, sweeps=2400,
            seed=_det_seed(f"refine_v1:{tid}"),
        )
        specs.append({
            "task_id": tid,
            "kind": "fresh",
            "arch": arch,
            "constraint": constraint,
            "slurm_cpus": workers,
            "slurm_mem": mem,
            "slurm_time": tlim,
            "c_theta": ct,
            "g_theta": round(g * cfg["theta"], 4),
            "prior_stages": [],
            "sweep_stages": [800, 1600, 2400],
            "src_dir": None,
            "src_tid": None,
            "src_ckpt": None,
            "cfg": cfg,
        })

    # Ordering: heaviest jobs first within each node pool to minimize makespan
    # Pool A (epyc9755, 256c, v4): N=32 cont -> N=32 high-g -> N=28 fresh -> N=24/20/16 g=1.15 cont
    for g in CORE_GS:
        add_cont(32, g)
    for g in HIGH_GS:
        add_fresh(32, g)
    for g in ALL_GS:
        add_fresh(28, g)
    for n in (24, 20, 16):
        add_cont(n, 1.15)

    # Pool B (xeon84xx | epyc9755, 96c, v4): N=24 cont (g != 1.15) -> N=24 high-g
    for g in CORE_GS:
        if abs(g - 1.15) > 1e-9:
            add_cont(24, g)
    for g in HIGH_GS:
        add_fresh(24, g)

    # Pool C (epyc7j13, 128c, v3): N=20 cont -> N=20 high-g -> N=16 cont -> N=16 high-g
    for n in (20, 16):
        for g in CORE_GS:
            if abs(g - 1.15) > 1e-9:
                add_cont(n, g)
        for g in HIGH_GS:
            add_fresh(n, g)

    return specs


def verify_source_checkpoints(specs: list) -> int:
    """Validate every continuation source checkpoint dir, file count, and chunk_0000 metadata."""
    n_checked = 0
    errors = []
    for s in specs:
        if s["kind"] != "cont":
            continue
        cfg = s["cfg"]
        src_ckpt = Path(s["src_ckpt"])
        src_dir = Path(s["src_dir"])
        src_tid = s["src_tid"]
        exp_chunks = min(cfg["workers"], cfg["chains"])
        if not src_ckpt.is_dir():
            errors.append(f"{s['task_id']}: missing dir {src_ckpt}")
            continue
        files = sorted(src_ckpt.glob("chunk_*.npz"))
        if len(files) != exp_chunks:
            errors.append(f"{s['task_id']}: expected {exp_chunks} npz, got {len(files)}")
            continue
        z = np.load(files[0], allow_pickle=False)
        meta = json.loads(str(z["meta_json"].item()))
        c0_seed = int(np.random.SeedSequence(cfg["seed"]).spawn(exp_chunks)[0].generate_state(1, dtype=np.uint64)[0])
        checks = [
            ("n", meta.get("n") == cfg["n"]),
            ("slices", meta.get("slices") == cfg["slices"]),
            ("warmup", meta.get("warmup") == cfg["warmup"]),
            ("done_sweeps", meta.get("done_sweeps") == s["prior_stages"][-1]),
            ("seed_entropy", meta.get("seed_entropy") == c0_seed),
            ("g", math.isclose(float(meta.get("g", -1)), cfg["g"], rel_tol=1e-12)),
            ("theta", math.isclose(float(meta.get("theta", -1)), cfg["theta"], rel_tol=1e-12)),
            ("step", math.isclose(float(meta.get("step", -1)), cfg["step"], rel_tol=1e-12)),
        ]
        bad = [k for k, ok in checks if not ok]
        if bad:
            errors.append(f"{s['task_id']}: chunk_0000 mismatch on {bad}")
            continue
        for pst in s["prior_stages"]:
            jp = src_dir / f"{src_tid}_cum{pst:04d}.json"
            if not jp.is_file():
                errors.append(f"{s['task_id']}: missing prior JSON {jp}")
                break
        n_checked += 1
    if errors:
        for e in errors:
            print("ERROR:", e, file=sys.stderr)
        return 1
    print(f"VERIFY_CKPTS_OK checked={n_checked}/32 all_metadata_exact=True")
    return 0


def _seed_copy_prior(spec: dict, out_dir: Path, dst_ckpt: Path) -> list:
    cfg = spec["cfg"]
    tid = cfg["task_id"]
    src_ckpt = Path(spec["src_ckpt"])
    src_dir = Path(spec["src_dir"])
    src_tid = spec["src_tid"]
    exp_chunks = min(int(cfg["workers"]), int(cfg["chains"]))

    marker = dst_ckpt / ".seeded_ok"
    if not marker.exists():
        src_files = sorted(src_ckpt.glob("chunk_*.npz"))
        if len(src_files) != exp_chunks:
            raise RuntimeError(f"expected {exp_chunks} chunk_*.npz in {src_ckpt}, found {len(src_files)}")
        dst_ckpt.mkdir(parents=True, exist_ok=True)
        print(f"[refine] copying {len(src_files)} ckpt files from {src_ckpt} ...", file=sys.stderr, flush=True)
        for sf in src_files:
            tmp = dst_ckpt / (sf.name + ".copytmp")
            shutil.copy2(sf, tmp)
            tmp.replace(dst_ckpt / sf.name)
        marker.write_text(f"copied_from={src_ckpt}\ncount={len(src_files)}\n", encoding="utf-8")
        print(f"[refine] ckpt copy done ({len(src_files)} files).", file=sys.stderr, flush=True)

    prior_names = []
    for pst in spec["prior_stages"]:
        sj = src_dir / f"{src_tid}_cum{pst:04d}.json"
        dj = out_dir / f"{tid}_cum{pst:04d}.json"
        if not dj.exists():
            if not sj.is_file():
                raise FileNotFoundError(f"missing prior stage JSON: {sj}")
            tmp_j = dj.with_suffix(".json.copytmp")
            shutil.copy2(sj, tmp_j)
            tmp_j.replace(dj)
        prior_names.append(dj.name)
    return prior_names


def run_refine_task(spec: dict, out_dir: Path) -> dict:
    from so5_sphere_qmc.parallel import run_parallel

    base_cfg = dict(spec["cfg"])
    tid = base_cfg["task_id"]
    out_dir.mkdir(parents=True, exist_ok=True)
    shared_ckpt = out_dir / "checkpoints" / tid / "shared_continuous"
    stage_files = []
    if spec["kind"] == "cont":
        stage_files.extend(_seed_copy_prior(spec, out_dir, shared_ckpt))

    all_stages = list(spec["prior_stages"]) + list(spec["sweep_stages"])
    payload = []
    final_result = None
    for st in spec["sweep_stages"]:
        st_id = f"{tid}_cum{st:04d}"
        st_cfg = dict(base_cfg, task_id=st_id, sweeps=st)
        prov = {
            "fingerprint": hr.fingerprint(st_cfg, payload),
            "task": st_cfg,
            "operators": payload,
            "engine": "cpp",
            "schema": 1,
            "refine_parent_task": tid,
            "refine_kind": spec["kind"],
            "refine_c_theta": spec["c_theta"],
            "refine_cumulative_stage": st,
            "refine_all_stages": all_stages,
            "refine_src_tid": spec["src_tid"],
        }
        sampling = hr.sampling_plan(st_cfg, "unsharded", 1, None)
        prov["sampling"] = sampling
        prov["sampling_fingerprint"] = hr.sampling_fingerprint(st_cfg, payload, sampling)
        st_path = out_dir / f"{st_id}.json"
        if st_path.exists():
            print(f"[refine] reusing validated {st_path.name}", file=sys.stderr, flush=True)
            res = hr.load_validated(st_path, prov["fingerprint"], sampling)
        else:
            kwargs = {
                k: v for k, v in st_cfg.items()
                if k not in ("task_id", "suite", "dt", "operator_preset", "operator_additions")
            }
            kwargs["checkpoint_dir"] = str(shared_ckpt)
            kwargs["resume"] = True
            print(
                f"[refine] starting {st_id} (kind={spec['kind']}, n={st_cfg['n']}, g={st_cfg['g']}, "
                f"theta={st_cfg['theta']}, slices={st_cfg['slices']}, wu={st_cfg['warmup']}, "
                f"sweeps={st}, workers={st_cfg['workers']})",
                file=sys.stderr,
                flush=True,
            )
            res = run_parallel(**kwargs, operators=None, progress_label=st_id)
            res.update(task_id=st_id, status="completed", provenance=prov)
            res.setdefault("dt", st_cfg["dt"])
            hr.atomic_json(st_path, res)
            print(f"[refine] wrote {st_path.name} (wall_seconds={res.get('wall_seconds')})", file=sys.stderr, flush=True)
        stage_files.append(st_path.name)
        final_result = res

    final_prov = {
        "fingerprint": hr.fingerprint(base_cfg, payload),
        "task": base_cfg,
        "operators": payload,
        "engine": "cpp",
        "schema": 1,
        "refine_kind": spec["kind"],
        "refine_c_theta": spec["c_theta"],
        "refine_cumulative_stages": all_stages,
        "refine_stage_files": stage_files,
        "refine_src_tid": spec["src_tid"],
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
    p.add_argument("--campaigns-root", default=DEFAULT_CAMPAIGNS_ROOT)
    p.add_argument("--out-dir", type=Path)
    p.add_argument("--only-task", action="append", default=[])
    p.add_argument("--list-tasks", action="store_true")
    p.add_argument("--write-plan", type=Path)
    p.add_argument("--verify-ckpts", action="store_true")
    a = p.parse_args(argv)

    specs = build_refine_specs(a.campaigns_root)
    if a.verify_ckpts:
        return verify_source_checkpoints(specs)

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
            "campaign": "refine_n16_32_5x11",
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
                f"{s['task_id']}\t{s['kind']}\t{s['arch']}\t{s['constraint']}\t"
                f"{s['slurm_cpus']}\t{s['slurm_mem']}\t{s['slurm_time']}\t"
                f"{c['n']}\t{c['g']:.2f}\t{s['c_theta']:.2f}\t{c['slices']}\t{s['g_theta']:.2f}"
            )
    if a.list_tasks or a.write_plan:
        return 0

    if a.out_dir is None:
        p.error("--out-dir is required unless --list-tasks/--write-plan/--verify-ckpts is set")

    completed = []
    failures = []
    for s in specs:
        tid = s["task_id"]
        try:
            res = run_refine_task(s, a.out_dir)
            completed.append(res["task_id"])
        except Exception as exc:
            failures.append({"task_id": tid, "error": str(exc), "status": hr.failure_kind(exc)})

    tag = "_" + specs[0]["task_id"] if len(specs) == 1 else ""
    hr.atomic_json(
        a.out_dir / f"refine_manifest{tag}.json",
        {
            "campaign": "refine_n16_32_5x11",
            "completed": completed,
            "failures": failures,
            "invocation": sys.argv[1:] if argv is None else argv,
        },
    )
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
