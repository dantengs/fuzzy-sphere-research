"""USTC0 NVIDIA A100-PCIE-40GB FP64 GPU production & benchmark campaign.

Shares the exact physical parameter schedules and numerical safeguards with
cluster/run_n5_12_ed_benchmark.py:
  - Theta(N) = ceil_grid(2.30 * sqrt(N), 0.08)
  - Exterior buffer tau_buf(N) = ceil_grid(1.00 * sqrt(N), 0.04)
  - Centered single anchor (n_anchors = 1), even coarse/fine lags
  - Full-space block QR stabilization (stabilization = "full_qr")
  - Unitary two-bridge importance sampling (bridge_weight = 0.25)
"""

import argparse
import json
import math
import os
import platform
import sys
import tempfile
from pathlib import Path
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from cluster.run_n5_12_ed_benchmark import (
    DEFAULT_BRIDGE_WEIGHT,
    DIAG_MIN_BUFFER_TAU_BY_N,
    DIAG_THETA_BY_N,
    MIN_BUFFER_TAU_BY_N,
    PRIMARY_MIN_BUFFER_COEFF,
    PRIMARY_THETA_COEFF,
    PRIMARY_THETA_BY_N,
    TAU_STEPS_DT02,
    TAU_STEPS_DT04,
    _ceil_grid,
    _fmt_val,
    _slices_for,
    init_step,
)
from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
from so5_sphere_qmc.torch_gpu import run_gpu

TCC_REF = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"


def _atomic_write_json(path, payload):
    path = Path(path)
    content = json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n",
                                         dir=path.parent, prefix=path.name + ".",
                                         suffix=".tmp", delete=False) as handle:
            tmp = Path(handle.name)
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    finally:
        if tmp is not None and tmp.exists():
            tmp.unlink()


def _chunk_size(args, n):
    """Explicit caps also permit small batches on shared/MIG devices."""
    requested = getattr(args, "chunk_chains", None)
    cap = requested if requested is not None else (64 if n >= 64 else 128)
    return min(args.chains, cap)


def _existing_result(path, expected, tau_steps):
    """Fail closed on partial, stale, or differently configured resume files."""
    try:
        result = json.loads(path.read_text(encoding="utf-8"))
        mismatched = [key for key, value in expected.items() if result.get(key) != value]
        if result.get("correlators", {}).get("tau_steps") != tau_steps:
            mismatched.append("correlator_tau_steps")
        if mismatched:
            raise ValueError("configuration mismatch: " + ", ".join(mismatched))
        if not math.isfinite(result["wall_seconds"]):
            raise ValueError("missing finite completion timing")
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        raise ValueError(f"Cannot resume {path}: {exc}; use a new output directory or --overwrite") from exc
    return result


def gpu_environment(device):
    props = torch.cuda.get_device_properties(0) if torch.cuda.is_available() else None
    return dict(
        hostname=platform.node(),
        device=device,
        torch_version=str(torch.__version__),
        cuda_version=torch.version.cuda,
        cuda_available=torch.cuda.is_available(),
        gpu_name=props.name if props else None,
        gpu_total_vram_gib=round(props.total_memory / 1024**3, 3) if props else None,
        compute_capability=list(torch.cuda.get_device_capability(0)) if props else None,
        python_version=platform.python_version(),
        real_dtype="float64",
        complex_dtype="complex128",
        cuda_matmul_allow_tf32=torch.backends.cuda.matmul.allow_tf32 if props else None,
    )


def _print_live_richardson(out_dir, n, tcc_entry):
    p04 = Path(out_dir) / f"N{n:02d}_gstar_dt04.json"
    p02 = Path(out_dir) / f"N{n:02d}_gstar_dt02.json"
    if not (p04.exists() and p02.exists()):
        return None
    c04 = json.loads(p04.read_text(encoding="utf-8"))
    c02 = json.loads(p02.read_text(encoding="utf-8"))
    rx = richardson_extrapolate_dt(c04, c02)
    ed_ch = tcc_entry["channels_gstar"]
    e0_r = rx["observables"].get("energy", {})
    phi_r = rx["gaps"].get("phi_perp", {})
    t_r = rx["gaps"].get("tensor_T", {})
    j_r = rx["gaps"].get("current_J", {})
    s_r = rx["gaps"].get("singlet_S", {})
    d_phi_r = rx["dimensions"].get("phi_perp", {})
    d_t_r = rx["dimensions"].get("tensor_T", {})
    d_s_r = rx["dimensions"].get("singlet_S", {})
    print(
        f"  >>> LIVE GPU RICHARDSON N={n:02d} (Th={c04['theta']:.2f}) vs ED:\n"
        f"      E0    : GPU={_fmt_val(e0_r.get('value'), e0_r.get('se'))} [{e0_r.get('status')}] | ED={tcc_entry['E0']:.4f}\n"
        f"      phi   : GPU={_fmt_val(phi_r.get('value'), phi_r.get('se'))} [{phi_r.get('status')}] | ED={ed_ch['phi']['gap']:.4f} | Delta={_fmt_val(d_phi_r.get('value'), d_phi_r.get('se'))} vs {ed_ch['phi']['Delta']:.4f}\n"
        f"      T     : GPU={_fmt_val(t_r.get('value'), t_r.get('se'))} [{t_r.get('status')}] | ED={ed_ch['tensor_T']['gap']:.4f} | Delta={_fmt_val(d_t_r.get('value'), d_t_r.get('se'))} vs {ed_ch['tensor_T']['Delta']:.4f}\n"
        f"      J     : GPU={_fmt_val(j_r.get('value'), j_r.get('se'))} [{j_r.get('status')}] | ED={ed_ch['current_J']['gap']:.4f}\n"
        f"      S     : GPU={_fmt_val(s_r.get('value'), s_r.get('se'))} [{s_r.get('status')}] | ED={ed_ch['singlet_S']['gap']:.4f} | Delta={_fmt_val(d_s_r.get('value'), d_s_r.get('se'))} vs {ed_ch['singlet_S']['Delta']:.4f}",
        flush=True,
    )
    return rx


def run_throughput_suite(args, device, env):
    ns = [int(x) for x in args.only_n.split(",")] if args.only_n else [8, 12, 16, 24, 32, 48]
    profiles = [
        ("full_qr_bw025", "full_qr", DEFAULT_BRIDGE_WEIGHT),
        ("full_qr_bw000", "full_qr", 0.0),
        ("udv_bw000", "udv", 0.0),
    ]
    rows = []
    out_path = args.out_dir / "a100_throughput_matrix.json"
    for label, stab, bw in profiles:
        for n in ns:
            chains = args.chains
            chunk = _chunk_size(args, n)
            slices = 40
            theta = 2.0
            dt = theta / slices
            print(f"[throughput] {label} N={n} ch={chains} L={slices}", flush=True)
            res = run_gpu(
                n=n, g=1.0, theta=theta, slices=slices, warmup=2, sweeps=6,
                chains=chains, chunk_chains=chunk, seed=4000 + n, step=init_step(n, dt),
                method="pcn", stabilization=stab, bridge_weight=bw, device=device,
                multipoles=True, correlator_tau_steps=[0, 2, 4, 6, 8, 10],
                measure_every=2, n_anchors=1, min_buffer=0, avg_spatial=True,
                auto_tune_step=False,
            )
            row = dict(
                profile=label, stabilization=stab, bridge_weight=bw,
                n=n, chains=chains, slices=slices,
                slice_update_ms_per_chain=res["slice_update_ms_per_chain"],
                correlator_ms_per_pair_per_chain=res["correlator_ms_per_pair_per_chain"],
                batch_slice_wall_ms=res["slice_update_ms_per_chain"] * chains,
                batch_pair_wall_ms=res["correlator_ms_per_pair_per_chain"] * chains,
                peak_cuda_mem_mib=res["peak_cuda_mem_mib"],
                cross_slice_max_err=res["cross_slice_max_err"],
                idempotency_max_err=res["idempotency_max_err"],
                wall_seconds=res["wall_seconds"],
            )
            rows.append(row)
            print(
                f"  DONE {label} N={n}: slice={row['slice_update_ms_per_chain']:.4g} ms/ch "
                f"(batch={row['batch_slice_wall_ms']:.2f} ms) | "
                f"pair={row['correlator_ms_per_pair_per_chain']:.4g} ms/ch | "
                f"VRAM={row['peak_cuda_mem_mib']:.1f} MiB | "
                f"cross_err={row['cross_slice_max_err']:.2e}",
                flush=True,
            )
            _atomic_write_json(out_path, dict(environment=env, rows=rows))


def run_n5_12_suite(args, device, env):
    fixed_g = getattr(args, "g", None)
    tcc_sizes = (json.loads(TCC_REF.read_text(encoding="utf-8"))["sizes"]
                 if fixed_g is None else None)
    g_tag = "gstar" if fixed_g is None else f"g{fixed_g:.12g}"
    ns = [int(x) for x in args.only_n.split(",")] if args.only_n else list(range(5, 13))
    tasks = []
    for n in ns:
        g_val = float(tcc_sizes[str(n)]["g_star"]) if fixed_g is None else fixed_g
        theta = PRIMARY_THETA_BY_N[n]
        tasks.append(dict(
            task_id=f"N{n:02d}_{g_tag}_dt04", campaign="primary_dt04",
            n=n, g=g_val, theta=theta, dt=0.04, slices=_slices_for(theta, 0.04),
            warmup=args.warmup, sweeps=args.sweeps_dt04, chains=args.chains,
            tau_steps=list(TAU_STEPS_DT04),
            min_buffer=int(round(MIN_BUFFER_TAU_BY_N[n] / 0.04)),
            seed=20261202 + n * 100 + 4,
        ))
        tasks.append(dict(
            task_id=f"N{n:02d}_{g_tag}_dt02", campaign="primary_dt02",
            n=n, g=g_val, theta=theta, dt=0.02, slices=_slices_for(theta, 0.02),
            warmup=args.warmup, sweeps=args.sweeps_dt02, chains=args.chains,
            tau_steps=list(TAU_STEPS_DT02),
            min_buffer=int(round(MIN_BUFFER_TAU_BY_N[n] / 0.02)),
            seed=20261202 + n * 100 + 2,
        ))
        if args.include_diag:
            th_d = DIAG_THETA_BY_N[n]
            th_tag = f"{int(round(th_d * 100)):04d}"
            tasks.append(dict(
                task_id=f"N{n:02d}_{g_tag}_Th{th_tag}_dt04", campaign="finite_theta_diag",
                n=n, g=g_val, theta=th_d, dt=0.04, slices=_slices_for(th_d, 0.04),
                warmup=max(100, args.warmup - 50), sweeps=max(200, args.sweeps_dt04 // 2),
                chains=args.chains, tau_steps=list(TAU_STEPS_DT04),
                min_buffer=int(round(DIAG_MIN_BUFFER_TAU_BY_N[n] / 0.04)),
                seed=20261260 + n * 100 + 4,
            ))

    t0 = perf_counter()
    summary = []
    for idx, cfg in enumerate(tasks, 1):
        tid = cfg["task_id"]
        out_path = args.out_dir / f"{tid}.json"
        if out_path.exists() and not args.overwrite:
            expected = {key: cfg[key] for key in
                        ("n", "g", "theta", "slices", "warmup", "sweeps", "chains", "seed", "min_buffer")}
            expected.update(stabilization=args.stabilization, bridge_weight=args.bridge_weight,
                            n_anchors=1, method="pcn")
            _existing_result(out_path, expected, cfg["tau_steps"])
            summary.append(dict(task_id=tid, status="reused", result_file=out_path.name))
            print(f"[{idx:02d}/{len(tasks)}] SKIP existing {tid}", flush=True)
            if cfg["campaign"] == "primary_dt02" and tcc_sizes is not None:
                _print_live_richardson(args.out_dir, cfg["n"], tcc_sizes[str(cfg["n"])])
            continue
        print(
            f"\n[{idx:02d}/{len(tasks)}] RUN {tid} | N={cfg['n']} g={cfg['g']:.6f} "
            f"Th={cfg['theta']:.2f} dt={cfg['dt']:.2f} L={cfg['slices']} "
            f"sw={cfg['sweeps']} wu={cfg['warmup']} ch={cfg['chains']} "
            f"stab={args.stabilization} bw={args.bridge_weight:.2f} n_anc=1 min_buf={cfg['min_buffer']}",
            flush=True,
        )
        res = run_gpu(
            n=cfg["n"], g=cfg["g"], theta=cfg["theta"], slices=cfg["slices"],
            warmup=cfg["warmup"], sweeps=cfg["sweeps"], chains=cfg["chains"],
            chunk_chains=_chunk_size(args, cfg["n"]),
            seed=cfg["seed"], step=init_step(cfg["n"], cfg["dt"]),
            method="pcn", stabilization=args.stabilization, device=device,
            multipoles=True, correlator_tau_steps=cfg["tau_steps"],
            measure_every=2, n_anchors=1, min_buffer=cfg["min_buffer"],
            avg_spatial=True, auto_tune_step=True,
            bridge_weight=args.bridge_weight,
        )
        res["task_id"] = tid
        res["campaign"] = cfg["campaign"]
        res["coupling_source"] = "reference_g_star" if fixed_g is None else "explicit_g"
        res["environment"] = env
        _atomic_write_json(out_path, res)
        mp = res["multipoles"]
        ch = res["correlators"]["channels"]
        sc = res["correlators"]["self_calibrated"]
        print(
            f"  DONE {tid}: wall={res['wall_seconds']:.1f}s "
            f"slice={res['slice_update_ms_per_chain']:.4g}ms/ch pair={res['correlator_ms_per_pair_per_chain']:.4g}ms/ch "
            f"VRAM={res['peak_cuda_mem_mib']:.1f}MiB step->{res['tuned_step_mean']:.3f} acc={res['acceptance']:.3f} "
            f"rw_ess={res.get('reweight_ess_fraction', 1.0):.3f} | "
            f"E={_fmt_val(res['energy'], res['energy_se'])} rel_aniso={_fmt_val(mp['so5_rel_anisotropy'], mp['so5_rel_anisotropy_se'])} "
            f"phi={_fmt_val(ch['phi_perp'].get('gap'), ch['phi_perp'].get('gap_se'))} "
            f"J={_fmt_val(ch['current_J'].get('gap'), ch['current_J'].get('gap_se'))} "
            f"alpha={_fmt_val(sc.get('alpha_qmc'), sc.get('alpha_qmc_se'))}",
            flush=True,
        )
        summary.append(dict(
            task_id=tid, n=cfg["n"], theta=cfg["theta"], dt=cfg["dt"],
            wall_seconds=res["wall_seconds"], peak_cuda_mem_mib=res["peak_cuda_mem_mib"],
            reweight_ess_fraction=res.get("reweight_ess_fraction"),
            energy=res["energy"], energy_se=res["energy_se"],
            so5_rel_anisotropy=mp["so5_rel_anisotropy"],
            phi_gap=ch["phi_perp"].get("gap"), J_gap=ch["current_J"].get("gap"),
        ))
        if cfg["campaign"] == "primary_dt02" and tcc_sizes is not None:
            _print_live_richardson(args.out_dir, cfg["n"], tcc_sizes[str(cfg["n"])])
    _atomic_write_json(
        args.out_dir / (f"summary_n{'_'.join(map(str, ns))}"
                        + (f"_{g_tag}" if fixed_g is not None else "") + ".json"),
        dict(environment=env, elapsed_wall_seconds=round(perf_counter() - t0, 2), tasks=summary),
    )


def run_large_sphere_suite(args, device, env):
    ns = [int(x) for x in args.only_n.split(",")] if args.only_n else [16, 24, 32]
    dt = 0.04
    t0 = perf_counter()
    summary = []
    for idx, n in enumerate(ns, 1):
        theta = _ceil_grid(PRIMARY_THETA_COEFF * math.sqrt(n), 0.08)
        buf_tau = _ceil_grid(PRIMARY_MIN_BUFFER_COEFF * math.sqrt(n), 0.04)
        slices = _slices_for(theta, dt)
        min_buf = int(round(buf_tau / dt))
        tid = f"N{n:02d}_g100_Th{int(round(theta * 100)):04d}_dt04"
        out_path = args.out_dir / f"{tid}.json"
        sweeps = args.sweeps_dt04 if n <= 16 else max(160, args.sweeps_dt04 // 2)
        if out_path.exists() and not args.overwrite:
            expected = dict(n=n, g=1.0, theta=theta, slices=slices, warmup=args.warmup,
                            sweeps=sweeps, chains=args.chains, seed=20261280 + n * 10,
                            stabilization=args.stabilization, bridge_weight=args.bridge_weight,
                            n_anchors=1, min_buffer=min_buf, method="pcn")
            _existing_result(out_path, expected, list(TAU_STEPS_DT04))
            summary.append(dict(task_id=tid, status="reused", result_file=out_path.name))
            print(f"[{idx:02d}/{len(ns)}] SKIP existing {tid}", flush=True)
            continue
        chains = args.chains
        chunk = _chunk_size(args, n)
        print(
            f"\n[{idx:02d}/{len(ns)}] RUN {tid} | N={n} g=1.000000 Th={theta:.2f} "
            f"dt={dt:.2f} L={slices} sw={sweeps} wu={args.warmup} ch={chains} "
            f"stab={args.stabilization} bw={args.bridge_weight:.2f} n_anc=1 min_buf={min_buf}",
            flush=True,
        )
        res = run_gpu(
            n=n, g=1.0, theta=theta, slices=slices, warmup=args.warmup, sweeps=sweeps,
            chains=chains, chunk_chains=chunk, seed=20261280 + n * 10,
            step=init_step(n, dt), method="pcn", stabilization=args.stabilization,
            device=device, multipoles=True, correlator_tau_steps=list(TAU_STEPS_DT04),
            measure_every=2, n_anchors=1, min_buffer=min_buf,
            avg_spatial=True, auto_tune_step=True, bridge_weight=args.bridge_weight,
        )
        res["task_id"] = tid
        res["campaign"] = "large_sphere_deep_theta"
        res["environment"] = env
        _atomic_write_json(out_path, res)
        mp = res["multipoles"]
        ch = res["correlators"]["channels"]
        sc = res["correlators"]["self_calibrated"]
        print(
            f"  DONE {tid}: wall={res['wall_seconds']:.1f}s "
            f"VRAM={res['peak_cuda_mem_mib']:.1f}MiB rw_ess={res.get('reweight_ess_fraction', 1.0):.3f} "
            f"cross_err={res['cross_slice_max_err']:.2e} | "
            f"E={_fmt_val(res['energy'], res['energy_se'])} "
            f"rel_aniso={_fmt_val(mp['so5_rel_anisotropy'], mp['so5_rel_anisotropy_se'])} "
            f"r_iso={_fmt_val(mp['r_iso'], mp['r_iso_se'])} "
            f"phi={_fmt_val(ch['phi_perp'].get('gap'), ch['phi_perp'].get('gap_se'))} "
            f"J={_fmt_val(ch['current_J'].get('gap'), ch['current_J'].get('gap_se'))} "
            f"alpha={_fmt_val(sc.get('alpha_qmc'), sc.get('alpha_qmc_se'))}",
            flush=True,
        )
        summary.append(dict(
            task_id=tid, n=n, theta=theta, slices=slices, sweeps=sweeps, chains=chains,
            wall_seconds=res["wall_seconds"], peak_cuda_mem_mib=res["peak_cuda_mem_mib"],
            reweight_ess_fraction=res.get("reweight_ess_fraction"),
            cross_slice_max_err=res["cross_slice_max_err"],
            energy=res["energy"], energy_se=res["energy_se"],
            so5_rel_anisotropy=mp["so5_rel_anisotropy"],
            so5_rel_anisotropy_se=mp["so5_rel_anisotropy_se"],
            r_iso=mp["r_iso"], r_iso_se=mp["r_iso_se"],
            phi_gap=ch["phi_perp"].get("gap"), phi_gap_se=ch["phi_perp"].get("gap_se"),
            J_gap=ch["current_J"].get("gap"), J_gap_se=ch["current_J"].get("gap_se"),
            alpha_qmc=sc.get("alpha_qmc"), alpha_qmc_se=sc.get("alpha_qmc_se"),
        ))
    _atomic_write_json(
        args.out_dir / "summary_large_sphere.json",
        dict(environment=env, elapsed_wall_seconds=round(perf_counter() - t0, 2), tasks=summary),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("throughput", "n5_12_ed", "large_sphere"), required=True)
    parser.add_argument("--only-n", type=str, default=None, help="Comma-separated N list.")
    parser.add_argument("--g", type=float, default=None,
                        help="Explicit fixed coupling for n5_12_ed; bypass reference loading and ED comparisons.")
    parser.add_argument("--device", choices=("auto", "cuda", "cpu"), default="cuda")
    parser.add_argument("--require-fp64-gpu", action="store_true")
    parser.add_argument("--stabilization", choices=("full_qr", "udv", "qr"), default="full_qr")
    parser.add_argument("--bridge-weight", type=float, default=DEFAULT_BRIDGE_WEIGHT)
    parser.add_argument("--chains", type=int, default=256)
    parser.add_argument("--chunk-chains", type=int, default=None,
                        help="Maximum simultaneous chains (default: 128, or 64 for N>=64).")
    parser.add_argument("--warmup", type=int, default=200)
    parser.add_argument("--sweeps-dt04", type=int, default=600)
    parser.add_argument("--sweeps-dt02", type=int, default=800)
    parser.add_argument("--include-diag", action="store_true")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results" / "ustc0_a100_campaign")
    args = parser.parse_args()
    if args.g is not None and (args.suite != "n5_12_ed" or not math.isfinite(args.g) or not 0 <= args.g <= 4):
        parser.error("--g requires --suite n5_12_ed and a finite coupling in [0, 4]")
    if not math.isfinite(args.bridge_weight) or args.bridge_weight < 0:
        parser.error("--bridge-weight must be finite and nonnegative")
    if args.chains < 2 or args.warmup < 0 or min(args.sweeps_dt04, args.sweeps_dt02) < 2:
        parser.error("require chains >= 2, warmup >= 0, and sweeps >= 2")
    if args.chunk_chains is not None and args.chunk_chains < 1:
        parser.error("--chunk-chains must be positive")
    if args.only_n:
        try:
            ns = [int(x) for x in args.only_n.split(",")]
        except ValueError:
            parser.error("--only-n must be a comma-separated integer list")
        if len(set(ns)) != len(ns) or any(n < 1 for n in ns):
            parser.error("--only-n must contain distinct positive integers")
        if args.suite == "n5_12_ed" and any(n not in PRIMARY_THETA_BY_N for n in ns):
            parser.error("--suite n5_12_ed requires N in 5..12")

    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else ""
    is_dc_fp64 = any(tag in gpu_name for tag in ("H100", "A100", "H200", "B200", "V100"))
    if args.require_fp64_gpu and (device != "cuda" or not torch.cuda.is_available() or not is_dc_fp64):
        parser.error(f"--require-fp64-gpu requires H100/A100/H200/V100, got {gpu_name or 'none'}")
    if device == "cuda":
        if not torch.cuda.is_available():
            parser.error("CUDA requested but unavailable")
        torch.cuda.set_device(0)
        torch.backends.cuda.matmul.allow_tf32 = False

    args.out_dir.mkdir(parents=True, exist_ok=True)
    env = gpu_environment(device)
    print(f"=== USTC0 A100 Campaign ({args.suite}) ===\nEnv: {json.dumps(env)}", flush=True)

    if args.suite == "throughput":
        run_throughput_suite(args, device, env)
    elif args.suite == "n5_12_ed":
        run_n5_12_suite(args, device, env)
    elif args.suite == "large_sphere":
        run_large_sphere_suite(args, device, env)


if __name__ == "__main__":
    main()
