"""Run the CPU-aligned FP64 projector GPU benchmarks, or exercise the same workflow on CPU.

Physical schedules match cluster/run_n5_12_ed_benchmark.py:
  - Theta(N) = ceil_grid(2.30 * sqrt(N), 0.08)
  - Exterior buffer tau_buf(N) = ceil_grid(1.00 * sqrt(N), 0.04)
  - Centered single anchor (n_anchors = 1) with even coarse/fine lags
  - Full-space block QR stabilization (full_qr) + unitary two-bridge reweighting (bridge_weight = 0.25)
"""

import argparse
import json
import math
import os
import platform
import sys
import tempfile
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
from so5_sphere_qmc.torch_gpu import run_gpu


# Legacy Euclidean-QR EPYC 9755 single-core worker ms references (pre-full_qr CPU baseline).
EPYC_LEGACY_REF = {8: (0.145, 1.14), 12: (0.202, 2.13), 16: (0.286, 3.47),
                   24: (0.552, 9.63), 32: (0.989, 90.94), 48: (2.588, 360.41)}
BASELINE = {16: 0.1465, 24: 0.3735, 32: 0.6574}
REFERENCE = ROOT / "results/tcc_reference/tcc_unified_N5_12.json"

PRIMARY_THETA_COEFF = 2.30
PRIMARY_MIN_BUFFER_COEFF = 1.00
DEFAULT_BRIDGE_WEIGHT = 0.25


def ceil_grid(value, grid):
    return round(math.ceil(value / grid) * grid, 12)


def primary_theta(n):
    return ceil_grid(PRIMARY_THETA_COEFF * math.sqrt(n), 0.08)


def primary_min_buffer_tau(n):
    return ceil_grid(PRIMARY_MIN_BUFFER_COEFF * math.sqrt(n), 0.04)


def init_step(n, dt):
    return round(float(min(0.92, 1.35 / (n ** 0.38) * ((0.05 / dt) ** 0.25))), 3)


def environment(device):
    props = torch.cuda.get_device_properties(0) if torch.cuda.is_available() else None
    return dict(device=device, torch_version=str(torch.__version__), cuda_version=torch.version.cuda,
                cuda_available=torch.cuda.is_available(), gpu_name=props.name if props else None,
                gpu_total_vram_gib=props.total_memory / 1024**3 if props else None,
                compute_capability=list(torch.cuda.get_device_capability(0)) if props else None,
                gpu_count=torch.cuda.device_count(), cudnn_version=torch.backends.cudnn.version(),
                torch_build=torch.__config__.show(), python_version=platform.python_version(),
                platform=platform.platform(), cpu_threads=torch.get_num_threads(),
                real_dtype="float64", complex_dtype="complex128",
                cuda_matmul_allow_tf32=torch.backends.cuda.matmul.allow_tf32 if props else None)


def task(label, **config):
    print(f"Running {label}", flush=True)
    result = run_gpu(**config)
    print(f"Completed {label} in {result['wall_seconds']:.2f} s "
          f"(rw_ess={result.get('reweight_ess_fraction', 1.0):.3f}, "
          f"max log-det err={result['cross_slice_max_err']:.2e})", flush=True)
    return dict(config=config, result=result)


def _atomic_write_text(path, content):
    """Replace a complete file; concurrent writers never share a temporary name."""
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


def compare_ed(rich, ed):
    comparisons = {}

    def add(name, group, key, exact):
        estimate = rich[group].get(key) or {}
        value, se = estimate.get("value"), estimate.get("se")
        delta = value - exact if value is not None else None
        comparisons[name] = dict(value=value, se=se, exact=exact, difference=delta,
                                 z=delta/se if delta is not None and se and se > 0 else None,
                                 status=estimate.get("status", "unavailable"))

    add("E0", "observables", "energy", ed["E0"])
    add("m2_iso", "observables", "s0_iso", ed["m2_component"])
    add("alpha_qmc", "observables", "alpha_qmc", ed["alpha"])
    add("so5_rel_anisotropy", "observables", "so5_rel_anisotropy", 0.)
    for name in ("phi_perp", "tensor_T", "dphi", "current_J", "singlet_S", "stress_Tmn"):
        channel = ed["channels_gstar"]["phi" if name == "phi_perp" else name]
        add(name + "_gap", "gaps", name, channel["gap"])
        if name != "current_J":
            add(name + "_dimension", "dimensions", name, channel["Delta"])
    return comparisons


def richardson_suite(common, mode, on_row=None, fixed_g=None):
    ed = (json.loads(REFERENCE.read_text(encoding="utf-8"))["sizes"]
          if fixed_g is None else None)
    rows = []
    ns = [5] if mode == "quick" else [5, 8, 12]
    for n in ns:
        ref = ed[str(n)] if ed is not None else {"g_star": fixed_g}
        theta = 2.0 if mode == "quick" else primary_theta(n)
        buf_tau = 0.40 if mode == "quick" else primary_min_buffer_tau(n)
        meshes = []
        # The CPU schedule lies on a 0.08 theta / 0.04 buffer grid. A 0.08
        # coarse mesh can yield odd slices or unequal physical buffers.
        dts = (.10, .05) if mode == "quick" else (.04, .02)
        for index, dt in enumerate(dts):
            stride = 2 * (index + 1)
            if mode == "quick":
                wu, sw, ch, n_lags = 20, 16, 8, 4
            elif mode == "lite":
                wu, sw, ch, n_lags = 20, (28, 36)[index], (24 if n < 12 else 16), 6
            elif mode == "dc":
                wu, sw, ch, n_lags = 40, (64, 80)[index], 128, 8
            else:
                wu, sw, ch, n_lags = 200, (800, 1000)[index], 192, 8
            slices = int(round(theta / dt))
            min_buf = int(round(buf_tau / dt))
            meshes.append(task(f"Richardson N={n} Th={theta:.2f} dt={dt:g}", **common, n=n,
                               g=ref["g_star"], theta=theta, slices=slices, warmup=wu,
                               sweeps=sw, chains=ch, n_anchors=1, min_buffer=min_buf,
                               seed=1000 + 10 * n + index, step=init_step(n, dt),
                               correlator_tau_steps=[i * stride for i in range(n_lags)]))
        rich = richardson_extrapolate_dt(*(mesh["result"] for mesh in meshes))
        rows.append(dict(n=n, theta=theta, min_buffer_tau=buf_tau, meshes=meshes, richardson=rich,
                         comparisons=compare_ed(rich, ref) if ed is not None else {}))
        print(f"Completed N={n} Richardson extrapolation" + (" and ED comparison" if ed is not None else " at explicit g"), flush=True)
        if on_row is not None:
            on_row(rows)
    return rows


def large_sphere_suite(common, mode, on_row=None):
    if mode == "quick":
        ns, dt = [8], 0.05
        ch, wu, sw = 4, 6, 8
        thetas = {8: 4.0}
        bufs = {8: 0.40}
    elif mode == "lite":
        ns, dt = [16, 24], 0.04
        ch, wu, sw = 16, 20, 28
        thetas = {n: primary_theta(n) for n in ns}
        bufs = {n: primary_min_buffer_tau(n) for n in ns}
    elif mode == "dc":
        ns, dt = [16, 24, 32], 0.04
        ch, wu, sw = 96, 30, 60
        thetas = {n: primary_theta(n) for n in ns}
        bufs = {n: primary_min_buffer_tau(n) for n in ns}
    else:
        ns, dt = [16, 24, 32], 0.04
        ch, wu, sw = 128, 150, 400
        thetas = {n: primary_theta(n) for n in ns}
        bufs = {n: primary_min_buffer_tau(n) for n in ns}
    rows = []
    for n in ns:
        theta = thetas[n]
        slices = int(round(theta / dt))
        min_buf = int(round(bufs[n] / dt))
        run = task(f"Large sphere N={n} Th={theta:.2f}", **common, n=n, g=1., theta=theta,
                   slices=slices, chains=ch, warmup=wu, sweeps=sw, n_anchors=1,
                   min_buffer=min_buf, seed=2000 + n, step=init_step(n, dt),
                   correlator_tau_steps=[2 * k for k in range(8)])
        baseline = BASELINE.get(n)
        aniso = run["result"]["multipoles"]["so5_rel_anisotropy"]
        rows.append(dict(run=run, theta5_baseline=baseline,
                         difference=aniso - baseline if baseline is not None and aniso is not None else None))
        if on_row is not None:
            on_row(rows)
    return rows


def throughput_suite(common, mode, on_row=None):
    rows = []
    if mode == "quick":
        ns, chains, slices, wu, sw = [8, 12], 8, 20, 2, 6
    elif mode == "lite":
        ns, chains, slices, wu, sw = [8, 12, 16, 24, 32], 32, 40, 2, 6
    elif mode == "dc":
        ns, chains, slices, wu, sw = list(EPYC_LEGACY_REF), 256, 60, 4, 12
    else:
        ns, chains, slices, wu, sw = list(EPYC_LEGACY_REF), 256, 100, 10, 40
    for n in ns:
        run = task(f"Throughput N={n}", **common, n=n, g=1., theta=5., slices=slices,
                   chains=chains,
                   warmup=wu, sweeps=sw, n_anchors=1, min_buffer=0, seed=3000 + n,
                   step=init_step(n, 5. / slices),
                   correlator_tau_steps=list(range(0, 11, 2)))
        ratios = {}
        for key, ref in zip(("slice_update_ms_per_chain", "correlator_ms_per_pair_per_chain"),
                            EPYC_LEGACY_REF[n]):
            unit = run["result"][key]
            ratios[key] = dict(epyc_legacy_worker_ms=ref, device_ms_per_chain=unit,
                               measured_batch_wall_ms=chains * unit,
                               speedup_vs_one_core=ref / unit,
                               speedup_vs_256_core_wall=ref / (256.0 * unit))
        rows.append(dict(run=run, ratios=ratios))
        result = run["result"]
        print(f"N={n}: {result['slice_update_ms_per_chain']:.4g} ms/slice/chain, "
              f"{result['correlator_ms_per_pair_per_chain']:.4g} ms/pair/chain, "
              f"peak CUDA allocation {result['peak_cuda_mem_mib']:.1f} MiB", flush=True)
        if on_row is not None:
            on_row(rows)
    return rows


def fmt(value):
    return "—" if value is None else f"{value:.6g}"


def report(data):
    env = data["environment"]
    mode_name = data.get("mode", "quick" if data.get("quick") else "full")
    mode = {
        "quick": "Quick smoke run",
        "lite": "Calibrated T4/L4 CUDA run",
        "dc": "Calibrated datacenter FP64 (A100/H100) run",
        "full": "Full datacenter FP64 run",
    }.get(mode_name, mode_name)
    stab = data.get("stabilization", "full_qr")
    bw = data.get("bridge_weight", DEFAULT_BRIDGE_WEIGHT)
    lines = ["# CPU-aligned FP64 projector GPU benchmark", "",
             f"{mode} on {env['device']} (`stabilization={stab}`, `bridge_weight={bw}`, `n_anchors=1`). "
             f"PyTorch {env['torch_version']}, CUDA {env['cuda_version'] or 'unavailable'}, "
             f"GPU {env['gpu_name'] or 'unavailable'}, VRAM {fmt(env['gpu_total_vram_gib'])} GiB."]
    ed_lines = ["", "## Richardson extrapolation and exact ED", "",
                "Physical schedules follow Theta(N)=ceil(2.30*sqrt(N), 0.08), exterior buffer >= 1.00*sqrt(N), "
                "n_anchors=1, and bridge_weight reweighting. A dash marks an unavailable estimate.", "",
                "| N | Θ | Quantity | Extrapolated | SE | ED | Difference | z | Fit status |",
                "|---:|---:|---|---:|---:|---:|---:|---:|---|"]
    if "richardson_fixed_g" in data:
        ed_lines = ["", "## Richardson extrapolation at explicit coupling", "",
                    f"g={data['richardson_fixed_g']:.12g}. No ED reference was loaded; "
                    "mesh results and extrapolated estimates are in the JSON output."]
    for row in data.get("richardson_suite", []):
        for name, comp in row["comparisons"].items():
            vals = [fmt(comp[k]) for k in ("value", "se", "exact", "difference", "z")]
            ed_lines.append(f"| {row['n']} | {row['theta']} | {name} | " + " | ".join(vals)
                            + f" | {comp['status']} |")
    stability_lines = ["", "## Deep-projection stability", "",
                       "| N | Θ | Relative anisotropy | SE | rw_ess | Job 22008 at Θ=5 | Difference | Max log-det error | Max projector error |",
                       "|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for row in data.get("large_sphere_suite", []):
        r = row["run"]["result"]
        mp = r["multipoles"]
        vals = [r["n"], r["theta"], mp["so5_rel_anisotropy"], mp["so5_rel_anisotropy_se"],
                r.get("reweight_ess_fraction"), row["theta5_baseline"], row["difference"],
                r["cross_slice_max_err"], r["idempotency_max_err"]]
        stability_lines.append("| " + " | ".join(map(fmt, vals)) + " |")
    lines += ["", "## Kernel throughput", "",
              "Note: EPYC references below are legacy Euclidean-QR single-core worker times (pre-full_qr CPU engine, "
              "which is ~1.9x-3.8x slower per slice than the legacy baseline).", "",
              "| N | Chains | Operation | Legacy EPYC ms/chain/core | Device ms/chain | Batch wall ms | vs 1 core | vs 256 cores | Peak CUDA MiB |",
              "|---:|---:|---|---:|---:|---:|---:|---:|---:|"]
    for row in data.get("throughput_suite", []):
        cfg = row["run"]["config"]
        for label, key in (("Slice update", "slice_update_ms_per_chain"),
                           ("Time pair", "correlator_ms_per_pair_per_chain")):
            vals = row["ratios"][key]
            lines.append(f"| {cfg['n']} | {cfg['chains']} | {label} | "
                         + " | ".join(fmt(vals[k]) for k in ("epyc_legacy_worker_ms", "device_ms_per_chain",
                                     "measured_batch_wall_ms", "speedup_vs_one_core",
                                     "speedup_vs_256_core_wall"))
                         + f" | {fmt(row['run']['result']['peak_cuda_mem_mib'])} |")
    if "richardson_suite" in data:
        lines.extend(ed_lines)
    if "large_sphere_suite" in data:
        lines.extend(stability_lines)
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("auto", "cuda", "cpu"), default="auto")
    parser.add_argument("--suite", choices=("all", "throughput", "richardson", "large_sphere"),
                        default="all", help="Throughput and large_sphere do not load ED reference files.")
    parser.add_argument("--g", type=float, default=None,
                        help="Explicit Richardson coupling; bypass reference loading and ED comparisons.")
    parser.add_argument("--stabilization", choices=("full_qr", "udv", "qr"), default="full_qr")
    parser.add_argument("--bridge-weight", type=float, default=DEFAULT_BRIDGE_WEIGHT)
    parser.add_argument("--chunk-chains", type=int, default=128,
                        help="Maximum simultaneous chains; lower this for smaller GPUs.")
    parser.add_argument("--require-a100", action="store_true")
    parser.add_argument("--require-fp64-gpu", action="store_true")
    parser.add_argument("--auto-tier", action="store_true")
    parser.add_argument("--dc-calibrated", action="store_true")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=ROOT / "results/gpu_a100_benchmark")
    args = parser.parse_args()
    if args.g is not None and (args.suite not in ("all", "richardson") or not math.isfinite(args.g) or not 0 <= args.g <= 4):
        parser.error("--g requires a Richardson suite and a finite coupling in [0, 4]")
    if not math.isfinite(args.bridge_weight) or args.bridge_weight < 0:
        parser.error("--bridge-weight must be finite and nonnegative")
    if args.chunk_chains < 1:
        parser.error("--chunk-chains must be positive")
    device = args.device
    if device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    gpu_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else ""
    is_dc_fp64 = any(tag in gpu_name for tag in ("H100", "A100", "H200", "B200", "V100"))
    if args.require_a100 and (device != "cuda" or not torch.cuda.is_available() or "A100" not in gpu_name):
        parser.error("--require-a100 requires execution on CUDA device 0 with an A100 GPU")
    if args.require_fp64_gpu and (device != "cuda" or not torch.cuda.is_available() or not is_dc_fp64):
        parser.error(f"--require-fp64-gpu requires H100/A100/H200/V100, got {gpu_name or 'none'}")
    if device == "cuda":
        if not torch.cuda.is_available():
            parser.error("CUDA requested but unavailable")
        torch.cuda.set_device(0)
        torch.backends.cuda.matmul.allow_tf32 = False
    if args.quick:
        mode = "quick"
    elif args.dc_calibrated:
        mode = "dc"
    elif args.auto_tier and device == "cuda" and not is_dc_fp64:
        mode = "lite"
    else:
        mode = "full"
    common = dict(device=device, stabilization=args.stabilization, method="pcn",
                  bridge_weight=float(args.bridge_weight), measure_every=2,
                  chunk_chains=args.chunk_chains)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    data = dict(environment=environment(device), quick=args.quick, mode=mode,
                stabilization=args.stabilization, bridge_weight=float(args.bridge_weight))
    if args.g is not None:
        data["richardson_fixed_g"] = args.g
    elif args.suite in ("all", "richardson"):
        data["ed_reference"] = str(REFERENCE.relative_to(ROOT))

    def save_outputs():
        for name, content in (
            ("a100_benchmark_results.json", json.dumps(data, indent=2, allow_nan=False) + "\n"),
            ("A100_BENCHMARK_REPORT.md", report(data)),
        ):
            path = args.out_dir / name
            _atomic_write_text(path, content)

    suites = {"throughput": throughput_suite, "richardson": richardson_suite,
              "large_sphere": large_sphere_suite}
    for suite in (suites.values() if args.suite == "all" else (suites[args.suite],)):
        def _checkpoint(rows, suite_name=suite.__name__):
            data[suite_name] = list(rows)
            save_outputs()

        options = {"fixed_g": args.g} if suite is richardson_suite else {}
        data[suite.__name__] = suite(common, mode, on_row=_checkpoint, **options)
        save_outputs()
        print(f"Saved {suite.__name__} to JSON and Markdown in {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
