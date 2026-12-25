"""Run the A100 FP64 projector benchmarks, or exercise the same workflow on CPU."""

import argparse
import json
import platform
import sys
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
from so5_sphere_qmc.torch_gpu import run_gpu


EPYC_REF = {8: (0.145, 1.14), 12: (0.202, 2.13), 16: (0.286, 3.47),
            24: (0.552, 9.63), 32: (0.989, 90.94), 48: (2.588, 360.41)}
BASELINE = {16: 0.1465, 24: 0.3735, 32: 0.6574}
REFERENCE = ROOT / "results/tcc_reference/tcc_unified_N5_12.json"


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
          f"(max log determinant error {result['cross_slice_max_err']:.2e})", flush=True)
    return dict(config=config, result=result)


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


def richardson_suite(common, mode, on_row=None):
    ed = json.loads(REFERENCE.read_text(encoding="utf-8"))["sizes"]
    rows = []
    sizes = [(5, 2.)] if mode == "quick" else [(5, 4.8), (8, 6.4), (12, 8.)]
    for n, theta in sizes:
        ref = ed[str(n)]
        meshes = []
        dts = (.10, .05) if mode == "quick" else ((.08, .04) if mode == "lite" else (.04, .02))
        for index, dt in enumerate(dts):
            stride = 2*(index+1)
            if mode == "quick":
                wu, sw, ch, n_anc, n_lags = 10, 16, 8, 3, 4
            elif mode == "lite":
                wu, sw, ch, n_anc, n_lags = 12, (28, 36)[index], (24 if n < 12 else 16), 2, 6
            elif mode == "dc":
                wu, sw, ch, n_anc, n_lags = 24, (64, 80)[index], 128, 3, 8
            else:
                wu, sw, ch, n_anc, n_lags = 200, (800, 1000)[index], 192, 3, 8
            meshes.append(task(f"Richardson N={n} dt={dt:g}", **common, n=n, g=ref["g_star"],
                               theta=theta, slices=round(theta/dt), warmup=wu,
                               sweeps=sw, chains=ch,
                               n_anchors=n_anc, seed=1000+10*n+index, step=init_step(n, dt),
                               correlator_tau_steps=[i*stride for i in range(n_lags)]))
        rich = richardson_extrapolate_dt(*(mesh["result"] for mesh in meshes))
        rows.append(dict(n=n, theta=theta, meshes=meshes, richardson=rich,
                         comparisons=compare_ed(rich, ref)))
        print(f"Completed N={n} Richardson extrapolation and ED comparison", flush=True)
        if on_row is not None:
            on_row(rows)
    return rows


def large_sphere_suite(common, mode, on_row=None):
    if mode == "quick":
        sizes = [(8, 4., 80)]
        ch, wu, sw = 4, 6, 8
    elif mode == "lite":
        sizes = [(16, 6.8, 136), (24, 8., 160)]
        ch, wu, sw = 16, 12, 28
    elif mode == "dc":
        sizes = [(16, 6.8, 136), (24, 8., 160), (32, 9.6, 192)]
        ch, wu, sw = 96, 20, 60
    else:
        sizes = [(16, 6.8, 136), (24, 8., 160), (32, 9.6, 192)]
        ch, wu, sw = 128, 150, 400
    rows = []
    for n, theta, slices in sizes:
        run = task(f"Large sphere N={n}", **common, n=n, g=1., theta=theta, slices=slices,
                   chains=ch, warmup=wu,
                   sweeps=sw, n_anchors=2, seed=2000+n, step=init_step(n, theta/slices),
                   correlator_tau_steps=list(range(8)))
        baseline = BASELINE.get(n)
        aniso = run["result"]["multipoles"]["so5_rel_anisotropy"]
        rows.append(dict(run=run, theta5_baseline=baseline,
                         difference=aniso-baseline if baseline is not None and aniso is not None else None))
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
        ns, chains, slices, wu, sw = list(EPYC_REF), 256, 60, 4, 12
    else:
        ns, chains, slices, wu, sw = list(EPYC_REF), 256, 100, 10, 40
    for n in ns:
        run = task(f"Throughput N={n}", **common, n=n, g=1., theta=5., slices=slices,
                   chains=chains, chunk_chains=128 if (n == 48 and chains > 128) else None,
                   warmup=wu, sweeps=sw, n_anchors=1, seed=3000+n, step=init_step(n, 5./slices),
                   correlator_tau_steps=list(range(0, 11, 2)))
        ratios = {}
        for key, ref in zip(("slice_update_ms_per_chain", "correlator_ms_per_pair_per_chain"), EPYC_REF[n]):
            unit = run["result"][key]
            ratios[key] = dict(epyc_worker_ms=ref, device_ms_per_chain=unit,
                               measured_batch_wall_ms=chains*unit,
                               speedup_vs_one_core=ref/unit,
                               speedup_vs_256_core_wall=ref/(256.0*unit))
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
    lines = ["# FP64 projector benchmark", "",
             f"{mode} on {env['device']}. PyTorch {env['torch_version']}, "
             f"CUDA {env['cuda_version'] or 'unavailable'}, GPU {env['gpu_name'] or 'unavailable'}, "
             f"VRAM {fmt(env['gpu_total_vram_gib'])} GiB."]
    ed_lines = ["", "## Richardson extrapolation and exact ED", "",
             "The anisotropy reference is zero by SO(5) symmetry. SEs are independent-mesh jackknife "
             "errors propagated through the extrapolation. A dash marks an unavailable estimate.", "",
             "| N | Θ | Quantity | Extrapolated | SE | ED | Difference | z | Fit status |",
             "|---:|---:|---|---:|---:|---:|---:|---:|---|"]
    for row in data.get("richardson_suite", []):
        for name, comp in row["comparisons"].items():
            vals = [fmt(comp[k]) for k in ("value", "se", "exact", "difference", "z")]
            ed_lines.append(f"| {row['n']} | {row['theta']} | {name} | " + " | ".join(vals)
                            + f" | {comp['status']} |")
    stability_lines = ["", "## Deep-projection stability", "",
              "| N | Θ | Relative anisotropy | SE | Job 22008 at Θ=5 | Difference | Max log-det error | Max projector error |",
              "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for row in data.get("large_sphere_suite", []):
        r = row["run"]["result"]
        mp = r["multipoles"]
        vals = [r["n"], r["theta"], mp["so5_rel_anisotropy"], mp["so5_rel_anisotropy_se"],
                row["theta5_baseline"], row["difference"], r["cross_slice_max_err"], r["idempotency_max_err"]]
        stability_lines.append("| " + " | ".join(map(fmt, vals)) + " |")
    lines += ["", "## Kernel throughput", "",
              "The EPYC references are worker milliseconds per chain. With one chain per core, "
              "256 ideal parallel cores finish a 256-chain operation in one worker time. "
              "Device ms/chain is synchronized batch wall time divided by chain count, including "
              "both sequential chunks at N=48. Thus the 256-chain kernel wall speedup is "
              "`EPYC worker ms / (256 × device ms/chain)`. The one-core throughput ratio is "
              "`EPYC worker ms / device ms/chain`. Both exclude initialization and statistical analysis. "
              "Quick runs measure eight chains and omit the 256-chain comparison.", "",
              "| N | Chains | Operation | EPYC ms/chain/core | Device ms/chain | Batch wall ms | vs 1 core | vs 256 cores | Peak CUDA MiB |",
              "|---:|---:|---|---:|---:|---:|---:|---:|---:|"]
    for row in data.get("throughput_suite", []):
        cfg = row["run"]["config"]
        for label, key in (("Slice update", "slice_update_ms_per_chain"),
                           ("Time pair", "correlator_ms_per_pair_per_chain")):
            vals = row["ratios"][key]
            lines.append(f"| {cfg['n']} | {cfg['chains']} | {label} | "
                         + " | ".join(fmt(vals[k]) for k in ("epyc_worker_ms", "device_ms_per_chain",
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
    parser.add_argument("--require-a100", action="store_true")
    parser.add_argument("--require-fp64-gpu", action="store_true")
    parser.add_argument("--auto-tier", action="store_true")
    parser.add_argument("--dc-calibrated", action="store_true")
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--out-dir", type=Path, default=ROOT/"results/gpu_a100_benchmark")
    args = parser.parse_args()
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
    common = dict(device=device, stabilization="udv", method="pcn", min_buffer=0, measure_every=2)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    data = dict(environment=environment(device), quick=args.quick, mode=mode,
                ed_reference=str(REFERENCE.relative_to(ROOT)))
    def save_outputs():
        for name, content in (
            ("a100_benchmark_results.json", json.dumps(data, indent=2, allow_nan=False) + "\n"),
            ("A100_BENCHMARK_REPORT.md", report(data)),
        ):
            path = args.out_dir / name
            pending = path.with_name(path.name + ".tmp")
            pending.write_text(content, encoding="utf-8")
            pending.replace(path)

    for suite in (throughput_suite, richardson_suite, large_sphere_suite):
        def _checkpoint(rows, suite_name=suite.__name__):
            data[suite_name] = list(rows)
            save_outputs()

        data[suite.__name__] = suite(common, mode, on_row=_checkpoint)
        save_outputs()
        print(f"Saved {suite.__name__} to JSON and Markdown in {args.out_dir}", flush=True)


if __name__ == "__main__":
    main()
