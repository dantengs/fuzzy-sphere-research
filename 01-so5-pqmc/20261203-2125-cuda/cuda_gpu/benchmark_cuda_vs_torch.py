"""Matched CUDA/PyTorch benchmarks, with failures retained in incremental JSON.

Examples (from repository root):
  python -m cuda_gpu.benchmark_cuda_vs_torch --suite smoke
  python -m cuda_gpu.benchmark_cuda_vs_torch --suite all --saturated

Random generators differ between backends. For N > 32 in scale/all suites,
PyTorch defaults to at most 16 chains; each backend's exact configuration is
recorded. Direct equal-workload speedups and per-chain normalized rates are
reported separately. Replay parity has its own tests.
"""
import argparse
import datetime
import gc
import json
from pathlib import Path
import time
import traceback


SCALE_N = (5, 8, 12, 16, 24, 32, 33, 48)
DEEP = ((5, 130), (8, 164), (12, 200), (16, 230), (48, 400))


def make_cases(args):
    sizes = [args.chains]
    if args.saturated:
        sizes += [1024, 2048]
    sizes = list(dict.fromkeys(sizes))
    shapes = []
    if args.suite == "smoke":
        shapes.append((5, 6, "smoke"))
    if args.suite in ("scale", "all"):
        shapes += [(n, args.slices, "scale") for n in SCALE_N]
    if args.suite in ("deep", "all"):
        shapes += [(n, depth, "deep") for n, depth in DEEP]
    for n, slices, suite in shapes:
        if getattr(args, "only_n", None) and n not in args.only_n:
            continue
        for chains in sizes:
            yield {
                "suite": suite,
                "configuration": dict(
                    n=n, g=args.g, theta=args.dt*slices, slices=slices,
                    warmup=args.warmup, sweeps=args.sweeps, chains=chains,
                    seed=args.seed, step=args.step, method=args.method,
                    stabilization="full_qr", device=args.device,
                    chunk_chains=args.chunk_chains, angular=True, multipoles=True,
                    correlator_tau_steps=sorted({0, max(1, slices//8), slices//4}),
                    measure_every=1, measure_offset=0, n_anchors=1,
                    min_buffer=0, avg_spatial=True, auto_tune_step=False,
                    bridge_weight=args.bridge_weight, bridge_theta0=.9, verify_j=True,
                ),
            }


def json_value(value):
    if hasattr(value, "tolist"):
        return value.tolist()
    if isinstance(value, dict):
        return {str(k): json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_value(v) for v in value]
    return value


def benchmark_one(backend, config, torch):
    gc.collect()
    torch.cuda.empty_cache()
    torch.cuda.synchronize(config["device"])
    torch.cuda.reset_peak_memory_stats(config["device"])
    before = torch.cuda.mem_get_info(config["device"])
    started = time.perf_counter()
    result = {"backend": backend, "configuration": dict(config),
              "requested_chains": config["chains"],
              "free_bytes_before": before[0], "total_bytes": before[1]}
    try:
        if backend == "cuda":
            from .wrapper import run_cuda_gpu
            run = run_cuda_gpu
        else:
            from so5_sphere_qmc.torch_gpu import run_gpu
            run = run_gpu
        raw = run(**config)
        torch.cuda.synchronize(config["device"])
        result.update(status="ok", wall_seconds=time.perf_counter()-started)
        result["retained_chain_sweeps_per_second"] = config["chains"]*config["sweeps"]/result["wall_seconds"]
        # Both returned phase times and synchronized end-to-end wall time are
        # retained: summaries/transfers must not silently disappear from totals.
        result["timings"] = {
            key: json_value(value) for key, value in raw.items()
            if any(token in key.lower() for token in ("seconds", "timing", "time_ms", "ms_per_chain"))
            or key == "correlator_ms_per_pair_per_chain"
            or key in ("times", "diagnostics")
        }
        result["chunk_metadata"] = {
            key: json_value(value) for key, value in raw.items()
            if "chunk" in key.lower() or "allocated_bytes" in key.lower() or key == "peak_cuda_mem_mib"
        }
        result["actual_chunk_chains"] = raw.get("chunk_chains", raw.get("actual_chunk_chains"))
        result["acceptance"] = json_value(raw.get("acceptance"))
        if "certificate_counts" in raw:
            result["certificate_counts"] = json_value(raw["certificate_counts"])
        result["cross_slice_max_err"] = json_value(raw.get("cross_slice_max_err"))
        result["idempotency_max_err"] = json_value(raw.get("idempotency_max_err"))
        del raw
    except Exception as exc:
        try:
            torch.cuda.synchronize(config["device"])
        except Exception:
            pass
        result.update(status="failed", wall_seconds=time.perf_counter()-started,
                      error_type=type(exc).__name__, error=str(exc), traceback=traceback.format_exc())
    result["torch_peak_allocated_bytes"] = torch.cuda.max_memory_allocated(config["device"])
    result["torch_peak_reserved_bytes"] = torch.cuda.max_memory_reserved(config["device"])
    # PyTorch allocator counters exclude native cudaMalloc; native allocation
    # totals are instead recorded in chunk_metadata/diagnostics when supplied.
    return result


def backend_configuration(case, args, backend):
    """Keep the smaller large-N Torch run explicit in the saved configuration."""
    config = dict(case["configuration"])
    if backend == "torch" and args.suite in ("scale", "all") and config["n"] > 32:
        config["chains"] = min(config["chains"], args.torch_large_chains)
        if config["chunk_chains"] is not None:
            config["chunk_chains"] = min(config["chunk_chains"], config["chains"])
    return config


def speedup_metrics(cuda, torch):
    """Separate matched-workload latency from unequal-chain normalization."""
    if cuda["status"] != "ok" or torch["status"] != "ok":
        return {"status": "unavailable_due_to_backend_failure"}
    cuda_chains = cuda["configuration"]["chains"]
    torch_chains = torch["configuration"]["chains"]
    equal = cuda_chains == torch_chains
    ratio = torch["wall_seconds"] / cuda["wall_seconds"]
    native_ms = cuda.get("timings", {}).get("slice_update_ms_per_chain")
    torch_ms = torch.get("timings", {}).get("slice_update_ms_per_chain")
    return {
        "status": "ok", "same_chain_count": equal,
        "cuda_chains": cuda_chains, "torch_chains": torch_chains,
        "direct_equal_workload_wall_speedup_torch_over_cuda": ratio if equal else None,
        "observed_wall_time_ratio_torch_over_cuda": ratio,
        "per_chain_normalized_wall_speedup_torch_over_cuda": ratio * cuda_chains / torch_chains,
        "slice_update_per_chain_speedup_torch_over_cuda": (
            torch_ms/native_ms if native_ms and torch_ms is not None else None
        ),
        "normalization_note": (
            "Per-chain rates include full run overhead and do not predict a matched-chain run."
            if not equal else "Both backends used the same number of chains."
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--suite", choices=("smoke", "scale", "deep", "all"), default="smoke")
    parser.add_argument("--saturated", action="store_true", help="also request 1024 and 2048 chains")
    parser.add_argument("--only-n", nargs="+", type=int, choices=SCALE_N,
                        help="benchmark only these sizes within the selected suite")
    parser.add_argument("--chains", type=int, default=256)
    parser.add_argument("--torch-large-chains", type=int, default=16,
                        help="maximum Torch chains for N > 32 in scale/all suites (default: 16)")
    parser.add_argument("--slices", type=int, default=32)
    parser.add_argument("--warmup", type=int, default=5)
    parser.add_argument("--sweeps", type=int, default=10)
    parser.add_argument("--dt", type=float, default=.02)
    parser.add_argument("--g", type=float, default=1.)
    parser.add_argument("--step", type=float, default=.2)
    parser.add_argument("--method", choices=("pcn", "mala"), default="pcn")
    parser.add_argument("--bridge-weight", type=float, default=.25)
    parser.add_argument("--seed", type=int, default=20261202)
    parser.add_argument("--device", default="cuda:0")
    parser.add_argument("--chunk-chains", type=int)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("benchmark_results.json"))
    args = parser.parse_args()
    if not any(make_cases(args)):
        parser.error("no sizes match this suite and --only-n")
    if args.chains < 2 or args.torch_large_chains < 2 or args.slices < 2 or args.slices % 2 or args.repeats < 1:
        parser.error("require chains >= 2, even slices >= 2, and repeats >= 1")
    report = {"created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "arguments": {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
              "records": [], "timing_note": "Wall times include summaries and transfers; native allocations are outside PyTorch memory counters."}

    def save():
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=True)+"\n", encoding="utf-8")

    try:
        import torch
        if not torch.cuda.is_available():
            raise RuntimeError("CUDA-capable PyTorch runtime is unavailable")
        props = torch.cuda.get_device_properties(args.device)
        report["device"] = dict(name=props.name, total_memory=props.total_memory,
                                capability=torch.cuda.get_device_capability(args.device),
                                torch_version=torch.__version__, torch_cuda=torch.version.cuda)
    except Exception as exc:
        report["environment_failure"] = dict(type=type(exc).__name__, error=str(exc))
        save()
        print(f"Benchmark unavailable: {exc}. Details: {args.output}")
        return 2
    # Alternate order across repetitions to reduce fixed order bias.
    for case in make_cases(args):
        for repeat in range(args.repeats):
            record = dict(case, repeat=repeat, backends={})
            report["records"].append(record)
            for backend in (("cuda", "torch") if repeat % 2 == 0 else ("torch", "cuda")):
                config = backend_configuration(case, args, backend)
                print(f"{backend}: N={config['n']} L={config['slices']} C={config['chains']}", flush=True)
                result = benchmark_one(backend, config, torch)
                record["backends"][backend] = result
                print(f"  {result['status']} {result['wall_seconds']:.3f}s", flush=True)
                save()
            a, b = (record["backends"][key] for key in ("cuda", "torch"))
            record["comparison"] = speedup_metrics(a, b)
            save()
    def show(value):
        return f"{value:.2f}x" if value is not None else "-"

    print("\n  N    L     C   Torch C    wall ms/C gain    update gain    matched wall")
    failed = False
    for row in report["records"]:
        comparison, cfg = row["comparison"], row["configuration"]
        torch_c = row["backends"]["torch"]["requested_chains"]
        prefix = f"{cfg['n']:3} {cfg['slices']:4} {cfg['chains']:5} {torch_c:9}"
        if comparison["status"] != "ok":
            print(prefix, "  failed (see JSON)")
            failed = True
            continue
        print(prefix,
              f"{show(comparison['per_chain_normalized_wall_speedup_torch_over_cuda']):>17}",
              f"{show(comparison['slice_update_per_chain_speedup_torch_over_cuda']):>14}",
              f"{show(comparison['direct_equal_workload_wall_speedup_torch_over_cuda']):>15}")
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
