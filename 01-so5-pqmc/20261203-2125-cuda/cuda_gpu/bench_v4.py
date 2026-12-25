"""Reproducible v3/v4 benchmark harness for the native CUDA engine (JSON output).

Parts (select with --parts, default all):
  cupti       CUPTI (torch.profiler, ProfilerActivity.CUDA) top-kernel tables for pure pCN
              sweeps: L=40, warmup=1, sweeps=1, bridge_weight=0.25, auto_tune_step=False,
              no correlators, at N=16 C=1024, N=24 C=512, N=32 C=512, N=48 C=256.
              An unprofiled run of the same shape is timed first (CUDA events) and also
              serves as warm-up.
  production  End-to-end production-shape throughput matched to the cpp_cpu "large_n_diag"
              tasks: g=1, dt=0.04, theta=ceil_grid(1.80*sqrt(N), 0.08), L=theta/dt,
              min_buffer=round(ceil_grid(0.75*sqrt(N), 0.04)/dt), pcn, bridge_weight=0.25,
              n_anchors=1, measure_every=2, tau steps [0,2,...,14], angular=False,
              multipoles=True, avg_spatial=True, auto_tune_step=True,
              step=round(min(0.92, 1.35/N**0.38*(0.05/dt)**0.25), 3), seed=777000+N,
              warmup=10, sweeps=40. Rates: chains*(warmup+sweeps)/wall ("incl. warmup") and
              chains*sweeps/wall ("retained"); wall is the synchronized run_cuda_gpu wall time
              including engine setup, warmup, measurements, transfers and summaries.

Telemetry: nvidia-smi sampled at 1 Hz during every run. ``utilization.gpu`` is reported as
"board utilization (fraction of the sample period during which a kernel was resident)". It
is NOT SM activity / occupancy and says nothing about how many SMs or pipes were busy.

FLOP rates are "estimated (algebraic count)": an operation-count model (``estimated_sweep_flops``,
taken from run_cuda_v2_physics_and_fp64.py) divided by measured CUDA-event / CUPTI time. They
are not hardware-counter measurements (ncu is unavailable: ERR_NVGPUCTRPERM).

Usage (from the repository root):
  python -B -m cuda_gpu.bench_v4 --label v3_baseline --output bench_v3.json
  python -B -m cuda_gpu.bench_v4 --parts production --only-n 16 --devices 0,1 --output scaling.json
"""
import argparse
import gc
import hashlib
import json
import math
import os
import platform
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
A100_PCIE_PEAKS_TFLOPS = dict(fp64_dmma_tensor=19.5, fp64_fma_scalar=9.7)
CUPTI_CASES = ((16, 1024), (24, 512), (32, 512), (48, 256))
TAUS = [0, 2, 4, 6, 8, 10, 12, 14]
DEFAULT_PROD = {16: (512, 1024, 192), 24: (512, 192), 32: (512, 192), 48: (256, 192)}


# ----------------------------------------------------------------------------- settings
def ceil_grid(x, h):
    return math.ceil(round(x / h, 9)) * h


def production_settings(n, dt=0.04):
    """Exactly the cpp_cpu large_n_diag task formula (coordinator-specified)."""
    theta = round(ceil_grid(1.80 * math.sqrt(n), 0.08), 10)
    slices = int(round(theta / dt))
    min_buffer = int(round(ceil_grid(0.75 * math.sqrt(n), 0.04) / dt))
    step = round(min(0.92, 1.35 / n**0.38 * (0.05 / dt) ** 0.25), 3)
    return dict(n=n, g=1.0, dt=dt, theta=theta, slices=slices, min_buffer=min_buffer, step=step,
                seed=777000 + n, method="pcn", bridge_weight=0.25, n_anchors=1, measure_every=2,
                correlator_tau_steps=list(TAUS), angular=False, multipoles=True, avg_spatial=True,
                auto_tune_step=True)


# ----------------------------------------------------------------------------- FLOP model
def estimated_sweep_flops(n, L, C, bw=0.25):
    """Estimated (algebraic count) FP64 FLOPs of one pure pCN sweep, split (DMMA-path, scalar-path).

    Copied from run_cuda_v2_physics_and_fp64.py::exact_sweep_flops (renamed: it is an operation
    count model, not a measurement). Complex (MxK)(KxN) GEMM = 8 M N K real FLOPs. Excludes
    correlator/measurement work and certificate arithmetic. Includes a legacy nominal SVD term
    even on Neumann hits; not a count of instructions actually executed. Omits Pade-degree selection
    (it assumes Pade-13 with 6 GEMMs for every exponential).
    """
    d = 2 * n
    n3, d3 = n ** 3, d ** 3
    branches = 3 if bw > 0 else 1
    expm_gemm = 6 * 8 * d3 * C
    expm_lu = (8.0 / 3.0 + 8.0) * d3 * C
    prop_gemm_avg = 0.5 * (1 + branches) * 64 * n3 * C
    ovlp_gemm = 32 * branches * n3 * C
    svd_flops = (32.0 / 3.0) * n3 * (2 * branches * C)
    tr_mult = (1 + branches) * C
    if n > 16:
        tr_dmma, tr_scalar = 264 * n3, (33.3333 + 8.0 / 3.0) * n3
        expm_dmma, expm_scalar, chk_dmma, chk_scalar = expm_gemm, expm_lu, 64 * n3 * C, 0.0
    else:
        tr_dmma, tr_scalar = 0.0, (64 + 80.0 / 3.0 + 64 + 64 + 32 + 8.0 / 3.0 + 16 + 8 + 32) * n3
        expm_dmma, expm_scalar, chk_dmma, chk_scalar = 0.0, expm_gemm + expm_lu, 0.0, 64 * n3 * C
    per_slice_dmma = expm_dmma + prop_gemm_avg + ovlp_gemm + tr_dmma * tr_mult + chk_dmma
    per_slice_scalar = expm_scalar + svd_flops + tr_scalar * tr_mult + chk_scalar
    end_dmma = (3 * 16 + 32 + 64) * n3 * C + (256 * n3 * C if (branches > 1 and n > 16) else 0.0)
    end_scalar = 256 * n3 * C if (branches > 1 and n <= 16) else 0.0
    return L * per_slice_dmma + end_dmma, L * per_slice_scalar + end_scalar


# ----------------------------------------------------------------------------- telemetry
class Telemetry:
    """1 Hz nvidia-smi sampler (all GPUs visible to nvidia-smi)."""
    QUERY = "index,uuid,utilization.gpu,utilization.memory,power.draw,clocks.sm,clocks.mem,memory.used,temperature.gpu"

    def __init__(self, period=1.0):
        self.period, self.samples, self._stop = period, [], threading.Event()
        self._t0 = None
        self._thread = None

    def _poll(self):
        while not self._stop.is_set():
            t = time.perf_counter() - self._t0
            try:
                out = subprocess.check_output(
                    ["nvidia-smi", f"--query-gpu={self.QUERY}", "--format=csv,noheader,nounits"],
                    text=True, timeout=5.0)
                for line in out.strip().splitlines():
                    p = [x.strip() for x in line.split(",")]

                    def f(x):
                        try:
                            return float(x)
                        except ValueError:
                            return None
                    self.samples.append(dict(
                        t_s=round(t, 3), index=int(p[0]), uuid=p[1],
                        board_util_pct_kernel_resident=f(p[2]), mem_controller_util_pct=f(p[3]),
                        power_w=f(p[4]), sm_clock_mhz=f(p[5]), mem_clock_mhz=f(p[6]),
                        mem_used_mib=f(p[7]), temp_c=f(p[8])))
            except Exception as exc:  # telemetry must never break a benchmark
                self.samples.append(dict(t_s=round(t, 3), error=repr(exc)))
            self._stop.wait(self.period)

    def __enter__(self):
        self._t0 = time.perf_counter()
        self._thread = threading.Thread(target=self._poll, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, *exc):
        self._stop.set()
        self._thread.join(10.)

    def summary(self):
        good = [s for s in self.samples if "error" not in s]
        out = dict(sample_period_s=self.period, n_samples=len(good),
                   note=("board_util_pct_kernel_resident = nvidia-smi utilization.gpu: percent of the "
                         "sample period during which one or more kernels was resident on the GPU. "
                         "It is NOT SM activity or occupancy."),
                   per_gpu={}, samples=self.samples)
        for idx in sorted({s["index"] for s in good}):
            rows = [s for s in good if s["index"] == idx]
            agg = {}
            for k in ("board_util_pct_kernel_resident", "mem_controller_util_pct", "power_w",
                      "sm_clock_mhz", "mem_used_mib", "temp_c"):
                v = np.array([r[k] for r in rows], float)
                v = v[np.isfinite(v)]
                agg[k] = dict(mean=float(v.mean()) if v.size else None,
                              max=float(v.max()) if v.size else None)
            agg["uuid"] = rows[0]["uuid"]
            out["per_gpu"][str(idx)] = agg
        return out


# ----------------------------------------------------------------------------- metadata
def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def environment(label):
    import torch
    from cuda_gpu import CudaEngine
    e = CudaEngine(5, 1.0, 0.04, device=0)
    srcs = sorted(p for p in HERE.iterdir() if p.suffix in (".cu", ".cuh", ".h") or p.name == "Makefile")
    try:
        smi = subprocess.check_output(["nvidia-smi", "--query-gpu=index,name,uuid,driver_version,power.limit,"
                                       "clocks.max.sm,memory.total", "--format=csv,noheader"],
                                      text=True, timeout=10).strip().splitlines()
    except Exception as exc:
        smi = [repr(exc)]
    return dict(
        label=label, host=socket.gethostname(), date=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        python=sys.version.split()[0], numpy=np.__version__, torch=torch.__version__,
        platform=platform.platform(), cuda_visible_devices=os.environ.get("CUDA_VISIBLE_DEVICES"),
        device_name=e.info.name.decode(), compute_capability=f"{e.info.major}.{e.info.minor}",
        sms=int(e.info.sms), vram_gib=e.info.total_bytes / 1024**3, nvidia_smi=smi,
        lib_sha256=_sha256(HERE / "libdqcp_cuda.so"),
        sources_sha256={p.name: _sha256(p) for p in srcs},
        env={k: os.environ.get(k) for k in ("DQCUDA_GRAPHS", "DQCUDA_PCN_CACHE", "OMP_NUM_THREADS",
                                            "OPENBLAS_NUM_THREADS")},
        peaks_tflops_reference=A100_PCIE_PEAKS_TFLOPS)


# ----------------------------------------------------------------------------- CUPTI part
def _self_us(evt):
    return float(getattr(evt, "self_device_time_total", getattr(evt, "self_cuda_time_total", 0.0)))


def pure_sweep_kwargs(n, C, L=40, seed=None):
    return dict(n=n, g=1.0, theta=L * 0.04, slices=L, warmup=1, sweeps=1, chains=C,
                seed=250 + n if seed is None else seed, step=0.2, method="pcn", bridge_weight=0.25,
                correlator_tau_steps=None, angular=True, multipoles=True, auto_tune_step=False,
                device="cuda:0")


def cupti_case(n, C, top=25):
    import torch
    from torch.profiler import ProfilerActivity, profile
    from cuda_gpu import run_cuda_gpu
    L = 40
    kw = pure_sweep_kwargs(n, C, L)
    gc.collect()
    torch.cuda.synchronize()
    with Telemetry() as tel:
        t0 = time.perf_counter()
        timed = run_cuda_gpu(**kw)
        torch.cuda.synchronize()
        wall_unprof = time.perf_counter() - t0
    gc.collect()
    torch.cuda.synchronize()
    with profile(activities=[ProfilerActivity.CUDA]) as prof:
        r = run_cuda_gpu(**kw)
        torch.cuda.synchronize()
    evts = sorted((event for event in prof.key_averages() if event.device_type.name == 'CUDA'),
                  key=_self_us, reverse=True)
    total_us = sum(_self_us(e) for e in evts)
    if not math.isfinite(total_us) or total_us <= 0:
        raise RuntimeError("no usable CUPTI device time; refusing to report a profile")
    kernels = [dict(name=e.key, self_device_ms=_self_us(e) / 1e3, pct=100 * _self_us(e) / max(total_us, 1.),
                    calls=int(e.count)) for e in evts[:top]]
    gemm_us = sum(_self_us(e) for e in evts if ("gemm" in e.key.lower() and "transport_small" not in e.key))
    sweeps_total = 2  # warmup + sweeps
    slice_ms = timed["slice_update_ms_per_chain"]
    gpu_slice_s = slice_ms * sweeps_total * L * C / 1e3
    dmma, scal = estimated_sweep_flops(n, L, C)
    est = (dmma + scal) * sweeps_total
    row = dict(
        n=n, chains=C, slices=L, warmup=1, sweeps=1, bridge_weight=0.25, dt=0.04,
        wall_s_unprofiled=wall_unprof, wall_s_profiled=r["wall_seconds"],
        slice_update_ms_per_chain_cuda_events=slice_ms,
        slice_update_ms_per_chain_profiled=r["slice_update_ms_per_chain"],
        cupti_total_device_s=total_us / 1e6, cupti_unique_kernels=len(evts),
        cupti_gemm_like_device_s=gemm_us / 1e6, top_kernels=kernels,
        certificate_counts=r.get("certificate_counts"), chunk_chains=r["chunk_chains"],
        peak_cuda_mem_mib=r["peak_cuda_mem_mib"],
        estimated_flops_algebraic_count=dict(
            note="estimated (algebraic count); not a hardware-counter measurement",
            per_sweep_dmma_path=dmma, per_sweep_scalar_path=scal,
            tflops_vs_cuda_event_slice_time=est / gpu_slice_s / 1e12 if gpu_slice_s > 0 else None,
            tflops_vs_cupti_total=est / (total_us / 1e6) / 1e12 if total_us > 0 else None),
        telemetry=tel.summary())
    print(f"\n=== CUPTI N={n} C={C} L={L} w=1 s=1 (events slice={slice_ms:.6f} ms/chain, "
          f"CUPTI total={total_us/1e6:.4f} s, wall={wall_unprof:.3f} s) ===", flush=True)
    for k in kernels[:18]:
        print(f"  {k['self_device_ms']:9.3f} ms ({k['pct']:5.2f}%) calls={k['calls']:6d} | {k['name'][:110]}",
              flush=True)
    return row


# ----------------------------------------------------------------------------- production part
def production_case(n, C, warmup, sweeps, devices=None):
    import torch
    from cuda_gpu import run_cuda_gpu
    s = production_settings(n)
    kw = dict(s)
    kw.pop("dt")
    gc.collect()
    torch.cuda.synchronize()
    with Telemetry() as tel:
        t0 = time.perf_counter()
        if devices:
            r = run_cuda_gpu(warmup=warmup, sweeps=sweeps, chains=C, devices=devices, **kw)
        else:
            r = run_cuda_gpu(warmup=warmup, sweeps=sweeps, chains=C, device="cuda:0", **kw)
        torch.cuda.synchronize()
        wall = time.perf_counter() - t0
    total = warmup + sweeps
    pairs = len(r["correlators"]["tau_steps"]) if isinstance(r.get("correlators"), dict) and \
        "tau_steps" in r["correlators"] else None
    row = dict(
        settings=dict(s, warmup=warmup, sweeps=sweeps, chains=C, devices=devices),
        wall_s=wall, ch_sw_per_s_incl_warmup=C * total / wall, ch_sw_per_s_retained=C * sweeps / wall,
        slice_update_ms_per_chain=r["slice_update_ms_per_chain"],
        correlator_ms_per_pair_per_chain=r["correlator_ms_per_pair_per_chain"],
        chunk_chains=r["chunk_chains"], peak_cuda_mem_mib=r["peak_cuda_mem_mib"],
        acceptance=r["acceptance"], tuned_step=r["tuned_step"],
        cross_slice_max_err=r["cross_slice_max_err"], idempotency_max_err=r["idempotency_max_err"],
        energy=r.get("energy"), energy_se=r.get("energy_se"),
        s0_iso=r.get("multipoles", {}).get("s0_iso"), certificate_counts=r.get("certificate_counts"),
        multi_gpu=r.get("multi_gpu"), n_tau=pairs, telemetry=tel.summary())
    print(f"  N={n:2d} L={s['slices']:3d} buf={s['min_buffer']:3d} C={C:4d} dev={devices or 0}: "
          f"wall={wall:8.2f}s  {row['ch_sw_per_s_incl_warmup']:8.2f} ch*sw/s incl.warmup  "
          f"{row['ch_sw_per_s_retained']:8.2f} retained  slice={row['slice_update_ms_per_chain']:.6f}ms "
          f"corr={row['correlator_ms_per_pair_per_chain']:.6f}ms acc={row['acceptance']:.3f} "
          f"board-util(kernel resident)={_util(row)}", flush=True)
    return row


def _util(row):
    g = row["telemetry"]["per_gpu"]
    return ",".join(f"{k}:{v['board_util_pct_kernel_resident']['mean']:.0f}%" for k, v in g.items()
                    if v["board_util_pct_kernel_resident"]["mean"] is not None) or "n/a"


def cpp_comparison(row, baseline):
    settings = row['settings']
    matches = [cpu for cpu in baseline if all(cpu[key] == settings[key] for key in
               ('n', 'theta', 'slices', 'min_buffer', 'warmup', 'sweeps'))]
    if not matches:
        return dict(status='no matching workload')
    if len(matches) != 1:
        raise ValueError('ambiguous CPU baseline for workload')
    cpu, = matches
    wall = cpu['wall_outer_s']
    if not math.isfinite(wall) or wall <= 0 or cpu['workers'] != 192 or cpu['chains'] != 192:
        raise ValueError('expected positive outer wall and 192 CPU workers/chains')
    ratios = {}
    for suffix, sweeps in [('retained', cpu['sweeps']), ('incl_warmup', cpu['warmup'] + cpu['sweeps'])]:
        key = 'ch_sw_per_s_' + suffix
        if not math.isclose(cpu[key], cpu['chains'] * sweeps / wall, rel_tol=1e-6):
            raise ValueError('inconsistent CPU outer-wall rate: ' + key)
        ratios[suffix] = row[key] / cpu[key]
    return dict(status='equal work' if settings['chains'] == cpu['chains'] else 'unequal chains: throughput only',
                gpu_over_cpu=ratios, cpu=cpu)


# ----------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--label", default="unlabelled")
    ap.add_argument("--output", required=True)
    ap.add_argument('--cpp-baseline', type=Path, help='192-worker matched large_n_diag JSON')
    ap.add_argument("--parts", default="cupti,production")
    ap.add_argument("--only-n", type=int, nargs="*", default=None)
    ap.add_argument("--prod-chains", default=None,
                    help="override production chain counts, e.g. '16:512,1024;48:256'")
    ap.add_argument("--warmup", type=int, default=10)
    ap.add_argument("--sweeps", type=int, default=40)
    ap.add_argument("--devices", default=None, help="comma list -> multi-GPU production runs")
    args = ap.parse_args(argv)
    parts = set(args.parts.split(","))
    devices = [int(x) for x in args.devices.split(",")] if args.devices else None
    if parts - {'production', 'cupti'} or args.warmup < 0 or args.sweeps < 1:
        ap.error('invalid parts or sweep counts')
    if devices and (min(devices) < 0 or len(set(devices)) != len(devices)):
        ap.error('scaling requires distinct nonnegative device ordinals')
    if args.cpp_baseline and args.cpp_baseline.resolve() == Path(args.output).resolve():
        ap.error('output must not overwrite the CPU baseline')
    baseline = json.loads(args.cpp_baseline.read_bytes()) if args.cpp_baseline else None
    prod = dict(DEFAULT_PROD)
    if args.prod_chains:
        prod = {int(k): tuple(int(c) for c in v.split(",")) for k, v in
                (item.split(":") for item in args.prod_chains.split(";"))}
    only = set(args.only_n) if args.only_n else None
    out = dict(schema="dqcp_cuda_bench_v4/1", meta=environment(args.label), cupti=[], production=[])
    out["meta"]["argv"] = sys.argv if argv is None else argv
    if args.cpp_baseline:
        out['meta']['cpp_baseline_sha256'] = _sha256(args.cpp_baseline)
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)

    def save():
        path.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n", encoding="utf-8")

    from cuda_gpu import run_cuda_gpu
    run_cuda_gpu(5, 1.0, 0.4, 10, 1, 1, 64, seed=1, step=0.2, bridge_weight=0.25,
                 auto_tune_step=False, device="cuda:0")  # library / context warm-up
    if "cupti" in parts:
        for n, C in CUPTI_CASES:
            if only is None or n in only:
                out["cupti"].append(cupti_case(n, C))
                save()
    if "production" in parts:
        print("\n=== PRODUCTION (cpp_cpu large_n_diag settings) ===", flush=True)
        for n in sorted(prod):
            if only is not None and n not in only:
                continue
            for C in prod[n]:
                control = None
                if devices and len(devices) > 1:
                    control = production_case(n, C, args.warmup, args.sweeps, devices[:1])
                    out['production'].append(control)
                    save()
                row = production_case(n, C, args.warmup, args.sweeps, devices)
                if control:
                    row['strong_scaling_vs_one_spawned_worker'] = control['wall_s'] / row['wall_s']
                for measured in [control, row] if control else [row]:
                    if baseline is not None:
                        comparison = cpp_comparison(measured, baseline)
                        measured['cpp_comparison'] = comparison
                        print('  GPU/CPU', comparison['status'], comparison.get('gpu_over_cpu', {}), flush=True)
                out['production'].append(row)
                save()
    save()
    print(f"\nwrote {path}", flush=True)


if __name__ == "__main__":
    main()
