"""Cross-platform resource telemetry, phase timing, and empirical scaling predictor.

Zero external dependencies beyond Python stdlib and NumPy. Works on both
Windows (Win32 API via ctypes with 64-bit HANDLE declarations) and Linux
(/proc/self/status, /proc/meminfo, resource.getrusage).
"""

from contextlib import contextmanager
import ctypes
import os
import platform
import sys
import threading
from time import perf_counter

import numpy as np

if sys.platform == "win32":
    import ctypes.wintypes as _wt

    class _PROCESS_MEMORY_COUNTERS(ctypes.Structure):
        _fields_ = [
            ("cb", _wt.DWORD),
            ("PageFaultCount", _wt.DWORD),
            ("PeakWorkingSetSize", ctypes.c_size_t),
            ("WorkingSetSize", ctypes.c_size_t),
            ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
            ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
            ("PagefileUsage", ctypes.c_size_t),
            ("PeakPagefileUsage", ctypes.c_size_t),
        ]

    class _MEMORYSTATUSEX(ctypes.Structure):
        _fields_ = [
            ("dwLength", _wt.DWORD),
            ("dwMemoryLoad", _wt.DWORD),
            ("ullTotalPhys", ctypes.c_ulonglong),
            ("ullAvailPhys", ctypes.c_ulonglong),
            ("ullTotalPageFile", ctypes.c_ulonglong),
            ("ullAvailPageFile", ctypes.c_ulonglong),
            ("ullTotalVirtual", ctypes.c_ulonglong),
            ("ullAvailVirtual", ctypes.c_ulonglong),
            ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
        ]

    _k32 = ctypes.windll.kernel32
    _k32.GetCurrentProcess.restype = _wt.HANDLE
    _k32.GetCurrentProcess.argtypes = []
    _k32.K32GetProcessMemoryInfo.argtypes = [_wt.HANDLE, ctypes.c_void_p, _wt.DWORD]
    _k32.K32GetProcessMemoryInfo.restype = _wt.BOOL
    _k32.GlobalMemoryStatusEx.argtypes = [ctypes.c_void_p]
    _k32.GlobalMemoryStatusEx.restype = _wt.BOOL
else:
    import resource as _resource


def process_memory_info():
    """Return current and peak process RSS plus system total/available RAM in bytes."""
    rss = 0
    peak_rss = 0
    commit = 0
    peak_commit = 0
    sys_total = 0
    sys_avail = 0

    if sys.platform == "win32":
        pmc = _PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(_PROCESS_MEMORY_COUNTERS)
        ok = _k32.K32GetProcessMemoryInfo(_k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb)
        if ok:
            rss = int(pmc.WorkingSetSize)
            peak_rss = int(pmc.PeakWorkingSetSize)
            commit = int(pmc.PagefileUsage)
            peak_commit = int(pmc.PeakPagefileUsage)
        ms = _MEMORYSTATUSEX()
        ms.dwLength = ctypes.sizeof(_MEMORYSTATUSEX)
        if _k32.GlobalMemoryStatusEx(ctypes.byref(ms)):
            sys_total = int(ms.ullTotalPhys)
            sys_avail = int(ms.ullAvailPhys)
    else:
        try:
            with open("/proc/self/status", "r", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("VmRSS:"):
                        rss = int(line.split()[1]) * 1024
                    elif line.startswith("VmHWM:"):
                        peak_rss = int(line.split()[1]) * 1024
                    elif line.startswith("VmSize:"):
                        commit = int(line.split()[1]) * 1024
                    elif line.startswith("VmPeak:"):
                        peak_commit = int(line.split()[1]) * 1024
        except OSError:
            pass
        ru = _resource.getrusage(_resource.RUSAGE_SELF)
        ru_bytes = int(ru.ru_maxrss) * (1024 if sys.platform.startswith("linux") else 1)
        peak_rss = max(peak_rss, ru_bytes)
        if rss == 0:
            rss = peak_rss
        try:
            with open("/proc/meminfo", "r", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("MemTotal:"):
                        sys_total = int(line.split()[1]) * 1024
                    elif line.startswith("MemAvailable:"):
                        sys_avail = int(line.split()[1]) * 1024
        except OSError:
            pass

    return {
        "rss_bytes": rss,
        "peak_rss_bytes": max(peak_rss, rss),
        "commit_bytes": commit,
        "peak_commit_bytes": max(peak_commit, commit),
        "sys_total_bytes": sys_total,
        "sys_avail_bytes": sys_avail,
    }


def cpu_time_info():
    """Return process and child CPU times in seconds."""
    t = os.times()
    user_s = float(t.user)
    sys_s = float(t.system)
    c_user = float(t.children_user)
    c_sys = float(t.children_system)
    return {
        "user_s": user_s,
        "system_s": sys_s,
        "children_user_s": c_user,
        "children_system_s": c_sys,
        "total_cpu_s": user_s + sys_s + c_user + c_sys,
        "self_cpu_s": user_s + sys_s,
    }


def host_hardware_info():
    """Return host identification and thread-control environment variables."""
    mem = process_memory_info()
    return {
        "hostname": platform.node(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "cpu_count_logical": os.cpu_count() or 1,
        "sys_total_gib": round(mem["sys_total_bytes"] / (1024.0 ** 3), 3),
        "sys_avail_gib": round(mem["sys_avail_bytes"] / (1024.0 ** 3), 3),
        "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
        "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
        "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS"),
    }


class PhaseTimer:
    """Accumulate wall-clock time and call counts per kernel phase."""

    def __init__(self):
        self._seconds = {}
        self._calls = {}

    @contextmanager
    def phase(self, name):
        t0 = perf_counter()
        try:
            yield
        finally:
            dt = perf_counter() - t0
            self._seconds[name] = self._seconds.get(name, 0.0) + dt
            self._calls[name] = self._calls.get(name, 0) + 1

    def add(self, name, seconds, calls=1):
        self._seconds[name] = self._seconds.get(name, 0.0) + float(seconds)
        self._calls[name] = self._calls.get(name, 0) + int(calls)

    def merge(self, other_dict):
        if not other_dict:
            return
        for name, item in other_dict.items():
            self._seconds[name] = self._seconds.get(name, 0.0) + float(item.get("seconds", 0.0))
            self._calls[name] = self._calls.get(name, 0) + int(item.get("calls", 0))

    def to_dict(self):
        total = sum(self._seconds.values())
        out = {}
        for name in sorted(self._seconds):
            sec = self._seconds[name]
            out[name] = {
                "seconds": round(sec, 6),
                "calls": int(self._calls[name]),
                "fraction": round(sec / total, 5) if total > 0 else 0.0,
            }
        return out


class ResourceMonitor:
    """Background daemon sampler tracking RSS, system memory, and CPU utilization."""

    def __init__(self, interval_sec=1.0, max_points=400):
        self.interval_sec = max(0.05, float(interval_sec))
        self.max_points = max(2, int(max_points))
        self._stop = threading.Event()
        self._thread = None
        self._t0 = 0.0
        self._cpu0 = None
        self._samples = []
        self._stride = 1
        self._last_sample = None
        self._total_samples = 0
        self._sum_rss = 0.0
        self._max_peak_rss = 0.0
        self._min_avail_gib = None
        self.summary = None

    def _record(self):
        now = perf_counter() - self._t0
        mem = process_memory_info()
        cpu = cpu_time_info()
        rss_mib = round(mem["rss_bytes"] / (1024.0 ** 2), 3)
        peak_mib = round(mem["peak_rss_bytes"] / (1024.0 ** 2), 3)
        avail_gib = round(mem["sys_avail_bytes"] / (1024.0 ** 3), 3)
        sample_idx = self._total_samples
        self._total_samples += 1
        self._sum_rss += rss_mib
        if peak_mib > self._max_peak_rss:
            self._max_peak_rss = peak_mib
        if avail_gib > 0.0 and (self._min_avail_gib is None or avail_gib < self._min_avail_gib):
            self._min_avail_gib = avail_gib
        entry = (
            round(now, 3),
            rss_mib,
            peak_mib,
            avail_gib,
            round(cpu["total_cpu_s"] - self._cpu0["total_cpu_s"], 4),
        )
        self._last_sample = entry
        # Power-of-two stride thinning preserves uniform full-span temporal coverage
        # without skewing retained points toward the tail.
        if sample_idx % self._stride == 0:
            self._samples.append(entry)
            if len(self._samples) > self.max_points:
                self._samples = self._samples[::2]
                self._stride *= 2

    def _loop(self):
        while not self._stop.wait(self.interval_sec):
            self._record()

    def __enter__(self):
        self._t0 = perf_counter()
        self._cpu0 = cpu_time_info()
        self._samples = []
        self._stride = 1
        self._last_sample = None
        self._total_samples = 0
        self._sum_rss = 0.0
        self._max_peak_rss = 0.0
        self._min_avail_gib = None
        self._record()
        self._stop.clear()
        self._thread = threading.Thread(target=self._loop, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=2.0)
        self._record()
        wall = max(perf_counter() - self._t0, 1e-9)
        cpu1 = cpu_time_info()
        mem1 = process_memory_info()
        d_user = (cpu1["user_s"] - self._cpu0["user_s"]) + (cpu1["children_user_s"] - self._cpu0["children_user_s"])
        d_sys = (cpu1["system_s"] - self._cpu0["system_s"]) + (cpu1["children_system_s"] - self._cpu0["children_system_s"])
        d_self = cpu1["self_cpu_s"] - self._cpu0["self_cpu_s"]
        d_total = max(0.0, d_user + d_sys)

        timeline = list(self._samples)
        if self._last_sample is not None and (not timeline or timeline[-1] != self._last_sample):
            if len(timeline) >= self.max_points:
                timeline[-1] = self._last_sample
            else:
                timeline.append(self._last_sample)

        peak_rss_final = max(self._max_peak_rss, mem1["peak_rss_bytes"] / (1024.0 ** 2))
        self.summary = {
            "wall_seconds": round(wall, 6),
            "cpu_user_seconds": round(max(0.0, d_user), 6),
            "cpu_system_seconds": round(max(0.0, d_sys), 6),
            "cpu_self_seconds": round(max(0.0, d_self), 6),
            "cpu_total_seconds": round(d_total, 6),
            "effective_cores": round(d_total / wall, 4),
            "peak_rss_mib": round(peak_rss_final, 3),
            "mean_rss_mib": round(self._sum_rss / max(1, self._total_samples), 3),
            "final_rss_mib": round(mem1["rss_bytes"] / (1024.0 ** 2), 3),
            "sys_total_gib": round(mem1["sys_total_bytes"] / (1024.0 ** 3), 3),
            "sys_min_avail_gib": round(self._min_avail_gib, 3) if self._min_avail_gib is not None else None,
            "samples_count": int(self._total_samples),
            "timeline_columns": ["elapsed_s", "rss_mib", "peak_rss_mib", "sys_avail_gib", "cpu_total_s"],
            "timeline": timeline,
        }
        return False


def theoretical_state_mib(n, slices, chains_per_worker=1, n_channels=4):
    """Heuristic working-set scale (MiB) assuming 4 active channels and correlator QR buffers."""
    fields_bytes = slices * chains_per_worker * (n * n * n_channels) * 8
    layers_bytes = slices * chains_per_worker * (2 * n) * (2 * n) * 16
    qr_bases_bytes = 2 * (slices + 1) * chains_per_worker * (2 * n) * n * 16 * 2
    t_factors_bytes = 2 * slices * chains_per_worker * n * n * 16
    band_tables_bytes = (n ** 3) * 8 * 3 + (2 * n ** 3 // 3) * 40
    return (fields_bytes + layers_bytes + qr_bases_bytes + t_factors_bytes + band_tables_bytes) / (1024.0 ** 2)


def _fit_nonneg_poly(ns, ys, powers):
    """Weighted least-squares fit of sum_p c_p * n^p with nonnegativity clamp."""
    ns = np.asarray(ns, dtype=float)
    ys = np.asarray(ys, dtype=float)
    n_distinct = len(np.unique(ns))
    underdetermined = n_distinct < len(powers)
    design = np.column_stack([ns ** p for p in powers])
    weights = 1.0 / np.maximum(ys, 1e-6)
    a = design * weights[:, None]
    b = ys * weights
    coeffs, _, _, _ = np.linalg.lstsq(a, b, rcond=None)
    if np.any(coeffs < 0):
        from scipy.optimize import nnls
        coeffs, _ = nnls(a, b)
    pred = design @ coeffs
    rel_err = np.abs(pred - ys) / np.maximum(ys, 1e-9)
    return {
        "powers": list(powers),
        "coeffs": [float(c) for c in coeffs],
        "n_distinct_sizes": int(n_distinct),
        "underdetermined": bool(underdetermined),
        "max_rel_error": float(np.max(rel_err)),
        "rms_rel_error": float(np.sqrt(np.mean(rel_err ** 2))),
    }


def _eval_poly(fit, n):
    return float(sum(c * (float(n) ** p) for c, p in zip(fit["coeffs"], fit["powers"])))


def fit_scaling_model(rows):
    """Fit empirical per-slice update time, correlator time, and worker RSS from benchmark rows."""
    if len(rows) < 3:
        raise ValueError("need at least 3 benchmark rows to fit scaling model")
    by_method = {}
    for row in rows:
        by_method.setdefault(row["method"], []).append(row)

    warnings = []
    slice_fits = {}
    for method, mrows in by_method.items():
        ns = [r["n"] for r in mrows]
        ts = [r["slice_update_ms_per_chain"] for r in mrows]
        fit_m = _fit_nonneg_poly(ns, ts, (0, 2, 3))
        if fit_m["underdetermined"]:
            warnings.append(
                f"slice_update fit for method '{method}' has only {fit_m['n_distinct_sizes']} distinct N (< 3)"
            )
        slice_fits[method] = fit_m

    ns_all = [r["n"] for r in rows]
    eq_ms = [r["equal_measure_ms_per_chain"] for r in rows]
    eq_fit = _fit_nonneg_poly(ns_all, eq_ms, (0, 2, 3))
    if eq_fit["underdetermined"]:
        warnings.append(f"equal_measure fit has only {eq_fit['n_distinct_sizes']} distinct N (< 3)")

    corr_rows = [r for r in rows if r.get("correlator_ms_per_tau_per_chain", 0.0) > 0]
    corr_fit = None
    if len(corr_rows) >= 3:
        n_distinct_c = len(set(int(r["n"]) for r in corr_rows))
        powers_c = (0, 2, 3, 4) if n_distinct_c >= 4 else (0, 2, 3)
        corr_fit = _fit_nonneg_poly(
            [r["n"] for r in corr_rows],
            [r["correlator_ms_per_tau_per_chain"] for r in corr_rows],
            powers_c,
        )
        if corr_fit["underdetermined"]:
            warnings.append(
                f"correlator fit has only {corr_fit['n_distinct_sizes']} distinct N (< {len(powers_c)})"
            )

    state_mibs = np.array([
        theoretical_state_mib(r["n"], r["slices"], r.get("chains_per_worker", 1))
        for r in rows
    ], dtype=float)
    rss_mibs = np.array([r["worker_peak_rss_mib"] for r in rows], dtype=float)
    design_m = np.column_stack([np.ones(len(rows)), state_mibs])
    if float(np.ptp(state_mibs)) <= 1e-12 or int(np.linalg.matrix_rank(design_m)) < 2:
        warnings.append("rank_deficient_rss_fit: training rows share identical theoretical state size")
        m_coeffs = np.array([float(np.mean(rss_mibs)), 0.0], dtype=float)
    else:
        from scipy.optimize import nnls
        m_coeffs, _ = nnls(design_m, rss_mibs)
    raw_mult = float(m_coeffs[1])
    clamped_mult = float(max(raw_mult, 1.5))
    if raw_mult < 1.5:
        warnings.append(f"rss_state_multiplier_clamped_to_1.5 (raw={raw_mult:.4g})")

    return {
        "slice_update_ms_per_chain": slice_fits,
        "equal_measure_ms_per_chain": eq_fit,
        "correlator_ms_per_tau_per_chain": corr_fit,
        "worker_rss_mib_linear": {
            "base_mib": float(m_coeffs[0]),
            "raw_state_multiplier": raw_mult,
            "state_multiplier": clamped_mult,
            "multiplier_clamped": bool(raw_mult < 1.5),
        },
        "n_training_rows": len(rows),
        "training_ns": sorted(set(int(r["n"]) for r in rows)),
        "fit_warnings": warnings,
    }


def predict_resources(model, *, n, slices, warmup, sweeps, chains, workers,
                      n_taus=0, n_anchors=1, measure_every=1, method="mala",
                      correlator_tau_steps=None, min_buffer=0,
                      core_speed_factor=1.0, parallel_overhead=1.08):
    """Predict heuristic wall time, core-hours, and memory on target machine from fitted model.

    Pass `correlator_tau_steps` for exact reflection-symmetric pair counts (odd lags
    evaluate an even number of reflected pairs); omitting it uses nominal `n_taus * n_anchors`.
    """
    pred_warnings = list(model.get("fit_warnings", []))
    if method not in model["slice_update_ms_per_chain"]:
        raise ValueError(
            f"method '{method}' not present in fitted scaling model "
            f"(available: {sorted(model['slice_update_ms_per_chain'].keys())})"
        )
    slice_fit = model["slice_update_ms_per_chain"][method]

    if correlator_tau_steps is not None:
        from .correlators import build_time_pairs
        _, sm = build_time_pairs(slices, correlator_tau_steps, n_anchors=n_anchors, min_buffer=min_buffer)
        effective_pairs = sum(len(ps) for ps in sm.values())
        eff_n_taus = len(sm)
    else:
        effective_pairs = int(n_taus) * int(n_anchors)
        eff_n_taus = int(n_taus)

    t_slice_ms = _eval_poly(slice_fit, n) / core_speed_factor
    t_eq_ms = _eval_poly(model["equal_measure_ms_per_chain"], n) / core_speed_factor
    if effective_pairs > 0:
        if model.get("correlator_ms_per_tau_per_chain") is None:
            pred_warnings.append("correlator cost model unavailable; correlator time omitted (0.0)")
            t_corr_tau_ms = 0.0
        else:
            t_corr_tau_ms = _eval_poly(model["correlator_ms_per_tau_per_chain"], n) / core_speed_factor
    else:
        t_corr_tau_ms = 0.0

    total_sweeps_per_chain = warmup + sweeps
    n_corr_meas = (sweeps + measure_every - 1) // measure_every if effective_pairs > 0 else 0
    sweep_update_s = (total_sweeps_per_chain * slices * t_slice_ms) / 1000.0
    equal_meas_s = (sweeps * t_eq_ms) / 1000.0
    corr_meas_s = (n_corr_meas * effective_pairs * t_corr_tau_ms) / 1000.0
    single_chain_s = sweep_update_s + equal_meas_s + corr_meas_s

    chains_per_worker = int(np.ceil(chains / max(1, workers)))
    wall_s = single_chain_s * chains_per_worker * parallel_overhead
    total_core_s = single_chain_s * chains

    rss_model = model["worker_rss_mib_linear"]
    est_worker_rss_mib = rss_model["base_mib"] + rss_model["state_multiplier"] * theoretical_state_mib(
        n, slices, chains_per_worker=chains_per_worker
    )
    active_workers = min(workers, chains)
    agg_rss_gib = (est_worker_rss_mib * active_workers + 128.0) / 1024.0

    return {
        "n": int(n),
        "slices": int(slices),
        "warmup": int(warmup),
        "sweeps": int(sweeps),
        "chains": int(chains),
        "workers": int(active_workers),
        "chains_per_worker": int(chains_per_worker),
        "method": method,
        "n_taus": int(eff_n_taus),
        "n_anchors": int(n_anchors),
        "effective_pairs_per_meas": int(effective_pairs),
        "measure_every": int(measure_every),
        "t_slice_ms_per_chain": round(t_slice_ms, 4),
        "t_eq_ms_per_chain": round(t_eq_ms, 4),
        "t_corr_tau_ms_per_chain": round(t_corr_tau_ms, 4),
        "single_chain_seconds": round(single_chain_s, 3),
        "predicted_wall_seconds": round(wall_s, 2),
        "predicted_wall_minutes": round(wall_s / 60.0, 2),
        "predicted_core_hours": round(total_core_s / 3600.0, 4),
        "predicted_worker_rss_mib": round(est_worker_rss_mib, 2),
        "predicted_aggregate_rss_gib": round(agg_rss_gib, 3),
        "warnings": pred_warnings,
    }
