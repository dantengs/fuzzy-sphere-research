"""Compare native block2 contractions on the same live two-root operators.

Open N=7,8 only via perf_central. No sampled invocation enters the timings.
"""
import ctypes
import signal
from pathlib import Path
from time import perf_counter

import numpy as np

def registry_budget(n):
    return {7:32, 8:128}[n] << 20


def providers(*, band=False, xsmm=False, n=7):
    """Load only in a private open test process before importing block2."""
    import sys
    if "block2" in sys.modules:
        raise RuntimeError("already initialized")
    from scipy.linalg import blas  # loads the wheel's LP64 OpenBLAS
    libs = {p.split()[-1] for p in Path("/proc/self/maps").read_text().splitlines()
            if "/scipy.libs/libopenblas" in p}
    if len(libs) != 1:
        raise RuntimeError(libs)
    ob = ctypes.CDLL(libs.pop())
    if ob.openblas_get_num_threads() != 1:
        raise ValueError("OpenBLAS must be single-threaded")
    bridge = ctypes.CDLL(str(Path("gemm.so").resolve()), mode=ctypes.RTLD_GLOBAL)
    bridge.perf_provider.argtypes = (ctypes.c_void_p, ctypes.c_int)
    bridge.perf_provider.restype = None
    bridge.perf_counts.restype = ctypes.POINTER(ctypes.c_ulonglong)
    bridge.perf_provider(ob.dgemm_, 0)
    import block2
    mkl = ctypes.CDLL("libmkl_intel_lp64.so.2")
    if mkl.MKL_Get_Max_Threads() != 1:
        raise ValueError("MKL must be single-threaded")
    bridge.perf_provider(mkl.dgemm, 0)
    if band or xsmm:
        bridge.perf_set_band.argtypes = (ctypes.c_void_p, ctypes.c_void_p)
        bridge.perf_set_band.restype = None
        bridge.perf_selected.restype = ctypes.POINTER(ctypes.c_ulonglong)
    if xsmm:
        bridge.registry_limit = registry_budget(n)
        bridge.perf_registry.argtypes = (ctypes.POINTER(ctypes.c_size_t),)
        bridge.perf_registry.restype = ctypes.c_size_t
        bridge.libxsmm_get_target_arch.restype = ctypes.c_char_p
        print("LIBXSMM", bridge.libxsmm_get_target_arch().decode(), registry(bridge))
        bridge.perf_set_band(mkl.dgemm, bridge.perf_xsmm)
        return bridge, mkl.dgemm, bridge.perf_xsmm
    if band:
        import hashlib
        lib = Path("libblis-mt.so.5.2.0").resolve()
        with lib.open("rb") as stream:
            sha = hashlib.sha256()
            for piece in iter(lambda: stream.read(65536), b""):
                sha.update(piece)
        if sha.hexdigest() != "0585b296a87198aa9cd1b653c9647edd2c12030348357728b92828153e691893":
            raise ValueError("expected the tested AOCL-BLAS 5.2 LP64 build")
        amd = ctypes.CDLL(str(lib), mode=ctypes.RTLD_LOCAL)
        amd.bli_init.restype = None
        amd.bli_init()
        amd.bli_arch_string.restype = ctypes.c_char_p
        amd.bli_thread_get_num_threads.restype = ctypes.c_int64
        if (amd.bli_arch_string(amd.bli_arch_query_id()) != b"zen5"
                or amd.bli_info_get_blas_int_type_size() != 32
                or amd.bli_thread_get_num_threads() != 1):
            raise ValueError("requires single-threaded Zen 5 AOCL LP64")
        bridge.blis_handle = amd
        bridge.perf_set_band(mkl.dgemm, amd.dgemm_)
        return bridge, mkl.dgemm, bridge.perf_band
    return bridge, mkl.dgemm, ob.dgemm_


def selected(bridge, *, reasons=False):
    data = np.ctypeslib.as_array(bridge.perf_selected(), shape=(128, 8))
    return data[:, :8 if reasons else 2].sum(axis=0).tolist()


def registry(bridge):
    count = ctypes.c_size_t()
    size = bridge.perf_registry(ctypes.byref(count))
    if size > bridge.registry_limit:
        raise MemoryError(f"LIBXSMM registry {size} bytes")
    return dict(kernels=count.value, registry_bytes=size)


def mkl_samples(mv, x):
    """glibc profil, process CPU sampling. Keep MKL file offsets, never runtime addresses."""
    regions = []
    for line in Path("/proc/self/maps").read_text().splitlines():
        fields = line.split()
        if len(fields) == 6 and "x" in fields[1] and "/libmkl_" in fields[5]:
            lo, hi = (int(s, 16) for s in fields[0].split("-"))
            regions.append((lo, hi, int(fields[2], 16), Path(fields[5]).name))
    # Dispatch can load more libraries far from the initial mappings.
    groups = []
    for region in regions:
        if not groups or region[1]-groups[-1][0][0] > (256 << 20):
            groups.append([])
        groups[-1].append(region)
    if not groups or signal.getitimer(signal.ITIMER_PROF) != (0., 0.):
        raise RuntimeError("no MKL text or active CPU profiler")
    return {lib:row for g in groups for lib,row in sample_range(mv, x, g).items()}


def sample_range(mv, x, regions):
    base, stop = regions[0][0], regions[-1][1]
    hits = np.zeros((stop-base)//2, dtype=np.uint16)
    profil = ctypes.CDLL(None).profil
    profil.argtypes = (ctypes.c_void_p, ctypes.c_size_t, ctypes.c_size_t, ctypes.c_uint)
    prior = signal.signal(signal.SIGPROF, signal.SIG_IGN)
    try:
        if profil(hits.ctypes.data, hits.nbytes, base, 65536):
            raise RuntimeError("profil start")
        try:
            for _ in range(48):
                mv(x)
        finally:
            if profil(None, 0, 0, 0):
                raise RuntimeError("profil stop")
    finally:
        signal.signal(signal.SIGPROF, prior)
    result = {}
    for lo, hi, off, lib in regions:
        view = hits[(lo-base)//2:(hi-base)//2]
        hot = np.flatnonzero(view)
        hot = hot[np.argsort(-view[hot].astype(int))[:12]]
        result[lib] = dict(count=int(view.sum()),
                           hot=[[hex(off+2*int(i)), int(view[i])] for i in hot])
    return result


def compare(h, step, offset, backend=None, *, band=False, xsmm=False):
    from local_eigs import action, validate
    v = np.column_stack([w.data for w in h.ket])
    x = np.ascontiguousarray(v[:, 0])
    seq = h.tf.opf.seq
    with action(h) as mv:
        q = validate(mv, v)
        if not (max(q["residual"]) <= 1e-9 and q["gram"] <= 1e-7):
            raise ValueError("local root failure")
        out = dict(residual=q["residual"], gram=q["gram"])
        if step not in (0, 7, 8, 12, 17):
            return out
        ref = np.column_stack([mv(u) for u in v.T])
    samples = []
    if backend is not None:
        bridge, mkl, other = backend
        with action(h) as mv:
            before = selected(bridge, reasons=xsmm) if band or xsmm else None
            bridge.perf_provider(other if band or xsmm else mkl, 1)
            first = perf_counter()
            try:
                mv(x)
            finally:
                bridge.perf_provider(mkl, 0)
            if xsmm:
                out.update(first_seconds=perf_counter()-first, **registry(bridge))
            counts = np.ctypeslib.as_array(bridge.perf_counts(), shape=(128, 8)).copy()
            workers = counts[counts.sum(axis=1) > 0]
            if not len(workers):
                raise ValueError("missing DGEMM calls")
            out["by_worker"] = workers.tolist()
            if band or xsmm:
                delta = [a-b for a,b in zip(selected(bridge, reasons=xsmm), before)]
                out["selected"] = delta[:2]
                eligible = workers[:, [2, 6]].sum(axis=0).tolist()
                if xsmm:
                    if sum(delta[1:]) != eligible[1]:
                        raise ValueError("JIT and fallback must cover 17..64")
                    out["fallback_flops"] = dict(zip(
                        ("alpha","beta","trans_a","trans_b","volume","dispatch"), delta[2:]))
                if (band and out["selected"] != eligible or
                        any(a > b for a,b in zip(out["selected"],eligible))):
                    raise ValueError("route coverage mismatch")
    # Reverse order on successive bonds. Rebuild each queue so setup is explicit.
    for k in (0, 1, 1, 0):
        alternative = bool((k+offset+step) % 2)
        direct = alternative and backend is None
        start = perf_counter()
        with action(h, direct=direct) as mv:
            setup = perf_counter()-start
            if backend is not None:
                bridge.perf_provider(other if alternative else mkl, 0)
            got = np.column_stack([mv(u) for u in v.T])
            rel = np.linalg.norm(got-ref, axis=0)/np.maximum(1., np.linalg.norm(ref, axis=0))
            quality = validate(mv, v)
            if not (max(rel) <= 1e-10 and max(quality["residual"]) <= 1e-9):
                raise ValueError((direct, rel, quality))
            f0 = seq.cumulative_nflop
            t0 = perf_counter()
            for _ in range(5):
                mv(x)
            dt = (perf_counter()-t0)/5
            # block2 counts m*n*k for real DGEMM. One multiply and one add.
            flops = 2*(seq.cumulative_nflop-f0)/5
            if backend is not None:
                bridge.perf_provider(mkl, 0)
            samples.append(dict(direct=direct, openblas=alternative and backend is not None and not (band or xsmm),
                                band=band and alternative, xsmm=xsmm and alternative,
                                setup=setup, seconds=dt, flops=flops,
                                rel=rel.tolist(), residual=quality["residual"]))
    if step == 17 and backend is None:
        with action(h) as mv:
            mv(x)
            out["mkl"] = mkl_samples(mv, x)
    return dict(**out, samples=samples)
