"""ctypes interface to the standalone strict FP64 CUDA engine."""
import ctypes as ct
from pathlib import Path
from time import perf_counter

import numpy as np
from so5_sphere_qmc.afqmc import (
    _bridge_weight_log_scale, _make_unitary_bridges, _measurement_summary,
)
from so5_sphere_qmc.angular import summarize_angular, summarize_multipoles
from so5_sphere_qmc.banded import BandedChannels
from so5_sphere_qmc.contact_measure import ContactMeasurement
from so5_sphere_qmc.correlators import CorrelatorEstimator, build_time_pairs, summarize_correlators
from .corr_output import export

I, D, P, U = ct.c_int, ct.c_double, ct.c_void_p, ct.c_uint64
HERE = Path(__file__).resolve().parent


class Tables(ct.Structure):
    _fields_ = ([(k, I) for k in ("n", "channels", "modes", "quartets", "avg")]
                + [(k, D) for k in ("coupling", "generator_norm")]
                + [(k, P) for k in ("bands", "harm", "pair", "stress", "cw",
                                     "partner", "group", "quart", "pauli", "rotations")])


class Config(ct.Structure):
    _fields_ = ([(k, I) for k in ("slices", "chains", "warmup", "sweeps", "mala", "tune",
                                  "every", "offset", "npairs", "higher_order")]
                + [("pairs", P), ("bridge_weight", D), ("log_weight_shift", D),
                   ("seed", U), ("chain_offset", U)])


class IO(ct.Structure):
    _fields_ = [(k, P) for k in (
        "fields", "noise", "uniforms", "steps", "decisions", "step_history", "weights",
        "obs", "angular", "raw_pairs", "lag_sums", "time_sums", "weight_mantissa",
        "weight_exponent", "accepts", "diagnostics", "higher_raw_pairs", "higher_lag_sums",
    )]


class DeviceInfo(ct.Structure):
    _fields_ = ([("name", ct.c_char * 256)]
                + [(k, I) for k in ("device", "major", "minor", "sms")]
                + [("free_bytes", ct.c_size_t), ("total_bytes", ct.c_size_t)])


def _lib():
    lib = ct.CDLL(str(HERE / "libdqcp_cuda.so"))
    signatures = {
        "device_info": [I, ct.POINTER(DeviceInfo)], "expm": [I, I, P, P],
        "nextafter_up": [I, P, P], "ldexp": [I, P, P, P],
        "band": [ct.POINTER(Tables), I] + [P]*4, "svdvals": [I, I, P, P],
        "neumann": [I, I, P, P, P, P], "certificate_counts": [P, ct.POINTER(I)],
        "radius": [I, P, P, P], "transport": [I, I, I] + [P]*4,
        "join": [I, I] + [P]*4, "target": [ct.POINTER(Tables), I, I, I] + [P]*7,
        "qr": [I, I, P, P, P],
        "capacity": [ct.POINTER(Tables), ct.POINTER(Config), I, ct.POINTER(I)],
    }
    for mode in ("replay", "production"):
        signatures["run_" + mode] = [ct.POINTER(Tables), ct.POINTER(Config), ct.POINTER(IO)]

    def checked(reply, fn, args):
        if reply is not None:
            raise FloatingPointError(f"{fn.__name__}: {reply.decode('utf-8', 'replace')}")

    for name, signature in signatures.items():
        fn = getattr(lib, "dq_cuda_" + name)
        fn.argtypes, fn.restype, fn.errcheck = signature, ct.c_char_p, checked
    return lib


def _ptr(a):
    return None if a is None else a.ctypes.data


def _int(name, value, low):
    if (isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer))
            or not low <= int(value) <= 2147483647):
        raise ValueError(f"{name} must be an integer between {low} and INT_MAX")
    return int(value)


def _shape(val, shape, dtype=float):
    a = np.ascontiguousarray(val, dtype=dtype)
    if a.shape != shape:
        raise ValueError(f"expected shape {shape}, received {a.shape}")
    return a


def _matrix(a):
    """Pack independent matrices as Fortran-order, preserving all outer axes."""
    return np.ascontiguousarray(np.swapaxes(a, -1, -2), dtype=np.complex128)


def _square(a):
    a = np.asarray(a)
    if a.ndim not in (2, 3) or min(a.shape) < 1 or a.shape[-1] != a.shape[-2]:
        raise ValueError("expected a square matrix or batch of square matrices")
    return _matrix(a), (a.shape[0] if a.ndim == 3 else 1)


def _device(device):
    if device is None or str(device) == "cuda":
        return -1
    if isinstance(device, (int, np.integer)):
        return _int("device", device, 0)
    name = str(device)
    if name.startswith("cuda:") and name[5:].isdigit():
        return _int("device", int(name[5:]), 0)
    raise ValueError("the CUDA engine requires a CUDA device")


class CudaEngine:
    """Physics tables shared by unit-test entry points and the two native runners."""
    def __init__(self, n, g, dt, *, bridge_theta0=.9, avg_spatial=True, device=None):
        self.n = n = _int("n", n, 1)
        if not np.isfinite(bridge_theta0) or bridge_theta0 <= 0:
            raise ValueError("invalid bridge angle")
        self.dt, self.g = float(dt), float(g)
        self.lib = _lib()
        self.info = DeviceInfo()
        self.lib.dq_cuda_device_info(_device(device), ct.byref(self.info))
        self.ch = ch = BandedChannels(n, g, dt)
        self.contact = contact = ContactMeasurement(n, g)
        self.estimator = est = CorrelatorEstimator(n, g, avg_spatial=avg_spatial)
        harmonics = np.zeros((3, 3, n))
        for ell, modes in est.bands_by_l.items():
            for offset, vec in modes:
                harmonics[ell, offset, :len(vec)] = vec
        group = np.repeat(np.arange(3), [est.n_v0, est.n_v2, est.n_v4])
        values = [ch._f_pad, harmonics, est._p_val, est.stress_w, contact.weights,
                  est._b_for_a, group, contact.quartets.T, ch.pauli_generators,
                  _make_unitary_bridges(n, bridge_theta0)]
        self._tables_storage = [np.ascontiguousarray(x, dtype=dtype) for x, dtype in
                                zip(values, [float]*5 + [np.int32]*3 + [complex]*2)]
        self.tables = Tables(n, ch.n_channels, est.k_modes, len(contact.weights), bool(avg_spatial),
                             g, ch.generator_norm_bound, *map(_ptr, self._tables_storage))
        self._table = ct.byref(self.tables)

    def _select(self):
        # CUDA device selection is local to the calling host thread.
        self.lib.dq_cuda_device_info(self.info.device, ct.byref(self.info))

    def expm(self, matrices):
        self._select()
        a, b = _square(matrices)
        out = np.empty_like(a)
        self.lib.dq_cuda_expm(a.shape[-1], b, _ptr(a), _ptr(out))
        return out.swapaxes(-1, -2)

    def svdvals(self, matrices):
        self._select()
        a, b = _square(matrices)
        out = np.empty(a.shape[:-1])
        self.lib.dq_cuda_svdvals(a.shape[-1], b, _ptr(a), _ptr(out))
        return out

    def neumann(self, matrices, threshold):
        """Probe the fast path; True in the second result requests a full SVD."""
        self._select()
        a, batch = _square(matrices)
        thresholds = np.ascontiguousarray(np.broadcast_to(threshold, (batch,)), dtype=float)
        lower, fallback = np.empty(batch), np.empty(batch, np.int32)
        self.lib.dq_cuda_neumann(a.shape[-1], batch, *map(_ptr, (a, thresholds, lower, fallback)))
        return lower, fallback.astype(bool)

    def radius(self, a0, a2):
        self._select()
        x, y = np.broadcast_arrays(np.asarray(a0, float), np.asarray(a2, float))
        out = np.empty(x.shape)
        x, y = np.ascontiguousarray(x), np.ascontiguousarray(y)
        self.lib.dq_cuda_radius(out.size, *map(_ptr, (x, y, out)))
        return out

    def join(self, overlap, scale, left_radius, right_radius):
        self._select()
        a, b = _square(overlap)
        budgets = [np.ascontiguousarray(np.broadcast_to(x, (b,)), float)
                   for x in (scale, left_radius, right_radius)]
        self.lib.dq_cuda_join(a.shape[-1], b, _ptr(a), *map(_ptr, budgets))

    def nextafter_up(self, values):
        self._select()
        x = np.asarray(values, dtype=np.float64)
        out = np.empty(x.shape)
        packed = np.ascontiguousarray(x)
        self.lib.dq_cuda_nextafter_up(out.size, _ptr(packed), _ptr(out))
        return out

    def corr_ldexp(self, values, exponents):
        self._select()
        x, e = np.broadcast_arrays(np.asarray(values, float), np.asarray(exponents, np.int64))
        out = np.empty(x.shape)
        packed, shifts = np.ascontiguousarray(x), np.ascontiguousarray(e)
        self.lib.dq_cuda_ldexp(out.size, *map(_ptr, (packed, shifts, out)))
        return out

    def band(self, fields, kernels):
        self._select()
        k, b = _square(kernels)
        d = 2*self.n
        x = _shape(fields, k.shape[:-2] + (self.ch.n_fields,))
        if k.shape[-1] != d:
            raise ValueError("kernel dimension differs from channel table")
        assembled, traces = np.empty_like(k), np.empty(x.shape, complex)
        self.lib.dq_cuda_band(self._table, b, *map(_ptr, (x, k, assembled, traces)))
        return assembled.swapaxes(-1, -2), traces

    def complete_qr(self, occupied):
        """Return complete Q and square R from a batch of full-rank half frames."""
        self._select()
        a = np.asarray(occupied)
        if a.ndim not in (2, 3) or min(a.shape) <= 0 or a.shape[-2] != 2*a.shape[-1]:
            raise ValueError("expected matrices of shape (2*n, n)")
        m, n = a.shape[-2:]
        packed = _matrix(a)
        q = np.empty(a.shape[:-2] + (m, m), complex)
        r = np.empty(a.shape[:-2] + (n, n), complex)
        self.lib.dq_cuda_qr(n, 1 if a.ndim == 2 else len(a), *map(_ptr, (packed, q, r)))
        return q.swapaxes(-1, -2), r.swapaxes(-1, -2)

    def transport(self, layers, trial):
        self._select()
        a = _matrix(layers)
        if a.ndim not in (3, 4) or a.shape[-2:] != (2*self.n, 2*self.n):
            raise ValueError("invalid layer stack")
        length = a.shape[0]
        outer = a.shape[1:-2]
        b = outer[0] if outer else 1
        q = _matrix(np.broadcast_to(trial, outer + (2*self.n, self.n)))
        stats, frame = np.empty((length,) + outer + (8,)), np.empty_like(q)
        self.lib.dq_cuda_transport(self.n, length, b, *map(_ptr, (a, q, stats, frame)))
        return stats, frame.swapaxes(-1, -2)

    def target(self, fields, layer, left, right, params, mala=True):
        self._select()
        a, b = _square(layer)
        if a.shape[-1] != 2*self.n:
            raise ValueError("layer dimension differs from channel table")
        outer = a.shape[:-2]
        l, r = np.asarray(left), np.asarray(right)
        terms = len(l)
        shape = (terms,) + outer + (2*self.n, self.n)
        if l.shape != shape or r.shape != shape:
            raise ValueError("invalid target frame shape")
        l, r = _matrix(l), _matrix(r)
        x = _shape(fields, outer + (self.ch.n_fields,))
        budgets = _shape(params, (terms,) + outer + (3,))
        budgets = np.ascontiguousarray(budgets.reshape(terms, b, 3).transpose(0, 2, 1))
        logs, drift = np.empty(outer + (2,)), np.empty_like(x) if mala else None
        self.lib.dq_cuda_target(self._table, terms, b, bool(mala),
                                *map(_ptr, (x, a, l, r, budgets, logs, drift)))
        return logs, drift

    def run(self, initial_fields, noise, uniforms, *, warmup=0, step=.2, method="pcn",
            bridge_weight=.25, auto_tune_step=False, tau_steps=(), n_anchors=1,
            min_buffer=0, measure_every=1, measure_offset=0, chunk_chains=None,
            higher_order=False):
        fields = np.asarray(initial_fields, float)
        if fields.ndim != 3 or fields.shape[-1] != self.ch.n_fields:
            raise ValueError("initial_fields must have axes [slice, chain, field]")
        length, chains, _ = fields.shape
        warmup = _int("warmup", warmup, 0)
        sweeps = _int("sweeps", len(noise)-warmup, 1)
        z = np.asarray(noise, float)
        u = np.asarray(uniforms, float)
        if z.shape != (warmup+sweeps,) + fields.shape or u.shape != z.shape[:-1]:
            raise ValueError("invalid replay tape shape")
        return self._run(length, chains, warmup, sweeps, step, method, bridge_weight,
                         auto_tune_step, tau_steps, n_anchors, min_buffer, measure_every,
                         measure_offset, chunk_chains, 0, (fields, z, u),
                         higher_order=higher_order)

    def _run(self, length, chains, warmup, sweeps, step, method, bridge_weight, tune,
             tau_steps, n_anchors, min_buffer, every, offset, chunk_chains, seed, tapes,
             higher_order=False, chain_range=None, raw=False):
        """Run global chains ``chain_range = (lo, hi)`` of a ``chains``-chain ensemble.

        Every chunk passes its global first chain as ``Config.chain_offset``, so the
        per-chain Philox streams (and replay tape columns) are keyed by the global
        chain index. ``raw=True`` returns the undecoded per-chunk outputs, which
        ``_assemble`` merges in global chain order.
        """
        self._select()
        length = _int("slices", length, 2)
        chains = _int("chains", chains, 1)
        sweeps = _int("sweeps", sweeps, 1)
        warmup = _int("warmup", warmup, 0)
        every, offset = _int("measure_every", every, 1), _int("measure_offset", offset, 0)
        _int('total sweeps', warmup+sweeps, 1)
        if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)) or not 0 <= int(seed) < 2**64:
            raise ValueError('seed must be an unsigned 64-bit integer')
        n_anchors, min_buffer = _int("n_anchors", n_anchors, 1), _int("min_buffer", min_buffer, 0)
        if length % 2 or method not in ("pcn", "mala"):
            raise ValueError("require even slices and a pcn or mala proposal")
        if not np.isfinite(bridge_weight) or bridge_weight < 0:
            raise ValueError("invalid bridge weight")
        steps = np.broadcast_to(np.asarray(step, float), (chains,))
        with np.errstate(over="ignore", under="ignore"):
            var = steps*steps
            valid = np.isfinite(2*var) & (steps > 0) & (.5*var >= np.finfo(float).tiny)
        if not valid.all() or (method == "pcn" and (steps > 1).any()):
            raise ValueError("invalid proposal step")
        lags = list(tau_steps) if tau_steps is not None else []
        pairs, mapping = (build_time_pairs(length, lags, n_anchors=n_anchors, min_buffer=min_buffer)
                          if lags else ([], {}))
        indices = np.ascontiguousarray(pairs, np.int32).reshape(-1, 2)
        ntimes = len({t for pair in pairs for t in pair})
        records = len(range((-offset) % every, sweeps, every)) if pairs else 0
        higher = bool(higher_order)
        lo, hi = ((0, chains) if chain_range is None else
                  tuple(_int('chain_range index', index, 0) for index in chain_range))
        if not 0 <= lo < hi <= chains:
            raise ValueError("invalid chain range")
        span = hi-lo
        chunk = span if chunk_chains is None else min(span, _int("chunk_chains", chunk_chains, 1))
        cfg = Config(length, chunk, warmup, sweeps, method == "mala", bool(tune), every, offset,
                     len(pairs), int(higher), _ptr(indices), bridge_weight,
                     _bridge_weight_log_scale(bridge_weight), seed, 0)
        replay = tapes is not None
        cap = I()
        self.lib.dq_cuda_capacity(self._table, ct.byref(cfg), replay, ct.byref(cap))
        if not 1 <= cap.value <= chunk:
            raise RuntimeError('invalid native chain capacity')
        chunk = cap.value
        chunks = []
        counts = np.zeros(5, dtype=np.uint64)
        profile_enabled = I()
        fn = self.lib.dq_cuda_run_replay if replay else self.lib.dq_cuda_run_production
        total = warmup+sweeps
        for start in range(lo, hi, chunk):
            stop = min(start+chunk, hi)
            b = stop-start
            cfg.chains, cfg.chain_offset = b, start
            data = dict(
                steps=steps[start:stop].copy(), obs=np.empty((sweeps, b, 8)),
                weights=np.empty((sweeps, b)), angular=np.empty((sweeps, b, 2)),
                lag_sums=np.empty((b, len(mapping), 60)), time_sums=np.empty((b, ntimes, 20)),
                weight_mantissa=np.empty(b), weight_exponent=np.empty(b, np.int64),
                accepts=np.empty(b), diagnostics=np.empty(5),
            )
            if higher:
                data["higher_lag_sums"] = np.empty((b, len(mapping), 7))
            if replay:
                fields, z, u = tapes
                data.update(fields=np.array(fields[:, start:stop], order="C", copy=True),
                            noise=np.ascontiguousarray(z[:, :, start:stop]),
                            uniforms=np.ascontiguousarray(u[:, :, start:stop]),
                            decisions=np.empty((total, length, b), np.uint8),
                            step_history=np.empty((total, b)),
                            raw_pairs=np.empty((records, b, len(pairs), 3, 20)))
                if higher:
                    data["higher_raw_pairs"] = np.empty((records, b, len(pairs), 7))
            io = IO(*[_ptr(data.get(key)) for key, _ in IO._fields_])
            fn(self._table, ct.byref(cfg), ct.byref(io))
            chunk_counts = np.empty_like(counts)
            self.lib.dq_cuda_certificate_counts(_ptr(chunk_counts), ct.byref(profile_enabled))
            counts += chunk_counts
            data.pop("noise", None)
            data.pop("uniforms", None)
            chunks.append(data)

        part = dict(chunks=chunks, counts=counts, profile=bool(profile_enabled.value), chunk=chunk,
                    chain_range=(lo, hi), pairs=pairs, mapping=mapping, records=records)
        if raw:
            return part
        return _assemble(self.n, self.dt, length, n_anchors, min_buffer, higher, replay, [part])


def _assemble(n, dt, length, n_anchors, min_buffer, higher, replay, parts):
    """Merge raw chunk outputs, ordered by global chain range, into one result."""
    parts = sorted(parts, key=lambda p: p["chain_range"][0])
    if not parts:
        raise ValueError('no raw parts')
    for part in parts:
        lo, hi = part['chain_range']
        if hi <= lo or sum(len(item['steps']) for item in part['chunks']) != hi-lo:
            raise ValueError('raw chunks do not cover their chain range')
        if any(part[key] != parts[0][key] for key in ('pairs', 'mapping', 'records', 'profile')):
            raise ValueError('incompatible worker schedules or certificate instrumentation')
    for a, b in zip(parts, parts[1:]):
        if a["chain_range"][1] != b["chain_range"][0]:
            raise ValueError("chain ranges are not contiguous")
    chunks = [c for p in parts for c in p["chunks"]]
    counts = np.sum([p["counts"] for p in parts], axis=0, dtype=np.uint64)
    pairs, mapping, records = parts[0]["pairs"], parts[0]["mapping"], parts[0]["records"]
    chunk = max(p["chunk"] for p in parts)

    def merge(key, axis=0):
        if len(chunks) == 1:
            return chunks[0][key]
        return np.concatenate([c[key] for c in chunks], axis=axis)

    ob = merge("obs", 1)
    diag = np.stack([c["diagnostics"] for c in chunks])
    result = dict(samples=ob[..., :2], multipole_samples=ob[..., 2:], angular_samples=merge("angular", 1),
                  weights=merge("weights", 1), accepts=merge("accepts"), tuned_step_by_chain=merge("steps"),
                  pairs=pairs, step_map=mapping, records=records, chunk_chains=chunk,
                  times=diag[:, :2].sum(0), cross=diag[:, 2].max(), idem=diag[:, 3].max(),
                  allocated_bytes=diag[:, 4].max(), correlator_data=None)
    if any(p["profile"] for p in parts):
        names = ("certified_without_svd", "fallback_svd", "unconditional_svd",
                 "exact_cache_hits", "perturbed_cache_hits")
        result["certificate_counts"] = dict(zip(names, map(int, counts)))
    if records:
        result["correlator_data"] = export(
            n, dt, length, pairs, mapping, n_anchors, min_buffer, records,
            merge("lag_sums"), merge("time_sums"), merge("weight_mantissa"), merge("weight_exponent"),
            higher_num=merge("higher_lag_sums") if higher else None)
    if replay:
        result.update(final_fields=merge("fields", 1), decisions=merge("decisions", 2),
                      steps=merge("step_history", 1), raw_pairs=merge("raw_pairs", 1))
        if higher:
            result["higher_raw_pairs"] = merge("higher_raw_pairs", 1)
    return result


Engine = CudaEngine


def _production_args(stabilization, verify_j, slices, chains, warmup, sweeps, seed, theta):
    """Shared host-side validation of the production entry points."""
    if stabilization != "full_qr" or not verify_j:
        raise ValueError("native CUDA runs require full_qr and verify_j=True")
    slices, chains = _int("slices", slices, 2), _int("chains", chains, 2)
    warmup, sweeps = _int("warmup", warmup, 0), _int("sweeps", sweeps, 1)
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)) or not 0 <= int(seed) < 2**64:
        raise ValueError("seed must be an unsigned 64-bit integer")
    return slices, chains, warmup, sweeps, int(seed), float(theta)/slices


def run_cuda_gpu(n, g, theta, slices, warmup, sweeps, chains, seed=0, step=.5, method="pcn",
                 stabilization="full_qr", device=None, chunk_chains=None, angular=False,
                 multipoles=True, correlator_tau_steps=None, measure_every=1, measure_offset=0,
                 n_anchors=1, min_buffer=0, avg_spatial=True, auto_tune_step=True,
                 bridge_weight=0., bridge_theta0=.9, verify_j=True, higher_order=False,
                 devices=None):
    """Production independent Philox chains with the run_gpu summary schema.

    ``devices=[...]`` runs disjoint global chain ranges in one worker process per
    entry (see ``cuda_gpu.multi_gpu``), preserving global chain order and RNG streams.
    """
    if devices is not None:
        if device is not None:
            raise ValueError("pass either device or devices, not both")
        from .multi_gpu import run_cuda_gpu_multi
        return run_cuda_gpu_multi(
            n, g, theta, slices, warmup, sweeps, chains, seed=seed, step=step, method=method,
            stabilization=stabilization, devices=devices, chunk_chains=chunk_chains,
            angular=angular, multipoles=multipoles, correlator_tau_steps=correlator_tau_steps,
            measure_every=measure_every, measure_offset=measure_offset, n_anchors=n_anchors,
            min_buffer=min_buffer, avg_spatial=avg_spatial, auto_tune_step=auto_tune_step,
            bridge_weight=bridge_weight, bridge_theta0=bridge_theta0, verify_j=verify_j,
            higher_order=higher_order)
    start = perf_counter()
    slices, chains, warmup, sweeps, seed, dt = _production_args(
        stabilization, verify_j, slices, chains, warmup, sweeps, seed, theta)
    engine = CudaEngine(n, g, dt, avg_spatial=avg_spatial, bridge_theta0=bridge_theta0, device=device)
    r = engine._run(slices, chains, warmup, sweeps, step, method, bridge_weight, auto_tune_step,
                    correlator_tau_steps, n_anchors, min_buffer, measure_every, measure_offset,
                    chunk_chains, seed, None, higher_order=higher_order)
    return _production_summary(
        r, start, n=n, g=g, theta=theta, dt=dt, slices=slices, warmup=warmup, sweeps=sweeps,
        chains=chains, method=method, stabilization=stabilization, seed=seed, step=step,
        bridge_weight=bridge_weight, bridge_theta0=bridge_theta0, n_anchors=n_anchors,
        min_buffer=min_buffer, device=f"cuda:{engine.info.device}",
        device_name=engine.info.name.decode(), angular=angular, multipoles=multipoles)


def _production_summary(r, start, *, n, g, theta, dt, slices, warmup, sweeps, chains, method,
                        stabilization, seed, step, bridge_weight, bridge_theta0, n_anchors,
                        min_buffer, device, device_name, angular, multipoles):
    """run_gpu summary schema from an assembled (global chain order) raw result."""
    pairs = r["records"]*len(r["pairs"])*chains
    acceptance, tuned = r["accepts"]/(slices*sweeps), r["tuned_step_by_chain"]
    weights = r["weights"]
    out = dict(n=int(n), g=float(g), theta=float(theta), dt=dt, slices=slices, warmup=warmup,
               sweeps=sweeps, chains=chains, method=method, stabilization=stabilization, seed=int(seed),
               backend="cuda_gpu", step=np.asarray(step, dtype=float).tolist(), bridge_weight=float(bridge_weight),
               bridge_theta0=float(bridge_theta0), weight_log_scale=float(_bridge_weight_log_scale(bridge_weight)),
               n_anchors=int(n_anchors), min_buffer=int(min_buffer), chunk_chains=r["chunk_chains"],
               device=device, device_name=device_name,
               peak_cuda_mem_mib=float(r["allocated_bytes"])/1024**2,
               acceptance=float(acceptance.mean()), acceptance_by_chain=acceptance.tolist(),
               tuned_step=float(tuned.mean()), tuned_step_mean=float(tuned.mean()),
               tuned_step_by_chain=tuned.tolist(),
               slice_update_ms_per_chain=float(r["times"][0])/((sweeps+warmup)*slices*chains),
               correlator_ms_per_pair_per_chain=float(r["times"][1])/pairs if pairs else 0.,
               cross_slice_max_err=float(r["cross"]), idempotency_max_err=float(r["idem"]))
    out.update(_measurement_summary(r["samples"], weights=weights))
    if "certificate_counts" in r:
        out["certificate_counts"] = r["certificate_counts"]
    if angular:
        out.update(summarize_angular(r["angular_samples"], weights=weights))
    if multipoles:
        out["multipoles"] = summarize_multipoles(r["multipole_samples"], weights=weights)
    if pairs:
        out["correlators"] = summarize_correlators(r["correlator_data"], deterministic_weights=bridge_weight == 0)
    out["wall_seconds"] = perf_counter()-start
    return out
