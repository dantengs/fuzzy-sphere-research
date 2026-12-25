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


class PlanIO(ct.Structure):
    _fields_ = [("common", IO), ("pair_sums", P)]


class OpeIO(ct.Structure):
    _fields_ = [("pair", PlanIO), ("raw_triples", P), ("triple_sums", P)]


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
    if hasattr(lib, "dq_cuda_measure_pair_plan"):
        prefix = [ct.POINTER(Tables), P]
        signatures["measure_pair_plan"] = prefix + [I, P, P]
        signatures["capacity_plan"] = prefix + [ct.POINTER(Config), I, I, I, ct.POINTER(I)]
        for mode in ("replay", "production"):
            signatures["run_" + mode + "_plan"] = prefix + [ct.POINTER(Config), ct.POINTER(PlanIO)]
    if hasattr(lib, "dq_cuda_measure_triple_plan"):
        signatures["measure_triple_plan"] = [ct.POINTER(Tables), P, I, P, P]
        prefix = [ct.POINTER(Tables), P, P, ct.POINTER(Config), I, P]
        signatures["capacity_plan_ope"] = prefix + [I,I,I,ct.POINTER(I)]
        for mode in ("replay","production"):
            signatures["run_" + mode + "_plan_ope"] = prefix + [ct.POINTER(OpeIO)]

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
    def __init__(self, n, g, dt, *, bridge_theta0=.9, avg_spatial=True, device=None, operators=None):
        self.n = n = _int("n", n, 1)
        if not np.isfinite(bridge_theta0) or bridge_theta0 <= 0:
            raise ValueError("invalid bridge angle")
        self.dt, self.g = float(dt), float(g)
        self.plan = None
        if operators is not None:
            from cpp_cpu.wrapper import CompiledPlan
            self.plan = CompiledPlan(n, operators, avg_spatial)
        self.width = self.plan.width if self.plan is not None else 20
        self.lib = _lib()
        if self.plan is not None and not hasattr(self.lib, "dq_cuda_measure_pair_plan"):
            raise RuntimeError("rebuild libdqcp_cuda.so with the operator-plan ABI")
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
            higher_order=False, anchor_grid_step=None, per_pair=False, ope_operators=None,
            ope_triples=None, store_raw_ope=None):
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
                         higher_order=higher_order, anchor_grid_step=anchor_grid_step, per_pair=per_pair,
                         ope_operators=ope_operators,ope_triples=ope_triples,store_raw_ope=store_raw_ope)

    def _run(self, length, chains, warmup, sweeps, step, method, bridge_weight, tune,
             tau_steps, n_anchors, min_buffer, every, offset, chunk_chains, seed, tapes,
             higher_order=False, chain_range=None, raw=False, anchor_grid_step=None, per_pair=False,
             device_workers=1, ope_operators=None, ope_triples=None, store_raw_ope=None):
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
        pairs, mapping = (build_time_pairs(length, lags, n_anchors=n_anchors, min_buffer=min_buffer,
                                           anchor_grid_step=anchor_grid_step)
                          if lags else ([], {}))
        plan = self.plan
        triple_plan = None
        triples = []
        if ope_operators is not None or ope_triples is not None:
            from .ope_output import compile_triple_plan, joint_geometry, joint_pair_plan
            if ope_operators is None or ope_triples is None:
                raise ValueError("supply both ope_operators and ope_triples")
            if not hasattr(self.lib,"dq_cuda_measure_triple_plan"):
                raise RuntimeError("rebuild libdqcp_cuda.so with the OPE ABI")
            triple_plan = compile_triple_plan(self.n,ope_operators)
            plan = joint_pair_plan(self.n,bool(self.tables.avg),plan,triple_plan,higher_order)
            triples,pairs,mapping = joint_geometry(ope_triples,length,pairs)
            triple_indices = np.ascontiguousarray(triples,np.int32)
            per_pair = True
        width = plan.width if plan is not None else self.width
        indices = np.ascontiguousarray(pairs, np.int32).reshape(-1, 2)
        ntimes = len({t for pair in pairs for t in pair})
        records = len(range((-offset) % every, sweeps, every)) if pairs else 0
        higher = bool(higher_order) and plan is None
        if per_pair and plan is None:
            raise ValueError("per_pair reduction requires an explicit operator plan")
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
        prefix = [self._table]
        store_triples = bool(replay) if store_raw_ope is None else bool(store_raw_ope)
        if triple_plan is not None:
            prefix += [ct.byref(plan.native),ct.byref(triple_plan.native)]
            geometry = [len(triples),_ptr(triple_indices)]
            self.lib.dq_cuda_capacity_plan_ope(*prefix,ct.byref(cfg),*geometry,replay,store_triples,
                                               device_workers,ct.byref(cap))
        elif plan is None:
            self.lib.dq_cuda_capacity(*prefix, ct.byref(cfg), replay, ct.byref(cap))
        else:
            prefix.append(ct.byref(plan.native))
            self.lib.dq_cuda_capacity_plan(*prefix, ct.byref(cfg), replay, per_pair, device_workers,
                                           ct.byref(cap))
        if not 1 <= cap.value <= chunk:
            raise RuntimeError('invalid native chain capacity')
        chunk = cap.value
        chunks = []
        counts = np.zeros(5, dtype=np.uint64)
        profile_enabled = I()
        mode = "replay" if replay else "production"
        suffix = "_plan_ope" if triple_plan is not None else ("_plan" if plan is not None else "")
        fn = getattr(self.lib, "dq_cuda_run_" + mode + suffix)
        total = warmup+sweeps
        for start in range(lo, hi, chunk):
            stop = min(start+chunk, hi)
            b = stop-start
            cfg.chains, cfg.chain_offset = b, start
            data = dict(
                steps=steps[start:stop].copy(), obs=np.empty((sweeps, b, 8)),
                weights=np.empty((sweeps, b)), angular=np.empty((sweeps, b, 2)),
                lag_sums=np.empty((b, len(mapping), 3*width)), time_sums=np.empty((b, ntimes, width)),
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
                            raw_pairs=np.empty((records, b, len(pairs), 3, width)))
                if higher:
                    data["higher_raw_pairs"] = np.empty((records, b, len(pairs), 7))
            io = IO(*[_ptr(data.get(key)) for key, _ in IO._fields_])
            if plan is not None:
                if per_pair:
                    data["pair_sums"] = np.empty((b, len(pairs), 3, width))
                io = PlanIO(io, _ptr(data.get("pair_sums")))
            if triple_plan is not None:
                shape = (b,len(triples),3,triple_plan.width)
                data["triple_sums"] = np.empty(shape)
                if store_triples:
                    data["raw_triples"] = np.empty((records,)+shape)
                io = OpeIO(io,_ptr(data.get("raw_triples")),_ptr(data["triple_sums"]))
                fn(*prefix,ct.byref(cfg),*geometry,ct.byref(io))
            else:
                fn(*prefix,ct.byref(cfg),ct.byref(io))
            chunk_counts = np.empty_like(counts)
            self.lib.dq_cuda_certificate_counts(_ptr(chunk_counts), ct.byref(profile_enabled))
            counts += chunk_counts
            data.pop("noise", None)
            data.pop("uniforms", None)
            chunks.append(data)

        part = dict(chunks=chunks, counts=counts, profile=bool(profile_enabled.value), chunk=chunk,
                    chain_range=(lo, hi), pairs=pairs, mapping=mapping, records=records,
                    anchor_grid_step=anchor_grid_step, fingerprint=plan.fingerprint if plan else None)
        if triple_plan is not None:
            part.update(triples=triples,triple_fingerprint=triple_plan.fingerprint,
                        store_raw_ope=store_triples)
        if raw:
            return part
        return _assemble(self.n, self.dt, length, n_anchors, min_buffer, higher, replay, [part],
                         plan=plan,triple_plan=triple_plan)


def _assemble(n, dt, length, n_anchors, min_buffer, higher, replay, parts, *, plan=None, triple_plan=None):
    """Merge raw chunk outputs, ordered by global chain range, into one result."""
    parts = sorted(parts, key=lambda p: p["chain_range"][0])
    if not parts:
        raise ValueError('no raw parts')
    for part in parts:
        if part.get("triple_fingerprint") != (triple_plan.fingerprint if triple_plan else None):
            raise ValueError("worker triple plan fingerprint mismatch")
        lo, hi = part['chain_range']
        if hi <= lo or sum(len(item['steps']) for item in part['chunks']) != hi-lo:
            raise ValueError('raw chunks do not cover their chain range')
        if part.get('fingerprint') != (plan.fingerprint if plan else None):
            raise ValueError("worker operator plan fingerprint mismatch")
        if any(part.get(key) != parts[0].get(key)
               for key in ('pairs', 'mapping', 'records', 'profile', 'anchor_grid_step',
                           'triples', 'store_raw_ope')):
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
            higher_num=merge("higher_lag_sums") if higher else None,
            plan=plan, anchor_grid_step=parts[0].get('anchor_grid_step'))
        if "pair_sums" in chunks[0]:
            result["pair_sums"] = merge("pair_sums")
    if replay:
        result.update(final_fields=merge("fields", 1), decisions=merge("decisions", 2),
                      steps=merge("step_history", 1), raw_pairs=merge("raw_pairs", 1))
        if higher:
            result["higher_raw_pairs"] = merge("higher_raw_pairs", 1)
    if triple_plan is not None:
        from .ope_output import build_ope_data
        result.update(triples=parts[0]["triples"],triple_sums=merge("triple_sums"),
                      raw_triples=merge("raw_triples",1) if parts[0]["store_raw_ope"] else None,
                      ope_data=None)
        if not records:
            result["pair_sums"] = merge("pair_sums")
        else:
            result["ope_data"] = build_ope_data(
                triple_plan,plan,result["triples"],pairs,result["triple_sums"],result["pair_sums"],
                result["correlator_data"]["chain_weights_xf"],records,length,dt)
    return result


Engine = CudaEngine


def measure_triple_gpu(n,g,dt,greens,*,ope_operators,device=None):
    """Evaluate 18 row-major Green matrices ordered as densities, early-middle,
    middle-late and early-late edges. Return three, middle and outer dictionaries.
    """
    from .ope_output import compile_triple_plan
    n = _int("n",n,1)
    plan = compile_triple_plan(n,ope_operators)
    packed = np.ascontiguousarray(greens,dtype=np.complex128)
    if (packed.ndim not in (3,4) or packed.shape[0]!=18 or not packed.size or
            packed.shape[-2:]!=(2*n,2*n) or not np.isfinite(packed).all()):
        raise ValueError("expected 18 finite (2N,2N) or (batch,2N,2N) Green matrices")
    single = packed.ndim == 3
    if single:
        packed = packed[:,None]
    engine = CudaEngine(n,g,dt,device=device)
    if not hasattr(engine.lib,"dq_cuda_measure_triple_plan"):
        raise RuntimeError("rebuild libdqcp_cuda.so with the OPE ABI")
    batch = _int("batch",packed.shape[1],1)
    raw = np.empty((batch,3,plan.width))
    engine.lib.dq_cuda_measure_triple_plan(engine._table,ct.byref(plan.native),batch,_ptr(packed),_ptr(raw))
    raw = raw[0] if single else raw
    return tuple({name: raw[...,row,start] for name,start,_ in plan.layout} for row in range(3))


def measure_pair_gpu(n, g, dt, greens, *, avg_spatial=True, higher_order=False, operators=None,
                     device=None):
    """Measure u1,d1,u2,d2,hu,hd,gu,gd, returning (two, late, early) dictionaries.

    The eight matrices share a shape (2N,2N) or (batch,2N,2N).
    """
    from cpp_cpu.operators import higher_order_operators, standard_operators
    from cpp_cpu.wrapper import unpack_plan
    n = _int("n", n, 1)
    packed = np.ascontiguousarray(greens, dtype=np.complex128)
    if (packed.ndim not in (3, 4) or packed.shape[0] != 8 or
            packed.shape[-2:] != (2*n, 2*n) or not packed.size or not np.isfinite(packed).all()):
        raise ValueError("expected eight finite (2N,2N) or (batch,2N,2N) Green matrices")
    single = packed.ndim == 3
    if single:
        packed = packed[:, None]
    if operators is None:
        factory = higher_order_operators if higher_order else standard_operators
        operators = factory(n, avg_spatial=avg_spatial)
    engine = CudaEngine(n, g, dt, device=device, avg_spatial=avg_spatial, operators=operators)
    raw = np.empty((packed.shape[1], 3, engine.width))
    engine.lib.dq_cuda_measure_pair_plan(engine._table, ct.byref(engine.plan.native),
                                         len(raw), _ptr(packed), _ptr(raw))
    if single:
        raw = raw[0]
    return tuple(unpack_plan(raw[..., row, :], engine.plan, row != 0) for row in range(3))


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
                 devices=None, operators=None, anchor_grid_step=None, _return_raw=False,
                 ope_operators=None, ope_triples=None, store_raw_ope=False):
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
            higher_order=higher_order, operators=operators, anchor_grid_step=anchor_grid_step,
            _return_raw=_return_raw,ope_operators=ope_operators,ope_triples=ope_triples,
            store_raw_ope=store_raw_ope)
    start = perf_counter()
    slices, chains, warmup, sweeps, seed, dt = _production_args(
        stabilization, verify_j, slices, chains, warmup, sweeps, seed, theta)
    engine = CudaEngine(n, g, dt, avg_spatial=avg_spatial, bridge_theta0=bridge_theta0, device=device,
                        operators=operators)
    r = engine._run(slices, chains, warmup, sweeps, step, method, bridge_weight, auto_tune_step,
                    correlator_tau_steps, n_anchors, min_buffer, measure_every, measure_offset,
                    chunk_chains, seed, None, higher_order=higher_order, anchor_grid_step=anchor_grid_step,
                    ope_operators=ope_operators,ope_triples=ope_triples,store_raw_ope=store_raw_ope)
    summary = _production_summary(
        r, start, n=n, g=g, theta=theta, dt=dt, slices=slices, warmup=warmup, sweeps=sweeps,
        chains=chains, method=method, stabilization=stabilization, seed=seed, step=step,
        bridge_weight=bridge_weight, bridge_theta0=bridge_theta0, n_anchors=n_anchors,
        min_buffer=min_buffer, device=f"cuda:{engine.info.device}",
        device_name=engine.info.name.decode(), angular=angular, multipoles=multipoles)
    return (summary, r) if _return_raw else summary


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
        data = r["correlator_data"]
        if "operator_specs" in data:
            from cpp_cpu.wrapper import summarize_plan_correlators
            out["correlators"] = summarize_plan_correlators(
                data, data["operator_specs"], deterministic_weights=bridge_weight == 0)
            out["correlator_data"] = data
        else:
            out["correlators"] = summarize_correlators(data, deterministic_weights=bridge_weight == 0)
    if "ope_data" in r:
        from cpp_cpu.ope_analysis import summarize_ope_correlators
        out.update(triples=r["triples"],raw_triples=r["raw_triples"],ope_data=r["ope_data"],
                   ope_summary=summarize_ope_correlators(r["ope_data"]) if r["ope_data"] is not None else None)
    out["wall_seconds"] = perf_counter()-start
    return out
