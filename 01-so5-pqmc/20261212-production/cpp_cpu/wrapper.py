"""Linux ctypes front end. Tables are the only physics inputs taken from Python."""
from contextlib import nullcontext
import ctypes as ct
import ctypes.util
import os
import sys
from pathlib import Path
from time import perf_counter

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
HERE = Path(__file__).resolve().parent
if str(HERE.parent) not in sys.path:
    sys.path.insert(0, str(HERE.parent))
import numpy as np
from so5_sphere_qmc._xfloat import xf_add, xf_to_float
from so5_sphere_qmc.afqmc import _bridge_weight_log_scale, _make_unitary_bridges
from so5_sphere_qmc.banded import BandedChannels
from so5_sphere_qmc.contact_measure import ContactMeasurement
from so5_sphere_qmc.correlators import (
    CorrelatorEstimator,
    _scaled_weighted_values,
    build_time_pairs,
)

I, D, P = ct.c_int, ct.c_double, ct.c_void_p


class Tables(ct.Structure):
    _fields_ = (
        [(name, I) for name in ('n', 'channels', 'modes', 'quartets', 'avg')]
        + [(name, D) for name in ('coupling', 'generator_norm')]
        + [
            (name, P)
            for name in (
                'bands', 'harm', 'pair', 'stress', 'cw',
                'partner', 'group', 'quart', 'pauli', 'rotations',
            )
        ]
    )


class ExtendedConfig(ct.Structure):
    _fields_ = [(name, I) for name in ('propagator', 'stages', 'fss_lmax')] + [
        ('dt', D), ('stage_channels', P), ('fss_bands', P)]


_LIB_CACHE = {}
_ENGINE_CACHE = {}


def library_path():
    if os.getenv('DQCP_BLAS'):
        return os.environ['DQCP_BLAS']
    found = list((Path(np.__file__).resolve().parent.parent / 'numpy.libs').glob('libscipy_openblas64_*.so*'))
    if len(found) == 1:
        return str(found[0])
    if not found:
        path = ctypes.util.find_library('openblas')
        if path:
            return path
    raise RuntimeError('Select a unique OpenBLAS library with DQCP_BLAS')


def load_lib():
    audit = os.environ.get('DQCP_AUDIT_NEW') == '1'
    if audit in _LIB_CACHE:
        return _LIB_CACHE[audit]
    name = 'libdqcp_cpu_audit.so' if audit else 'libdqcp_cpu.so'
    lib_path = HERE / name
    if not lib_path.exists():
        raise FileNotFoundError(f'Missing native library {lib_path}; run make in {HERE}')
    lib = ct.CDLL(str(lib_path))
    signatures = dict(
        init=[ct.c_char_p],
        expm=[I, P, P],
        band=[P] * 5,
        transport=[I, I, P, P, P, P],
        target=[P, I, I] + [P] * 7,
        join=[I, P, D, D, D],
        radius=[D, D, P],
        run=[P] + [I] * 6 + [D, I] + [P] * 11,
        run_live=[P] + [I] * 6 + [D] + [I] * 3 + [P] * 9,
        run_plan=[P, P] + [I] * 6 + [D, I] + [P] * 11,
        run_live_plan=[P, P] + [I] * 6 + [D] + [I] * 3 + [P] * 9,
        measure_pair_plan=[P, P, P, P],
        run_plan_ope=[P, P] + [I] * 6 + [D, I] + [P] * 11 + [P, I, P, P],
        run_live_plan_ope=[P, P] + [I] * 6 + [D] + [I] * 3 + [P] * 9 + [P, I, P, P],
        measure_triple_plan=[P] * 4,
        reduce_weighted_xf=[I] * 3 + [P] * 7,
        run_live_plan_ope_accum=[P, P] + [I] * 6 + [D] + [I] * 3 + [P] * 8 + [P, I, P] + [P] * 8,
        run_extended=[P,P]+[I]*6+[D,I]+[P]*11+[P,I,P,P,P,P],
        run_live_extended=[P,P]+[I]*6+[D]+[I]*3+[P]*9+[P,I,P,P,P,P],
        run_live_extended_accum=[P,P]+[I]*6+[D]+[I]*3+[P]*8+[P,I,P]+[P]*10,
        layer_extended=[P]*4,
        measure_fss=[P]*4,
    )

    def checked(result, function, args):
        if result is not None:
            raise FloatingPointError(f'{function.__name__}: {result.decode()}')

    for fn_name, signature in signatures.items():
        if fn_name.endswith(('_plan', '_ope', '_accum', '_xf', '_extended', '_fss')) and not hasattr(lib, 'dq_' + fn_name):
            continue
        fn = getattr(lib, 'dq_' + fn_name)
        fn.argtypes, fn.restype, fn.errcheck = signature, ct.c_char_p, checked
    lib.dq_init(os.fsencode(library_path()))
    _LIB_CACHE[audit] = lib
    return lib


def ptr(arr):
    return arr.ctypes.data


def array(value, dtype, shape):
    result = np.ascontiguousarray(value, dtype=dtype)
    if result.shape != shape or not np.isfinite(result).all():
        raise ValueError(f'expected finite {shape}, got {result.shape}')
    return result


NAMES = (
    'phi_perp', 'dphi', 'ddphi', 'current_J', 'dJ',
    'phi_para', 'dphi_para', 'rho_odd_L2', 'tensor_T', 'dT',
)


def unpack(raw, n, endpoint=False):
    width = 1 + (n >= 3) + (n >= 5)
    out = {
        name: raw[..., idx]
        for idx, name in enumerate(NAMES)
        if (not endpoint or idx in (5, 6, 7)) and (n >= 3 or idx not in (2, 4, 7))
    }
    out['singlet_S'] = (
        raw[..., 10:10 + width]
        if endpoint
        else raw[..., 10:19].reshape(raw.shape[:-1] + (3, 3))[..., :width, :width]
    )
    if n >= 2:
        out['stress_Tmn'] = raw[..., 19]
    return out


class Engine:
    def __init__(self, n, g, dt, *, bridge_theta0=0.9, avg_spatial=True, higher_order=False, operators=None,
                 propagator='joint', fss_lmax=None):
        if not np.isfinite(bridge_theta0) or bridge_theta0 <= 0:
            raise ValueError('invalid bridge angle')
        # An explicit list always specifies the complete plan.
        requested = operators
        if requested is None and higher_order:
            requested = higher_order_operators(n, avg_spatial=avg_spatial)
        self.plan = None if requested is None else CompiledPlan(n, requested, avg_spatial)
        self.width = 20 if self.plan is None else self.plan.width
        self.lib = load_lib()
        if self.plan is not None and not hasattr(self.lib, 'dq_run_plan'):
            raise RuntimeError('native library lacks operator-plan ABI; rebuild cpp_cpu')
        ch = BandedChannels(n, g, dt)
        self.ch = ch
        if propagator not in ('joint', 'strang4'):
            raise ValueError("propagator must be 'joint' or 'strang4'")
        if fss_lmax is not None and (isinstance(fss_lmax, (bool, np.bool_)) or
                not isinstance(fss_lmax, (int, np.integer)) or not 1 <= fss_lmax < n):
            raise ValueError('fss_lmax must be an integer in [1,n-1]')
        self.propagator, self.fss_lmax = propagator, fss_lmax
        self.extended = None
        self.dt = float(dt)
        contact = ContactMeasurement(n, g)
        est = CorrelatorEstimator(n, g, avg_spatial=avg_spatial)
        self.singlet_labels = list(est.singlet_labels)
        harm = np.zeros((3, 3, n))
        for ell, modes in est.bands_by_l.items():
            for offset, vec in modes:
                harm[ell, offset, :len(vec)] = vec
        groups = np.repeat(np.arange(3), [est.n_v0, est.n_v2, est.n_v4])
        self.storage = [
            np.ascontiguousarray(item, dtype=dtype)
            for item, dtype in zip(
                [
                    ch._f_pad, harm, est._p_val, est.stress_w, contact.weights,
                    est._b_for_a, groups, contact.quartets.T,
                    ch.pauli_generators, _make_unitary_bridges(n, bridge_theta0),
                ],
                [np.float64] * 5 + [np.int32] * 3 + [np.complex128] * 2,
            )
        ]
        self.tables = Tables(
            n, ch.n_channels, est.k_modes, len(contact.weights), int(bool(avg_spatial)),
            float(g), float(ch.generator_norm_bound), *map(ptr, self.storage),
        )
        if propagator == 'strang4' or fss_lmax is not None:
            if not hasattr(self.lib, 'dq_run_extended'):
                raise RuntimeError('native library lacks extended ABI; rebuild cpp_cpu')
            couplings = (1-g/4, -g/4, -g/4, g/4)
            self.stage_channels = np.array([c for c in (0,1,2,3,2,1,0) if couplings[c] != 0],np.int32)
            lm = -1 if fss_lmax is None else int(fss_lmax)
            self.fss_bands = np.zeros((lm+1,lm+1,n),np.float64)
            if lm >= 0:
                from so5_sphere_qmc.angular import spherical_harmonic_bands
                for ell, modes in spherical_harmonic_bands(n,lm).items():
                    for m, vec in modes:
                        self.fss_bands[ell,m,:len(vec)] = vec
            self.extended = ExtendedConfig(int(propagator=='strang4'),len(self.stage_channels),lm,
                                           float(dt),ptr(self.stage_channels),ptr(self.fss_bands))
            if propagator == 'strang4':
                from so5_sphere_qmc.banded import make_channels
                self.ch = make_channels(n,g,dt,propagator=propagator)

    def layer(self, fields):
        """Native Strang layer for deterministic dense-reference validation."""
        if self.propagator != 'strang4':
            raise ValueError('layer requires propagator=strang4')
        x = array(fields,np.float64,(self.ch.n_fields,))
        out = np.empty((2*self.ch.n,2*self.ch.n),np.complex128)
        self.lib.dq_layer_extended(ct.byref(self.tables),ct.byref(self.extended),ptr(x),ptr(out))
        return out

    def measure_fss(self, rho):
        if self.fss_lmax is None:
            raise ValueError('set fss_lmax before measuring FSS')
        rho = array(rho,np.complex128,(2*self.ch.n,2*self.ch.n))
        out = np.empty(3*(self.fss_lmax+1)+1)
        self.lib.dq_measure_fss(ct.byref(self.tables),ct.byref(self.extended),ptr(rho),ptr(out))
        return out

    def sample(self, length, chains, warmup, sweeps, *, seed=None, initial_fields=None, **options):
        rng = np.random.default_rng(seed)
        nf = self.ch.n_fields
        if initial_fields is None:
            initial_fields = rng.normal(size=(length, chains, nf))
        noise = np.empty((warmup + sweeps, length, chains, nf))
        uniforms = np.empty(noise.shape[:-1])
        for sweep in range(warmup + sweeps):
            for time in range(length):
                noise[sweep, time] = rng.standard_normal((chains, nf))
                uniforms[sweep, time] = rng.random(chains)
        return self.run(initial_fields, noise, uniforms, warmup=warmup, **options)

    def run(self, initial_fields, noise, uniforms, *, warmup=0, step=0.2, method='pcn',
            bridge_weight=0.25, auto_tune_step=False, tau_steps=(), n_anchors=1, min_buffer=0,
            ope_operators=None, ope_triples=None):
        length, chains, nf = np.shape(initial_fields)
        total = len(noise)
        if (
            nf != self.ch.n_fields or length < 2 or length % 2 or chains < 1
            or method not in ('pcn', 'mala') or not isinstance(warmup, int) or not 0 <= warmup < total
        ):
            raise ValueError('invalid replay configuration')
        fields = array(initial_fields, np.float64, (length, chains, nf)).copy()
        noise = array(noise, np.float64, (total, length, chains, nf))
        uniforms = array(uniforms, np.float64, (total, length, chains))
        steps = array(np.broadcast_to(step, (chains,)), np.float64, (chains,)).copy()
        pairs, mapping = (
            build_time_pairs(length, tau_steps, n_anchors=n_anchors, min_buffer=min_buffer)
            if len(tau_steps) else ([], {})
        )
        joint = _prepare_ope(self, length, ope_operators, ope_triples, pairs, mapping)
        plan = joint.pair_plan if joint else self.plan
        width = plan.width if plan else self.width
        indices = np.ascontiguousarray(pairs, np.int32).reshape(-1, 2)
        sweeps = total - warmup
        accepts = np.empty((total, length, chains), np.uint8)
        history = np.empty((total, chains))
        weights = np.empty((sweeps, chains))
        obs = np.empty((sweeps, chains, 8))
        corr = np.empty((sweeps, chains, len(pairs), 3, width))
        times = np.empty(3)
        run_fn = self.lib.dq_run if plan is None else self.lib.dq_run_plan
        prefix = (ct.byref(self.tables),) if plan is None else (ct.byref(self.tables), ct.byref(plan.native))
        if joint:
            run_fn = self.lib.dq_run_plan_ope
        fss = None if self.fss_lmax is None else np.empty((sweeps,chains,3*(self.fss_lmax+1)+1))
        extra = ()
        if self.extended is not None:
            run_fn = self.lib.dq_run_extended
            prefix = (ct.byref(self.tables),None if plan is None else ct.byref(plan.native))
            extra = (() if joint else (None,0,None,None)) + (ct.byref(self.extended),None if fss is None else ptr(fss))
        run_fn(
            *prefix, length, chains, warmup, sweeps, int(method == 'mala'),
            int(bool(auto_tune_step)), float(bridge_weight), len(pairs),
            *map(ptr, (indices, fields, noise, uniforms, steps, accepts, history, weights, obs, corr, times)),
            *(joint.allocate(sweeps, chains) if joint else ()),
            *extra,
        )
        joint_result = joint.result(corr, weights, pairs, self.dt) if joint else None
        corr_data = (
            aggregate(
                corr, weights, pairs, mapping, self.ch.n,
                slices=length, dt=self.dt, n_anchors=n_anchors,
                min_buffer=min_buffer, singlet_labels=self.singlet_labels, plan=plan,
                reduced=joint.pair_reduced if joint else None,
            )
            if pairs else None
        )
        result = dict(
            samples=obs[..., :2],
            multipole_samples=obs[..., 2:],
            weights=weights,
            final_fields=fields,
            accepts=accepts[warmup:].sum(axis=(0, 1)),
            decisions=accepts,
            steps=history,
            tuned_step_by_chain=steps,
            pairs=pairs,
            step_map=mapping,
            raw_pairs=corr,
            times=times,
            correlator_data=corr_data,
        )
        if joint:
            result.update(joint_result)
        if fss is not None:
            result.update(fss_samples=fss,fss_lmax=self.fss_lmax)
        result['propagator'] = self.propagator
        return result


def _cached_engine(n, g, dt, bridge_theta0, avg_spatial, higher_order=False, operators=None,
                   propagator='joint',fss_lmax=None):
    if operators is not None:
        operators = tuple(operators)
        higher_order = False
    audit = os.environ.get('DQCP_AUDIT_NEW') == '1'
    key = (int(n), float(g), float(dt), float(bridge_theta0), bool(avg_spatial), audit, bool(higher_order), None if operators is None else operator_plan_fingerprint(operators, n=n, avg_spatial=avg_spatial))
    key += (propagator,fss_lmax)
    eng = _ENGINE_CACHE.get(key)
    if eng is None:
        eng = Engine(int(n), float(g), float(dt), bridge_theta0=float(bridge_theta0), avg_spatial=bool(avg_spatial), higher_order=higher_order, operators=operators,propagator=propagator,fss_lmax=fss_lmax)
        _ENGINE_CACHE[key] = eng
    return eng


def aggregate(corr, weights, pairs, mapping, n, *, slices=None, dt=None, n_anchors=1,
              min_buffer=0, singlet_labels=None, plan=None, reduced=None, count=None):
    width = 20 if plan is None else plan.width
    decode = (lambda a, endpoint=False: unpack(a, n, endpoint)) if plan is None else (lambda a, endpoint=False: unpack_plan(a, plan, endpoint))
    chains = weights.shape[1]
    total = np.zeros(chains, dtype=np.float64)
    exponent = np.full(chains, -10**9, dtype=np.int64)
    lags = sorted(mapping)
    times = sorted({time for pair in pairs for time in pair})
    slots = {pair: idx for idx, pair in enumerate(pairs)}
    endpoints = [
        next((idx, 2 if first == time else 1) for idx, (first, last) in enumerate(pairs) if time in (first, last))
        for time in times
    ]
    if reduced is None:
        numerator = np.zeros((chains, len(lags), 3, width), dtype=np.float64)
        point_sums = np.zeros((chains, len(times), width), dtype=np.float64)
        for sample, wgt in zip(corr, weights):
            mant, power = np.frexp(wgt)
            for chain in range(chains):
                old = int(exponent[chain])
                total[chain], exponent[chain] = xf_add((total[chain], old), (mant[chain], int(power[chain])))
                if old != exponent[chain]:
                    for buf in (numerator, point_sums):
                        buf[chain] = np.ldexp(buf[chain], old - int(exponent[chain]))
            shift = power - exponent
            for idx, lag in enumerate(lags):
                inv_m = 1.0 / len(mapping[lag])
                for pair in mapping[lag]:
                    numerator[:, idx] += _scaled_weighted_values(sample[:, slots[pair]], inv_m * mant, shift)
            for idx, (pair, part) in enumerate(endpoints):
                point_sums[:, idx] += _scaled_weighted_values(sample[:, pair, part], mant, shift)
        for chain in range(chains):
            if total[chain] == 0.0:
                exponent[chain] = 0
        wb_num = total[:, None, None, None]
        averaged = np.divide(numerator, wb_num, out=np.full_like(numerator, np.nan), where=wb_num > 0.0)
        wb_pts = total[:, None, None]
        points = np.divide(point_sums, wb_pts, out=np.full_like(point_sums, np.nan), where=wb_pts > 0.0)
    else:
        from cpp_cpu.ope_analysis import _anchor_mean
        total, exponent, _, _, means = reduced
        averaged = np.stack([_anchor_mean(means[:, [slots[pair] for pair in mapping[lag]]])
                             for lag in lags], axis=1) if lags else np.empty((chains, 0, 3, width))
        points = np.stack([means[:, pair, part] for pair, part in endpoints], axis=1) if endpoints else np.empty((chains, 0, width))
    cw_float = np.array(
        [xf_to_float((float(total[c]), int(exponent[c]))) for c in range(chains)],
        dtype=np.float64,
    )
    out = dict(
        means_2pt=decode(averaged[:, :, 0]),
        means_1pt_t2=decode(averaged[:, :, 1], True),
        means_1pt_t1=decode(averaged[:, :, 2], True),
        means_1pt_by_time=decode(points, True),
        chain_weights_xf=(total, exponent),
        chain_weights=cw_float,
    )
    if plan is not None:
        out['operator_plan_fingerprint'] = plan.fingerprint
        out['operator_specs'] = [operator_spec(op) for op in plan.operators]
        if plan.block_metadata:
            out['block_metadata'] = plan.block_metadata
    if slices is not None and dt is not None:
        min_ext_slices = min(min(t1, int(slices) - t2) for t1, t2 in pairs)
        labels = list(singlet_labels) if singlet_labels is not None else ['V0', 'V2', 'V4'][:1 + (n >= 3) + (n >= 5)]
        out.update(
            n=int(n),
            theta=float(int(slices) * float(dt)),
            slices=int(slices),
            dt=float(dt),
            n_anchors=int(n_anchors),
            min_buffer=int(min_buffer),
            min_exterior_buffer_tau=float(min_ext_slices * float(dt)),
            taus=[float(d * float(dt)) for d in lags],
            tau_steps=[int(d) for d in lags],
            unique_times=[int(t) for t in times],
            step_map={int(d): [list(p) for p in mapping[d]] for d in lags},
            singlet_labels=labels,
            count=int(len(corr) if count is None else count),
        )
    return out


def run_chains_cpp(
    n, g, theta, slices, warmup, sweeps, chains, rng_or_seed, step,
    method='pcn', backend='banded', *,
    angular=False, multipoles=False, correlator_tau_steps=None,
    measure_every=1, measure_offset=0, n_anchors=1, min_buffer=0, anchor_grid_step=None,
    avg_spatial=True, auto_tune_step=False, higher_order=False, operators=None,
    ope_operators=None, ope_triples=None, store_raw_ope=True,
    bridge_weight=0.0, bridge_theta0=0.9,
    initial_fields=None, initial_steps=None, return_state=False, timer=None,
    propagator='joint', fss_lmax=None,
):
    """Streaming zero-tape native C++17 drop-in for afqmc.run_chains_raw."""
    if backend != 'banded':
        raise ValueError("engine='cpp' requires backend='banded'")
    if angular:
        raise ValueError("engine='cpp' does not support angular=True")
    if method not in ('pcn', 'mala'):
        raise ValueError('method must be pcn or mala')
    for arg_name, arg_val, min_v in (
        ('n', n, 1), ('slices', slices, 2), ('warmup', warmup, 0),
        ('sweeps', sweeps, 1), ('chains', chains, 1),
        ('measure_every', measure_every, 1), ('measure_offset', measure_offset, 0),
        ('n_anchors', n_anchors, 1), ('min_buffer', min_buffer, 0),
    ):
        if not isinstance(arg_val, (int, np.integer)) or isinstance(arg_val, bool) or arg_val < min_v:
            raise ValueError(f'require integer {arg_name} >= {min_v}')
    n, slices, warmup, sweeps, chains = int(n), int(slices), int(warmup), int(sweeps), int(chains)
    measure_every, measure_offset = int(measure_every), int(measure_offset)
    n_anchors, min_buffer = int(n_anchors), int(min_buffer)
    if slices % 2 != 0:
        raise ValueError('require even slices >= 2')
    g, theta = float(g), float(theta)
    bridge_weight, bridge_theta0 = float(bridge_weight), float(bridge_theta0)
    if not np.isfinite(g) or not 0.0 <= g <= 4.0 or not np.isfinite(theta) or theta <= 0.0:
        raise ValueError('require finite 0 <= g <= 4 and theta > 0')
    if not np.isfinite(bridge_weight) or bridge_weight < 0.0:
        raise ValueError('bridge_weight must be finite and >= 0')
    if not np.isfinite(bridge_theta0) or bridge_theta0 <= 0.0:
        raise ValueError('bridge_theta0 must be finite and > 0')
    if initial_steps is not None:
        cur_step = np.array(initial_steps, dtype=np.float64, copy=True)
        if cur_step.shape != (chains,):
            raise ValueError(f'initial_steps shape {cur_step.shape} != {(chains,)}')
    else:
        cur_step = np.full(chains, float(step), dtype=np.float64)
    f_tiny = np.finfo(np.float64).tiny
    with np.errstate(over='ignore', under='ignore', invalid='ignore'):
        step_sq = cur_step * cur_step
        half_step_sq = 0.5 * step_sq
        two_step_sq = 2.0 * step_sq
    if (
        not np.all(np.isfinite(cur_step)) or np.any(cur_step <= 0.0)
        or not np.all(np.isfinite(step_sq)) or np.any(step_sq < f_tiny)
        or not np.all(np.isfinite(half_step_sq)) or np.any(half_step_sq < f_tiny)
        or not np.all(np.isfinite(two_step_sq)) or np.any(two_step_sq <= 0.0)
    ):
        raise ValueError('step must be positive, finite, and have normal float64 square')
    if method == 'pcn' and np.any(cur_step > 1.0):
        raise ValueError('pCN step must not exceed 1')

    start = perf_counter()
    rng = rng_or_seed if isinstance(rng_or_seed, np.random.Generator) else np.random.default_rng(rng_or_seed)
    dt = theta / slices

    with timer.phase('init') if timer is not None else nullcontext():
        eng = _cached_engine(n, g, dt, bridge_theta0, avg_spatial, higher_order, operators,
                             propagator,fss_lmax)
        nf = eng.ch.n_fields
        if initial_fields is not None:
            fields = array(initial_fields, np.float64, (slices, chains, nf)).copy()
        else:
            fields = np.ascontiguousarray(rng.normal(size=(slices, chains, nf)), dtype=np.float64)
        rng_states = np.frombuffer(rng.bytes(chains * 32), dtype=np.uint64).reshape(chains, 4).copy()
        zero_rows = np.all(rng_states == 0, axis=1)
        if np.any(zero_rows):
            rng_states[zero_rows, 0] = np.uint64(0x9E3779B97F4A7C15)

    if correlator_tau_steps is not None and len(correlator_tau_steps) > 0:
        pairs, mapping = build_time_pairs(slices, correlator_tau_steps, n_anchors=n_anchors,
                                          min_buffer=min_buffer, anchor_grid_step=anchor_grid_step)
    else:
        pairs, mapping = [], {}
    joint = _prepare_ope(eng, slices, ope_operators, ope_triples, pairs, mapping)
    plan = joint.pair_plan if joint else eng.plan
    width = plan.width if plan else eng.width
    first_meas = (measure_every - (measure_offset % measure_every)) % measure_every
    n_corr_sweeps = (
        (sweeps - 1 - first_meas) // measure_every + 1
        if (len(pairs) > 0 and first_meas < sweeps)
        else 0
    )

    indices = np.ascontiguousarray(pairs, dtype=np.int32).reshape(-1, 2)
    steps_arr = np.ascontiguousarray(cur_step, dtype=np.float64).copy()
    accepts_out = np.zeros(chains, dtype=np.int64)
    weights = np.empty((sweeps, chains), dtype=np.float64)
    obs = np.empty((sweeps, chains, 8), dtype=np.float64)
    compact_ope = joint is not None and not store_raw_ope
    corr = None if compact_ope else np.empty((n_corr_sweeps, chains, len(pairs), 3, width), dtype=np.float64)
    times = np.zeros(3, dtype=np.float64)

    run_fn = eng.lib.dq_run_live if plan is None else eng.lib.dq_run_live_plan
    prefix = (ct.byref(eng.tables),) if plan is None else (ct.byref(eng.tables), ct.byref(plan.native))
    if compact_ope:
        run_fn = eng.lib.dq_run_live_plan_ope_accum
        tail = (ptr(times),) + joint.allocate_accum(chains, len(pairs))
    else:
        if joint:
            run_fn = eng.lib.dq_run_live_plan_ope
        tail = (ptr(corr), ptr(times)) + (joint.allocate(n_corr_sweeps, chains) if joint else ())
    fss = None if fss_lmax is None else np.empty((sweeps,chains,3*(fss_lmax+1)+1))
    if eng.extended is not None:
        run_fn = eng.lib.dq_run_live_extended_accum if compact_ope else eng.lib.dq_run_live_extended
        prefix = (ct.byref(eng.tables),None if plan is None else ct.byref(plan.native))
        if joint is None:
            tail += (None,0,None,None)
        tail += (ct.byref(eng.extended),None if fss is None else ptr(fss))
    run_fn(
        *prefix, slices, chains, warmup, sweeps,
        int(method == 'mala'), int(bool(auto_tune_step)), float(bridge_weight),
        measure_every, measure_offset, len(pairs),
        *map(ptr, (indices, fields, rng_states, steps_arr, accepts_out, weights, obs)), *tail,
    )
    joint_result = joint.result(corr, weights[first_meas::measure_every], pairs, dt) if joint else None

    if timer is not None:
        timer.add('cpp_sweep', float(times[0]), calls=(warmup + sweeps) * slices * chains)
        timer.add('equal_measure', float(times[1]), calls=sweeps * chains)
        if n_corr_sweeps > 0:
            timer.add('correlator_wick', float(times[2]), calls=n_corr_sweeps * chains * len(pairs))

    corr_data = None
    if n_corr_sweeps > 0:
        meas_idx = np.arange(first_meas, sweeps, measure_every, dtype=np.int64)
        corr_data = aggregate(
            corr, weights[meas_idx], pairs, mapping, n,
            slices=slices, dt=dt, n_anchors=n_anchors,
            min_buffer=min_buffer, singlet_labels=eng.singlet_labels, plan=plan,
            reduced=joint.pair_reduced if joint else None, count=n_corr_sweeps,
        )
        if anchor_grid_step is not None:
            corr_data['anchor_grid_step'] = int(anchor_grid_step)

    out = {
        'samples': np.ascontiguousarray(obs[..., :2], dtype=np.float64),
        'weights': weights,
        'angular_samples': None,
        'multipole_samples': np.ascontiguousarray(obs[..., 2:], dtype=np.float64) if multipoles else None,
        'correlator_data': corr_data,
        'accepts': accepts_out.astype(int, copy=False),
        'tuned_step': float(np.mean(steps_arr)),
        'tuned_step_by_chain': steps_arr.copy(),
        'bridge_weight': float(bridge_weight),
        'bridge_theta0': float(bridge_theta0),
        'weight_log_scale': float(_bridge_weight_log_scale(bridge_weight)),
        'wall_seconds': perf_counter() - start,
    }
    if return_state:
        out['final_fields'] = fields
        out['rng_state'] = rng.bit_generator.state
    if joint:
        out.update(joint_result)
    if fss is not None:
        out.update(fss_samples=fss,fss_lmax=int(fss_lmax))
    out['propagator'] = propagator
    return out


def replay_inputs(n, g, dt, length, chains, total, seed):
    rng = np.random.default_rng(seed)
    nf = BandedChannels(n, g, dt).n_fields
    initial = rng.normal(size=(length, chains, nf))
    return initial, rng.normal(size=(total, length, chains, nf)), rng.random((total, length, chains))

# Dynamic operator plans retain the original ABI above for default runs.
from cpp_cpu.operators import (SpinFlip1Body, Diag1Body, OneBodyCustomMatrix, PairSingletBlock,
    PairStress, PairStressGEVP, SpinRaisingPure, SpinRaisingInserted, SpinRaisingCustomMatrix, PluginOperator,
    standard_operators, higher_order_operators, parse_operator_spec, operator_plan_fingerprint,
    operator_spec, spherical_harmonic_bands, pair_stress_tensor_coefficients)


class ChannelDesc(ct.Structure):
    _fields_ = [(name, I) for name in ('opcode', 'rank', 'ell', 'avg_spatial',
        'valley_sign', 'spin_sign', 'left_matrix', 'right_matrix', 'legacy_slot', 'component')] + [('scale', D), ('width', I)]


class OperatorPlan(ct.Structure):
    _fields_ = [(name, I) for name in ('count', 'width', 'lmax', 'nmatrices')] + [
        ('channels', P), ('bands', P), ('matrices', P)]


class CompiledPlan:
    def __init__(self, n, operators, avg_spatial=True):
        self.operators = tuple(parse_operator_spec(op) for op in operators)
        if not self.operators or len({op.name for op in self.operators}) != len(self.operators):
            raise ValueError('operators must be nonempty and have unique names')
        self.fingerprint = operator_plan_fingerprint(self.operators, n=n, avg_spatial=avg_spatial)
        self.lmax = max([getattr(op, 'L', 0) for op in self.operators] + [2])
        harm = spherical_harmonic_bands(n, self.lmax)
        self.bands = np.zeros((self.lmax+1, self.lmax+1, n))
        for ell, bands in harm.items():
            for m, v in bands:
                self.bands[ell, m, :len(v)] = v
        baseline = standard_operators(n)
        legacy_names = dict(zip(NAMES, range(10)))
        legacy_names.update(singlet_S=10, stress_Tmn=19)
        def physics_key(op):
            item = operator_spec(op)
            item.pop('name')
            # The actual magnetic average is compared below after inheritance.
            item.pop('avg_spatial', None)
            return repr(item)
        legacy_keys = {physics_key(op): legacy_names[op.name] for op in baseline}
        desc, matrices, self.layout = [], [], []
        self.block_metadata = {}
        matrix_keys, angular_ids = [], {}
        def intern(block):
            arrays = [np.ascontiguousarray(matrix, dtype=np.complex128) for matrix in block]
            keys = [matrix.tobytes() for matrix in arrays]
            for start in range(len(matrix_keys) - len(keys) + 1):
                if matrix_keys[start:start + len(keys)] == keys:
                    return start
            start = len(matrices)
            matrices.extend(arrays)
            matrix_keys.extend(keys)
            return start
        width = 0
        kinds = (SpinFlip1Body, Diag1Body, PairSingletBlock, PairStress,
                 SpinRaisingPure, SpinRaisingInserted, SpinRaisingCustomMatrix)
        k = 1 + (n >= 3) + (n >= 5)
        for op in self.operators:
            rank = getattr(op, 'rank', 0)
            ell = getattr(op, 'L', 0)
            avg = avg_spatial if getattr(op, 'avg_spatial', None) is None else op.avg_spatial
            if isinstance(op, Diag1Body):
                if op.avg_spatial is True:
                    raise ValueError('Diag1Body uses M=0; avg_spatial=True is unsupported')
                avg = False
            if rank > 2*n:
                raise ValueError('rank exceeds 2N single-spin dimension')
            if isinstance(op, (PairStress, PairStressGEVP)) and n < 2:
                raise ValueError('pair stress requires N >= 2')
            if isinstance(op, PairStressGEVP):
                avg = bool(avg) and op.M is None
                ell = 2 + (op.M if op.M is not None else 0)
            legacy = legacy_keys.get(physics_key(op), -1)
            if isinstance(op, (SpinRaisingPure, SpinRaisingInserted)) and not op.legacy:
                legacy = -1
            if avg != (False if isinstance(op, Diag1Body) else avg_spatial):
                legacy = -1
            left = right = -1
            if legacy < 0 and isinstance(op, (SpinRaisingCustomMatrix, OneBodyCustomMatrix)):
                if np.shape(op.A_L) != (2*n, 2*n):
                    raise ValueError('custom matrices must have shape (2N, 2N)')
                left = intern([op.A_L])
                right = intern([op.A_R])
            elif legacy < 0 and hasattr(op, 'valley'):
                key = (ell, op.valley, bool(avg))
                if key not in angular_ids:
                    modes = harm[ell] if avg else harm[ell][:1]
                    block = []
                    for m, vec in modes:
                        y = np.diag(vec, -m)
                        block.append(np.kron(y, op.valley))
                        if m:
                            block.append(np.kron(y.T, op.valley))
                    expected = 2*ell+1 if avg else 1
                    block.extend(np.zeros((2*n, 2*n)) for unused in range(expected-len(block)))
                    angular_ids[key] = intern(block)
                left = right = angular_ids[key]
            if isinstance(op, PairStressGEVP):
                count = 1 + (n >= 4)
                shape, endpoint_shape, opcode = (count, count), None, 8
                magnetic_components = list(range(-2, 3)) if avg else [ell-2]
                coefficients = []
                for J in [n-1, n-3][:count]:
                    for M in magnetic_components:
                        tensor = np.zeros((2*n, 2*n), dtype=np.complex128)
                        m, values = pair_stress_tensor_coefficients(J, M)
                        tensor[m+M+J, m+J] = values
                        coefficients.append(tensor)
                left = intern(coefficients)
                self.block_metadata[op.name] = {
                    'kind': 'PairStressGEVP', 'L': 2,
                    'labels': ['V0_pair_L2', 'V2_pair_L2'][:count],
                    'pair_J': [n-1, n-3][:count],
                    'magnetic_components': magnetic_components,
                    'spatial_average': bool(avg),
                    'normalization': 'sum_m |C_m^(J,M)|^2=1; positive M=0 quadrupole',
                    'coefficient_convention': '(-1)^(J-m) CG(J,m+M;J,-m|2,M)',
                    'convention_version': op.convention_version,
                    'late_operator': 'adjoint before Wick contraction',
                    'one_point_policy': 'symmetry_known_zero',
                    'component': op.component,
                }
            elif isinstance(op, PluginOperator):
                shape = op.output_shape
                endpoint_shape = op.endpoint_shape
                opcode = op.opcode
            elif isinstance(op, OneBodyCustomMatrix):
                opcode = 1 if op.kind == 'flip' else 2
                shape = ()
                endpoint_shape = () if op.kind == 'diag' else None
            else:
                opcode = kinds.index(type(op)) + 1
                shape = (k, k) if isinstance(op, PairSingletBlock) else ()
                has_endpoint = isinstance(op, (Diag1Body, PairSingletBlock, PairStress))
                endpoint_shape = (k,) if isinstance(op, PairSingletBlock) else (() if has_endpoint else None)
            size = int(np.prod(shape, dtype=int))
            component = int(getattr(op, 'component', 'real') == 'imag')
            identity_valley = hasattr(op, 'valley') and np.array_equal(op.valley, np.eye(2))
            descriptor = ChannelDesc(opcode, rank, ell, int(bool(avg)),
                1 if identity_valley else -1, getattr(op, 'spin_sign', -1),
                left, right, legacy, component, float(getattr(op, 'scale', 1.0)), size)
            desc.append(descriptor)
            self.layout.append((op.name, width, size, shape, endpoint_shape))
            width += size
        self.descriptors = (ChannelDesc * len(desc))(*desc)
        self.matrices = np.ascontiguousarray(matrices, dtype=np.complex128).reshape(-1, 2*n, 2*n)
        self.width = width
        self.native = OperatorPlan(len(desc), width, self.lmax, len(matrices),
            ct.cast(self.descriptors, P), ptr(self.bands), ptr(self.matrices))


def unpack_plan(raw, plan, endpoint=False):
    out = {}
    for name, start, size, shape, endpoint_shape in plan.layout:
        target_shape = endpoint_shape if endpoint else shape
        if target_shape is None:
            continue
        count = int(np.prod(target_shape, dtype=int))
        value = raw[..., start:start+count]
        out[name] = value.reshape(value.shape[:-1] + target_shape)
    return out


def aggregate_plan(corr, weights, pairs, mapping, n, plan, **kwargs):
    return aggregate(corr, weights, pairs, mapping, n, plan=plan, **kwargs)


class _OpeMeasurement:
    def __init__(self, engine, slices, specs, triples):
        from cpp_cpu.ope import CompiledTriplePlan, required_two_point_operators
        self.plan = specs if isinstance(specs, CompiledTriplePlan) else CompiledTriplePlan(engine.ch.n, specs)
        self.n = engine.ch.n
        self.slices = slices
        if self.plan.n != self.n:
            raise ValueError('OPE plan dimension differs from engine')
        self.triples = []
        for t in triples:
            if (len(t) != 3 or any(isinstance(x, (bool, np.bool_)) or
                    not isinstance(x, (int, np.integer)) for x in t) or
                    not 0 <= t[0] <= t[1] <= t[2] <= slices):
                raise ValueError('expected integer triple 0 <= t1 <= tm <= t2 <= slices')
            self.triples.append(tuple(map(int, t)))
        if not self.triples or len(set(self.triples)) != len(self.triples):
            raise ValueError('OPE time triples must be nonempty and unique')
        self.indices = np.ascontiguousarray(self.triples, dtype=np.int32)
        avg = bool(engine.tables.avg)
        base = engine.plan.operators if engine.plan else standard_operators(self.n, avg_spatial=avg)
        ops = {op.name: op for op in base}
        for op in required_two_point_operators(self.plan.specs, self.n):
            if op.name in ops and operator_spec(ops[op.name]) != operator_spec(op):
                raise ValueError('incompatible OPE normalization operator ' + op.name)
            ops[op.name] = op
        self.pair_plan = CompiledPlan(self.n, ops.values(), avg)

    def allocate(self, sweeps, chains):
        self.raw = np.empty((sweeps, chains, len(self.triples), 3, self.plan.width))
        return ct.byref(self.plan.native), len(self.indices), ptr(self.indices), ptr(self.raw)

    def allocate_accum(self, chains, npairs):
        self.raw = None
        wm = np.empty(chains)
        we = np.empty(chains, np.int64)
        pair_means = np.empty((chains, npairs, 3, self.pair_plan.width))
        self.pair_reduced = (wm, we, None, None, pair_means)
        shape = (chains, len(self.triples), 3, self.plan.width)
        self.triple_reduced = (wm, we, np.empty(shape), np.empty(shape, np.int64), np.empty(shape))
        return (ct.byref(self.plan.native), len(self.indices), ptr(self.indices),
                ptr(wm), ptr(we), None, None, ptr(pair_means), *map(ptr, self.triple_reduced[2:]))

    def result(self, corr, weights, pairs, dt):
        from cpp_cpu.ope_analysis import aggregate_ope_reduced, reduce_weighted_xf
        data = None
        if len(weights):
            if self.raw is not None:
                self.pair_reduced = reduce_weighted_xf(corr, weights, numerators=False)
                self.triple_reduced = reduce_weighted_xf(self.raw, weights)
            means = self.pair_reduced[4]
            pair_data = dict(pairs=list(pairs),
                             chain_weights_xf=self.pair_reduced[:2],
                             operator_plan_fingerprint=self.pair_plan.fingerprint)
            for row, key in enumerate(('means_2pt', 'means_1pt_t2', 'means_1pt_t1')):
                pair_data[key] = unpack_plan(means[:, :, row], self.pair_plan, row != 0)
            data = aggregate_ope_reduced(self.triple_reduced, len(weights), self.triples,
                n=self.n, plan=self.plan, slices=self.slices, dt=dt, pair_data=pair_data)
        return dict(triples=self.triples, raw_triples=self.raw, ope_data=data)


def _prepare_ope(engine, slices, specs, triples, pairs, mapping):
    if specs is None and triples is None:
        return None
    if specs is None or triples is None:
        raise ValueError('supply both ope_operators and ope_triples')
    if not hasattr(engine.lib, 'dq_run_plan_ope'):
        raise RuntimeError('native library lacks the OPE ABI; rebuild cpp_cpu')
    from cpp_cpu.ope import required_pairs_for_triples
    joint = _OpeMeasurement(engine, slices, specs, triples)
    existing = set(pairs)
    for pair in required_pairs_for_triples(joint.triples, slices):
        if pair not in existing:
            pairs.append(pair)
            mapping.setdefault(pair[1] - pair[0], []).append(pair)
            existing.add(pair)
    return joint


def measure_triple_cpp(n, g, dt, greens, *, ope_operators):
    """Measure one ordered Green triple, or a batch, returning three dictionaries.

    Input contains six densities (early, middle, late; up then down) followed by
    (hu,hd,gu,gd) on each of (early,middle), (middle,late), and (early,late).
    On a coincident edge supply H=rho and G=I-rho in the indicated order.
    """
    from cpp_cpu.ope import CompiledTriplePlan, TriplePluginOperator
    plan = (ope_operators if isinstance(ope_operators, CompiledTriplePlan)
            else CompiledTriplePlan(n, ope_operators))
    if plan.n != n:
        raise ValueError('OPE plan dimension differs from input')
    packed = np.asarray(greens, dtype=np.complex128)
    if (packed.ndim not in (3, 4) or packed.shape[0] != 18 or
            packed.shape[-2:] != (2*n, 2*n) or not np.isfinite(packed).all()):
        raise ValueError('expected 18 finite (2N,2N) or (chains,2N,2N) Green matrices')
    single = packed.ndim == 3
    if single:
        packed = packed[:, None]
    eng = _cached_engine(n, g, dt, .9, True)
    if not hasattr(eng.lib, 'dq_measure_triple_plan'):
        raise RuntimeError('native library lacks the OPE ABI; rebuild cpp_cpu')
    raw = np.empty((packed.shape[1], 3, plan.width))
    for chain in range(len(raw)):
        batch = np.ascontiguousarray(packed[:, chain])
        eng.lib.dq_measure_triple_plan(ct.byref(eng.tables), ct.byref(plan.native),
                                       ptr(batch), ptr(raw[chain]))
    output = ({}, {}, {})
    for spec, (name, start, width) in zip(plan.specs, plan.layout):
        shape = spec.output_shape if isinstance(spec, TriplePluginOperator) else ()
        for part in range(3):
            count = width if shape else 1
            values = raw[:, part, start:start+count].reshape((len(raw),) + shape)
            output[part][name] = values[0] if single else values
    return output


def measure_pair_cpp(n, g, dt, greens, *, avg_spatial=True, higher_order=False, operators=None):
    """Return (two_point, endpoint_t2, endpoint_t1) dictionaries.

    Eight Green matrices have shape (chains, 2N, 2N), or (2N, 2N).
    Unbatched input gives unbatched outputs. Use distinct named real/imag
    specifications to reconstruct complex off-diagonal GEVP entries.
    """
    if len(greens) != 8:
        raise ValueError('greens must contain eight matrices')
    shapes = [np.shape(x) for x in greens]
    if any(shape != shapes[0] for shape in shapes):
        raise ValueError('all eight Green matrices must have equal shape')
    single = shapes[0] == (2*n, 2*n)
    if not single and (len(shapes[0]) != 3 or shapes[0][1:] != (2*n, 2*n)):
        raise ValueError('Green matrices must have shape (chains, 2N, 2N)')
    if operators is None and not higher_order:
        operators = standard_operators(n)
    eng = _cached_engine(n, g, dt, .9, avg_spatial, higher_order, operators)
    packed = np.asarray(greens, dtype=np.complex128)
    if single:
        packed = packed[:, None]
    if not np.isfinite(packed).all():
        raise ValueError('Green matrices must be finite')
    raw = np.empty((packed.shape[1], 3, eng.width))
    for chain in range(len(raw)):
        values = np.ascontiguousarray(packed[:, chain])
        eng.lib.dq_measure_pair_plan(ct.byref(eng.tables), ct.byref(eng.plan.native), ptr(values), ptr(raw[chain]))
    if single:
        raw = raw[0]
    return tuple(unpack_plan(raw[..., part, :], eng.plan, part != 0) for part in range(3))


def summarize_plan_correlators(data, specs, *, deterministic_weights=None,
                               calibration_diagnostics=False, return_jackknife=False):
    """Summarize the complete plan once, preserving reference calibration.

    The first pair block uses the singlet GEVP path. Generic plugin arrays are
    raw scalar component curves; array shape never implies a GEVP or VEV
    subtraction. Names alone never confer built-in physics or calibration.
    ``calibration_diagnostics`` enables joint jackknife exports for scalar plans.
    ``return_jackknife`` additionally exports paired gap replicas with plan names.
    """
    from copy import deepcopy
    from so5_sphere_qmc.correlators import summarize_correlators
    ops = [parse_operator_spec(op) for op in specs]
    groups = ('means_2pt', 'means_1pt_t2', 'means_1pt_t1', 'means_1pt_by_time')
    prepared = dict(data)
    prepared['block_metadata'] = {}
    for group in groups:
        prepared[group] = {}
    used = set(op.name for op in ops)
    renamed, plugin_components, pairs = {}, {}, []
    reference = {op.name: op for op in higher_order_operators(int(data.get('n', 5)))}
    reserved = set(NAMES) | {'singlet_S', 'stress_Tmn', 't3', 't4', 't5', 'dt3', 'dt4', 'hook_21', 'hook_31'}
    def signature(op):
        value = operator_spec(op)
        for key in ('name', 'legacy', 'avg_spatial'):
            value.pop(key, None)
        return value
    def unique(name):
        while name in used:
            name += '#'
        used.add(name)
        return name
    for op in ops:
        if isinstance(op, PairSingletBlock):
            pairs.append(op)
            continue
        values = np.asarray(data['means_2pt'][op.name])
        shape = values.shape[2:]
        if isinstance(op, PairStressGEVP) and op.component == 'real':
            meta = data.get('block_metadata', {}).get(op.name)
            if meta is None or meta.get('kind') != 'PairStressGEVP':
                raise ValueError('missing stress GEVP block provenance for ' + op.name)
            if op.name in reserved:
                raise ValueError('stress block name conflicts with a reserved scalar or singlet channel')
            prepared['block_metadata'][op.name] = meta
            prepared['means_2pt'][op.name] = values
            continue
        if shape:
            for index in np.ndindex(shape):
                name = unique(op.name + '[' + ','.join(map(str, index)) + ']')
                prepared['means_2pt'][name] = values[(slice(None), slice(None)) + index]
                plugin_components[name] = (op.name, list(index))
            continue
        name = op.name
        matches_reference = name in reference and signature(op) == signature(reference[name])
        if name in reserved and not matches_reference:
            name = unique('operator:' + name)
            renamed[name] = op.name
        for group in groups:
            if op.name in data.get(group, {}) and (not isinstance(op, PluginOperator) or group == 'means_2pt'):
                prepared[group][name] = data[group][op.name]
        if isinstance(op, PluginOperator):
            plugin_components[name] = (op.name, [])
    if pairs:
        pairs.sort(key=lambda op: op.name != 'singlet_S')
        first = pairs[0]
        for group in groups:
            if first.name in data.get(group, {}):
                prepared[group]['singlet_S'] = data[group][first.name]
        if first.name != 'singlet_S':
            renamed['singlet_S'] = first.name
    if not prepared['means_2pt']:
        raise ValueError('cannot summarize an empty operator plan')
    result = summarize_correlators(prepared, deterministic_weights=deterministic_weights,
                                   calibration_diagnostics=calibration_diagnostics,
                                   return_jackknife=return_jackknife)
    for internal, (parent, index) in plugin_components.items():
        channel = result['channels'][internal]
        channel['operator_name'] = parent
        channel['component_index'] = index
        channel['curve_kind'] = 'raw plugin component; no disconnected subtraction'
    # Additional pair aliases usually contain identical native measurements.
    for op in pairs[1:]:
        equal = all(np.array_equal(data.get(group, {}).get(op.name), data.get(group, {}).get(pairs[0].name)) for group in groups)
        source = result
        if not equal:
            alternate = dict(prepared)
            for group in groups:
                alternate[group] = dict(prepared[group])
                if op.name in data.get(group, {}):
                    alternate[group]['singlet_S'] = data[group][op.name]
            source = summarize_correlators(alternate, deterministic_weights=deterministic_weights,
                                           calibration_diagnostics=calibration_diagnostics,
                                           return_jackknife=return_jackknife)
        result['channels'][op.name] = deepcopy(source['channels']['singlet_S'])
        if return_jackknife and 'singlet_S' in source['gap_jackknife']['channels']:
            src = source['gap_jackknife']
            idx = src['channels'].index('singlet_S')
            replicas = [row[idx] for row in src['replicates']]
            result['gap_jackknife']['channels'].append(op.name)
            result['gap_jackknife']['estimates'].append(src['estimates'][idx])
            for row, value in zip(result['gap_jackknife']['replicates'], replicas):
                row.append(value)
        dimensions = source['self_calibrated']['dimensions']
        if 'singlet_S' in dimensions:
            result['self_calibrated']['dimensions'][op.name] = deepcopy(dimensions['singlet_S'])
    # Apply renaming simultaneously, including dimensions (avoids name swaps).
    for mapping in (result['channels'], result['self_calibrated']['dimensions']):
        original = dict(mapping)
        mapping.clear()
        mapping.update((renamed.get(key, key), value) for key, value in original.items())
    for covariance in (result.get("gap_covariance"), result.get("gap_jackknife"),
                       result.get("self_calibrated", {}).get("dimension_covariance")):
        if covariance is not None:
            covariance["channels"] = [renamed.get(key, key) for key in covariance["channels"]]
    return result
