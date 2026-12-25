"""Decode downloaded GPU sufficient statistics; no field or Wick work on CPU."""
import numpy as np


NAMES = (
    "phi_perp", "dphi", "ddphi", "current_J", "dJ", "phi_para",
    "dphi_para", "rho_odd_L2", "tensor_T", "dT",
)
HIGHER_NAMES = (
    ("hook_21", 3), ("t3", 3), ("dt3", 4), ("hook_31", 4),
    ("t4", 4), ("dt4", 5), ("t5", 5),
)


def unpack_higher(raw, n):
    """Decode the fixed 7-channel opt-in higher-order spin-raising layout."""
    raw = np.asarray(raw, dtype=np.float64)
    if raw.shape[-1:] != (len(HIGHER_NAMES),):
        raise ValueError("higher-order channel axis must have width 7")
    return {name: raw[..., i] for i, (name, min_n) in enumerate(HIGHER_NAMES) if n >= min_n}


def unpack(raw, n, endpoint=False):
    """Decode the fixed 20-channel CPU/CUDA interchange layout."""
    raw = np.asarray(raw, dtype=np.float64)
    if raw.shape[-1:] != (20,):
        raise ValueError("correlator channel axis must have width 20")
    width = 1 + (n >= 3) + (n >= 5)
    result = {
        name: raw[..., i]
        for i, name in enumerate(NAMES)
        if (not endpoint or i in (5, 6, 7)) and (n >= 3 or i not in (2, 4, 7))
    }
    result["singlet_S"] = (
        raw[..., 10:10 + width] if endpoint else
        raw[..., 10:19].reshape(raw.shape[:-1] + (3, 3))[..., :width, :width]
    )
    if n >= 2:
        result["stress_Tmn"] = raw[..., 19]
    return result


def export(n, dt, slices, pairs, mapping, n_anchors, min_buffer, count,
           num, pts, mant, exp, higher_num=None, *, plan=None, anchor_grid_step=None):
    """Return reference-compatible correlator metadata and per-chain means.

    Inputs num[C, lag, 3*width] and pts[C, time, width] share the per-chain binary
    exponent exp[C] with the canonical total-weight mantissa mant[C].
    Lags and unique endpoints are sorted in increasing integer slice order.
    """
    pairs = [tuple(map(int, pair)) for pair in pairs]
    lags = sorted(mapping)
    times = sorted({t for pair in pairs for t in pair})
    mant = np.asarray(mant, dtype=np.float64)
    exp = np.asarray(exp)
    if (mant.ndim != 1 or exp.shape != mant.shape or exp.dtype.kind not in "iu"
            or not np.isfinite(mant).all() or np.any(exp < -100000) or np.any(exp > 100000)
            or not np.all(((mant == 0) & (exp == 0)) | ((mant >= .5) & (mant < 1)))):
        raise ValueError("invalid canonical GPU chain weights")
    if count < 1 or not pairs or not lags:
        raise ValueError("no correlator measurements accumulated")
    chains = len(mant)
    width = plan.width if plan is not None else 20
    num = np.asarray(num, dtype=np.float64)
    pts = np.asarray(pts, dtype=np.float64)
    if num.shape == (chains, len(lags), 3, width):
        num = num.reshape(chains, len(lags), 3*width)
    if num.shape != (chains, len(lags), 3*width) or pts.shape != (chains, len(times), width):
        raise ValueError("GPU correlator aggregate shape mismatch")
    if not np.isfinite(num).all() or not np.isfinite(pts).all():
        raise FloatingPointError("nonfinite GPU correlator aggregate")
    averaged = np.divide(num, mant[:, None, None], out=np.full_like(num, np.nan),
                         where=mant[:, None, None] > 0).reshape(chains, len(lags), 3, width)
    points = np.divide(pts, mant[:, None, None], out=np.full_like(pts, np.nan),
                       where=mant[:, None, None] > 0)
    exp = exp.astype(np.int64, copy=False)
    with np.errstate(over="ignore", under="ignore"):
        weights = np.ldexp(mant, exp)
    if plan is None:
        decode = lambda row, endpoint=False: unpack(row, n, endpoint)
    else:
        from cpp_cpu.wrapper import unpack_plan
        decode = lambda row, endpoint=False: unpack_plan(row, plan, endpoint)
    means_2pt = decode(averaged[:, :, 0])
    if higher_num is not None:
        higher_num = np.asarray(higher_num, dtype=np.float64)
        if higher_num.shape != (chains, len(lags), len(HIGHER_NAMES)):
            raise ValueError("GPU higher-order correlator aggregate shape mismatch")
        if not np.isfinite(higher_num).all():
            raise FloatingPointError("nonfinite GPU higher-order correlator aggregate")
        higher_avg = np.divide(higher_num, mant[:, None, None], out=np.full_like(higher_num, np.nan),
                               where=mant[:, None, None] > 0)
        means_2pt.update(unpack_higher(higher_avg, n))
    data = {
        "n": int(n), "theta": float(slices * dt), "slices": int(slices),
        "dt": float(dt), "n_anchors": int(n_anchors), "min_buffer": int(min_buffer),
        "min_exterior_buffer_tau": float(min(min(a, slices-b) for a, b in pairs)*dt),
        "taus": [float(lag*dt) for lag in lags], "tau_steps": list(map(int, lags)),
        "unique_times": times,
        "step_map": {int(lag): [list(pair) for pair in mapping[lag]] for lag in lags},
        "singlet_labels": ["H_pair"] + (["V2_pair"] if n >= 3 else [])
                           + (["V4_pair"] if n >= 5 else []),
        "count": int(count), "chain_weights": weights, "chain_weights_xf": (mant, exp),
        "means_2pt": means_2pt,
        "means_1pt_t2": decode(averaged[:, :, 1], True),
        "means_1pt_t1": decode(averaged[:, :, 2], True),
        "means_1pt_by_time": decode(points, True),
    }
    if anchor_grid_step is not None:
        data["anchor_grid_step"] = int(anchor_grid_step)
    if plan is not None:
        from cpp_cpu.operators import operator_spec
        data.update(operator_plan_fingerprint=plan.fingerprint,
                    operator_specs=[operator_spec(op) for op in plan.operators],
                    block_metadata=plan.block_metadata)
    return data
