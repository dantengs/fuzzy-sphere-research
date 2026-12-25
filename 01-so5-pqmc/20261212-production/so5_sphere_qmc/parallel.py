"""Multi-process chain parallelism, atomic batch checkpointing, and resource telemetry.

Spawns single-threaded BLAS workers (OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1,
MKL_NUM_THREADS=1) before NumPy initializes BLAS inside spawned child processes,
without mutating the caller's main-process environment.
"""
from __future__ import annotations

import multiprocessing
import os
import sys

# Configure single-threaded BLAS inside spawned worker processes BEFORE importing NumPy.
# Only claim success if NumPy had not already been imported before this module.
_NUMPY_PREIMPORTED = "numpy" in sys.modules
_BLAS_ENV_SET_BEFORE_NUMPY = False
if multiprocessing.current_process().name != "MainProcess" and not _NUMPY_PREIMPORTED:
    for _blas_var in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        os.environ[_blas_var] = "1"
    _BLAS_ENV_SET_BEFORE_NUMPY = True

from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
import hashlib
import json
import math
from pathlib import Path
import pickle
from time import perf_counter

import numpy as np

from ._xfloat import (
    batch_chain_moments,
    chain_resid_norms,
    combine_chain_moments,
    xf_add,
    xf_centered_first_moment,
    xf_div,
    xf_dyadic_parts,
    xf_from_float,
    xf_from_dyadic,
    xf_hypot,
    xf_is_canonical,
    xf_is_zero,
    xf_le,
    xf_mul,
    xf_rel_close,
    xf_signed_pairs,
    xf_sqrt,
    xf_sub,
    xf_sum_products,
    xf_sum_1d,
    xf_chain_weights,
    xf_to_float,
    xf_weighted_mean_and_loo,
)

# Only fields, RNG/adaptation state and estimator moments cross a checkpoint.
# Reconstruct the full-space factors and their conditioning data from the
# saved fields on every batch, including resumes of schema-5 checkpoints.
_CHECKPOINT_SCHEMA_VERSION = 5
_WORKER_BLAS_ENFORCED = _BLAS_ENV_SET_BEFORE_NUMPY


def _fss_projection_diagnostics(summary):
    """SO(5) gate from exact FSS chain sums, including paired ratio errors.

    Keep this additive diagnostic here: legacy multipole and FSS estimators
    retain their public behavior and no duplicate midpoint measurement is needed.
    """
    from .angular import _ChainSums, _mean_se, _ratio_from_sums
    exact = summary['fss_chain_means']['exact_dyadic']
    terms = np.asarray([[int(v) for v in row] for row in exact['wy_terms']], dtype=object)
    width = int(summary['lmax']) + 1
    exponent = int(exact['wy_exponent'])
    weights = _ChainSums([int(v) for v in exact['weight_terms']], int(exact['weight_exponent']))
    anisotropy = _ChainSums(terms[:, 0] - terms[:, width], exponent)
    isotropic = _ChainSums(terms[:, 0] + 4 * terms[:, width], exponent, divisor=5)
    value, error = _mean_se(anisotropy, weights)
    relative, relative_error, status = _ratio_from_sums(anisotropy, isotropic, weights, one_minus=False)
    return {'so5_anisotropy': value, 'so5_anisotropy_se': error,
            'so5_rel_anisotropy': relative, 'so5_rel_anisotropy_se': relative_error,
            'so5_rel_anisotropy_status': status}


def _init_worker():
    """Enforce single-threaded BLAS inside spawned worker processes."""
    global _WORKER_BLAS_ENFORCED
    for var in (
        "OPENBLAS_NUM_THREADS",
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        os.environ[var] = "1"
    enforced = _BLAS_ENV_SET_BEFORE_NUMPY
    try:
        from threadpoolctl import threadpool_limits
        threadpool_limits(limits=1)
        enforced = True
    except Exception:
        pass
    _WORKER_BLAS_ENFORCED = enforced


def _loo_sums(arr):
    """Leave-one-out sums along axis 0 via prefix + suffix.

    Avoids dominant-term subtraction cancellation for nonnegative weights;
    standard floating-point associativity still applies to large opposing signed summands.
    """
    arr = np.asarray(arr, dtype=float)
    c = arr.shape[0]
    prefix = np.zeros_like(arr)
    suffix = np.zeros_like(arr)
    if c > 1:
        prefix[1:] = np.cumsum(arr[:-1], axis=0)
        suffix[:-1] = np.cumsum(arr[:0:-1], axis=0)[::-1]
    return prefix + suffix


def _scaled_differences(series):
    """Subtract a reference in power-of-two units, returning deviations and their exponent."""
    exponent = math.frexp(float(np.max(np.abs(series))))[1]
    scaled = np.ldexp(series, -exponent)
    delta = scaled - scaled[0]
    span_exponent = math.frexp(float(np.max(np.abs(delta))))[1]
    return np.ldexp(delta, -span_exponent), exponent + span_exponent


def _tau_block_ratio(series, n_blocks, bin_size, series_exponent=0, raw_var=None):
    """Block variance ratio for one finite, complete series in the given binary units."""
    scaled, exponent = _scaled_differences(series)
    block_len = scaled.size // n_blocks
    block_means = scaled.reshape(n_blocks, block_len).mean(axis=1)
    block_var = float(block_means.var(ddof=1))
    if raw_var is None:
        sweep_var = float(scaled.var(ddof=1))
        return block_len * block_var / sweep_var if sweep_var > 0.0 else None
    if xf_is_zero(raw_var):
        return None
    bm, be = xf_from_float(block_var * (bin_size * block_len))
    return xf_to_float(xf_div((bm, be + 2 * (series_exponent + exponent)), raw_var))


def _compute_tau_int_blocks(chain_series, n_blocks=8, *, bin_size=1, raw_var_per_chain=None):
    """Estimate within-chain variance-inflation factor tau_int via block-variance ratio.

    Returns (tau_est, n_valid_chains) or (None, 0) if fewer than n_blocks * 4 binned
    points are available. When bin_size > 1 (after memory-bounding coarsening),
    `raw_var_per_chain` supplies the exact unbinned per-sweep residual variance so
    tau_int = (bin_size * b_size) * var(super_block_means) / var(raw_sweeps) stays
    calibrated (independent noise yields ~1.0 at any bin_size). Does not impose an
    artificial floor at 1.0 so anticorrelated trajectories can report tau_int < 1.
    """
    n_rows, chains = chain_series.shape
    if n_rows < n_blocks * 4:
        return None, 0
    usable = (n_rows // n_blocks) * n_blocks
    trimmed = chain_series[:usable]
    ratios = []
    for c in range(chains):
        column = trimmed[:, c]
        if not np.all(np.isfinite(column)):
            continue
        raw_var = None
        if bin_size > 1 and raw_var_per_chain is not None:
            value = float(raw_var_per_chain[c])
            if not math.isfinite(value) or value <= 0.0:
                continue
            raw_var = xf_from_float(value)
        ratio = _tau_block_ratio(column, n_blocks, bin_size, raw_var=raw_var)
        if ratio is not None and math.isfinite(ratio):
            ratios.append(ratio)
    n_valid = len(ratios)
    if not n_valid:
        return None, 0
    tau_est = float(np.mean(ratios))
    if np.isfinite(tau_est) and tau_est > 0.0:
        return tau_est, n_valid
    return None, 0


def _append_tau_history(
    hist_u, hist_udy, pending_u_sum, pending_udy_sum, pending_count, bin_size,
    u_new, udy_new, max_rows=4096
):
    """Append per-sweep (u, u*ds) history with O(1)-memory pending partial-bin sum and coarsening."""
    chains = u_new.shape[1]
    n_obs = udy_new.shape[2]
    if pending_u_sum is None:
        pending_u_sum = np.zeros(chains, dtype=float)
        pending_udy_sum = np.zeros((chains, n_obs), dtype=float)
        pending_count = 0

    pos = 0
    n_new = u_new.shape[0]
    if pending_count > 0 and n_new > 0:
        need = bin_size - pending_count
        take = min(need, n_new)
        pending_u_sum = pending_u_sum + u_new[:take].sum(axis=0)
        pending_udy_sum = pending_udy_sum + udy_new[:take].sum(axis=0)
        pending_count += take
        pos = take
        if pending_count == bin_size:
            b_u = (pending_u_sum / float(bin_size))[None, :]
            b_udy = (pending_udy_sum / float(bin_size))[None, :, :]
            if hist_u is None:
                hist_u = b_u.copy()
                hist_udy = b_udy.copy()
            else:
                hist_u = np.concatenate([hist_u, b_u], axis=0)
                hist_udy = np.concatenate([hist_udy, b_udy], axis=0)
            pending_u_sum = np.zeros(chains, dtype=float)
            pending_udy_sum = np.zeros((chains, n_obs), dtype=float)
            pending_count = 0

    rem_n = n_new - pos
    n_full_bins = rem_n // bin_size
    if n_full_bins > 0:
        end_full = pos + n_full_bins * bin_size
        if bin_size > 1:
            u_add = u_new[pos:end_full].reshape(n_full_bins, bin_size, chains).mean(axis=1)
            udy_add = udy_new[pos:end_full].reshape(n_full_bins, bin_size, chains, n_obs).mean(axis=1)
        else:
            u_add = u_new[pos:end_full]
            udy_add = udy_new[pos:end_full]
        if hist_u is None:
            hist_u = np.array(u_add, dtype=float, copy=True)
            hist_udy = np.array(udy_add, dtype=float, copy=True)
        else:
            hist_u = np.concatenate([hist_u, u_add], axis=0)
            hist_udy = np.concatenate([hist_udy, udy_add], axis=0)
        pos = end_full

    if pos < n_new:
        pending_u_sum = pending_u_sum + u_new[pos:].sum(axis=0)
        pending_udy_sum = pending_udy_sum + udy_new[pos:].sum(axis=0)
        pending_count += (n_new - pos)

    while hist_u is not None and hist_u.shape[0] > max_rows:
        n_even = (hist_u.shape[0] // 2) * 2
        if hist_u.shape[0] > n_even:
            # Fold the single odd trailing bin directly into the O(1) pending partial-bin sum
            pending_u_sum = pending_u_sum + hist_u[n_even] * float(bin_size)
            pending_udy_sum = pending_udy_sum + hist_udy[n_even] * float(bin_size)
            pending_count += bin_size
        hist_u = hist_u[:n_even].reshape(-1, 2, chains).mean(axis=1)
        hist_udy = hist_udy[:n_even].reshape(-1, 2, chains, n_obs).mean(axis=1)
        bin_size *= 2
    return hist_u, hist_udy, pending_u_sum, pending_udy_sum, int(pending_count), int(bin_size)


def _operator_metadata(n, engine, higher_order, operators, avg_spatial):
    if not higher_order and operators is None:
        return {}
    if engine != "cpp":
        raise ValueError("higher_order and custom operators require engine='cpp'")
    from cpp_cpu.operators import higher_order_operators, operator_plan_fingerprint
    specs = higher_order_operators(n, avg_spatial=avg_spatial) if operators is None else operators
    return {
        "higher_order": bool(higher_order),
        "operator_plan_fingerprint": operator_plan_fingerprint(specs, n=n, avg_spatial=avg_spatial),
    }


def _check_operator_metadata(saved, expected, source):
    for meta in (saved, expected):
        if meta.get("higher_order") and not meta.get("operator_plan_fingerprint"):
            raise ValueError(f"missing operator plan fingerprint in {source}")
    if saved.get("operator_plan_fingerprint") != expected.get("operator_plan_fingerprint"):
        raise ValueError(f"incompatible operator plan fingerprint in {source}")


def _expected_ckpt_meta(task_cfg):
    from .afqmc import _bridge_weight_log_scale
    return {
        "schema_version": _CHECKPOINT_SCHEMA_VERSION,
        "chunk_id": int(task_cfg["chunk_id"]),
        "seed_entropy": int(task_cfg["seed_entropy"]),
        "n": int(task_cfg["n"]),
        "g": float(task_cfg["g"]),
        "theta": float(task_cfg["theta"]),
        "slices": int(task_cfg["slices"]),
        "warmup": int(task_cfg["warmup"]),
        "chains": int(task_cfg["chains"]),
        "step": float(task_cfg["step"]),
        "method": str(task_cfg["method"]),
        "backend": str(task_cfg["backend"]),
        "engine": str(task_cfg.get("engine", "python")),
        "auto_tune_step": bool(task_cfg["auto_tune_step"]),
        "bridge_weight": float(task_cfg["bridge_weight"]),
        "bridge_theta0": float(task_cfg["bridge_theta0"]),
        "weight_log_scale": _bridge_weight_log_scale(task_cfg["bridge_weight"]),
        "angular": bool(task_cfg["angular"]),
        "multipoles": bool(task_cfg["multipoles"]),
        "correlator_tau_steps": (
            [int(d) for d in task_cfg["correlator_tau_steps"]]
            if task_cfg["correlator_tau_steps"] is not None else None
        ),
        "measure_every": int(task_cfg["measure_every"]),
        "n_anchors": int(task_cfg["n_anchors"]),
        "min_buffer": int(task_cfg["min_buffer"]),
        "avg_spatial": bool(task_cfg["avg_spatial"]),
        **({"propagator": task_cfg["propagator"]} if task_cfg.get("propagator", "joint") != "joint" else {}),
        **({"fss_lmax": int(task_cfg["fss_lmax"])} if task_cfg.get("fss_lmax") is not None else {}),
        **({"init_mode": task_cfg["init_mode"]} if task_cfg.get("init_mode", "gaussian") != "gaussian" else {}),
        **({"anchor_grid_step": task_cfg["anchor_grid_step"]} if task_cfg.get("anchor_grid_step") is not None else {}),
        **_operator_metadata(
            task_cfg["n"], task_cfg.get("engine", "python"), task_cfg.get("higher_order", False),
            task_cfg.get("operators"), task_cfg["avg_spatial"],
        ),
    }


def _validate_ckpt_meta(ckpt_path, saved_meta, expected_meta, target_sweeps):
    for key, default in (("propagator", "joint"), ("fss_lmax", None), ("init_mode", "gaussian")):
        if saved_meta.get(key, default) != expected_meta.get(key, default):
            raise ValueError(f"incompatible checkpoint {ckpt_path}: {key} mismatch")
    _check_operator_metadata(saved_meta, expected_meta, ckpt_path)
    if saved_meta.get("anchor_grid_step") != expected_meta.get("anchor_grid_step"):
        raise ValueError(f"incompatible checkpoint {ckpt_path}: anchor_grid_step mismatch")
    if int(saved_meta.get("schema_version", -1)) != _CHECKPOINT_SCHEMA_VERSION:
        raise ValueError(
            f"incompatible checkpoint {ckpt_path}: schema_version={saved_meta.get('schema_version')} "
            f"!= {_CHECKPOINT_SCHEMA_VERSION}"
        )
    exact_keys = (
        "chunk_id", "seed_entropy", "n", "slices", "warmup", "chains",
        "method", "backend", "auto_tune_step", "angular", "multipoles",
        "correlator_tau_steps", "measure_every", "n_anchors", "min_buffer", "avg_spatial",
    )
    float_keys = ("g", "theta", "step", "bridge_weight", "bridge_theta0")
    for k in exact_keys:
        if saved_meta.get(k) != expected_meta[k]:
            raise ValueError(
                f"incompatible checkpoint {ckpt_path}: {k}={saved_meta.get(k)!r} != {expected_meta[k]!r}"
            )
    if saved_meta.get("engine", "python") != expected_meta["engine"]:
        raise ValueError(
            f"incompatible checkpoint {ckpt_path}: engine={saved_meta.get('engine', 'python')!r} "
            f"!= {expected_meta['engine']!r}"
        )
    for k in float_keys:
        sv = saved_meta.get(k)
        if sv is None or not math.isclose(float(sv), expected_meta[k], rel_tol=1e-12, abs_tol=0.0):
            raise ValueError(
                f"incompatible checkpoint {ckpt_path}: {k}={sv!r} != {expected_meta[k]!r}"
            )
    sv_wls = saved_meta.get("weight_log_scale")
    if sv_wls is None or not math.isclose(
        float(sv_wls), expected_meta["weight_log_scale"], rel_tol=0.0, abs_tol=1e-12
    ):
        raise ValueError(
            f"incompatible checkpoint {ckpt_path}: weight_log_scale={sv_wls!r} != {expected_meta['weight_log_scale']!r}"
        )
    done_sweeps = int(saved_meta["done_sweeps"])
    if done_sweeps < 0 or done_sweeps > target_sweeps:
        raise ValueError(
            f"incompatible checkpoint {ckpt_path}: done_sweeps={done_sweeps} exceeds requested sweeps={target_sweeps}"
        )


def _checkpoint_int_array(data, key, ckpt_path):
    values = data[key]
    if values.dtype.kind not in "iu" or (
        values.dtype.kind == "u" and np.any(values > np.iinfo(np.int64).max)
    ):
        raise ValueError(f"corrupt checkpoint {ckpt_path}: {key} must contain int64-compatible integers")
    return values.astype(np.int64, copy=False)


def _xf_zeros(shape):
    return np.zeros(shape, dtype=float), np.zeros(shape, dtype=np.int64)


def _load_checkpoint_lows(data, low_sums, ckpt_path):
    """Legacy schema-5 files omit all remainders. Otherwise require every active pair."""
    if not any(key.endswith(("_lo_m", "_lo_e")) for key in data.files):
        return
    for name, (out_m, out_e) in low_sums.items():
        prefix = f"acc_{name}_lo"
        if prefix + "_m" not in data or prefix + "_e" not in data:
            raise ValueError(f"corrupt checkpoint {ckpt_path}: missing {prefix} pair")
        out_m[:], out_e[:] = xf_signed_pairs(
            (data[prefix + "_m"], data[prefix + "_e"]), out_m.shape,
            f"corrupt checkpoint {ckpt_path}: {prefix}",
        )


def _accumulate_weighted_samples(samples, weights, high, low):
    for c in range(samples.shape[1]):
        for k in range(samples.shape[2]):
            initial = ((high[0][c, k], high[1][c, k]), (low[0][c, k], low[1][c, k]))
            hi, lo = xf_sum_products(weights[:, c], samples[:, c, k], initial=initial, return_lo=True)
            high[0][c, k], high[1][c, k] = hi
            low[0][c, k], low[1][c, k] = lo


def _add_dyadic_arrays(a, ae, b, be):
    """Integer addition on a shared binary lattice, without rounding."""
    exponent = min(int(ae), int(be))
    return (a * (1 << (int(ae)-exponent)) + b * (1 << (int(be)-exponent))), exponent


def _accumulate_fss_exact(samples, weights, state):
    """FSS-only exact first moments, outside the native sweep loop.

    A two-float expansion cannot preserve three widely separated scales before
    cancellation across chains. Store arbitrary-size integer sums through batch,
    checkpoint and shard boundaries; convert only after the bootstrap sum.
    """
    wi, we = xf_dyadic_parts(*np.frexp(weights))
    yi, ye = xf_dyadic_parts(*np.frexp(samples))
    batch = {"weight_terms": wi.sum(axis=0), "weight_exponent": we,
             "wy_terms": (wi[:, :, None] * yi).sum(axis=0), "wy_exponent": we+ye}
    if state is None:
        return batch
    for name in ("weight", "wy"):
        state[name+"_terms"], state[name+"_exponent"] = _add_dyadic_arrays(
            state[name+"_terms"], state[name+"_exponent"],
            batch[name+"_terms"], batch[name+"_exponent"])
    return state


def _pool_fss_exact(states):
    out = {}
    for name in ("weight", "wy"):
        exp = min(s[name+"_exponent"] for s in states)
        arrays = [s[name+"_terms"] * (1 << (s[name+"_exponent"]-exp)) for s in states]
        out[name+"_terms"] = np.concatenate(arrays)
        out[name+"_exponent"] = exp
    return out


def _fss_exact_digest(state):
    payload = {name+suffix: (np.asarray(state[name+suffix], dtype=str).tolist()
                            if suffix == "_terms" else int(state[name+suffix]))
               for name in ("weight", "wy") for suffix in ("_terms", "_exponent")}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("ascii")).hexdigest()


def _validate_xf_moments(
    ckpt_path, done_sweeps, chains, slices,
    acc_w_m, acc_w_e, acc_wy_m, acc_wy_e,
    acc_su2_m, acc_su2_e, acc_sq_m, acc_sq_e,
    acc_beta_m, acc_beta_e, acc_se2_m, acc_se2_e,
    acc_accepts, *, unit_weights,
):
    """Validate shapes, canonical (m, e) encoding, and exact algebraic moment inequalities."""
    if (
        acc_w_m.shape != (chains,) or acc_w_e.shape != (chains,)
        or acc_wy_m.shape != (chains, 2) or acc_wy_e.shape != (chains, 2)
        or acc_su2_m.shape != (chains,) or acc_su2_e.shape != (chains,)
        or acc_sq_m.shape != (chains,) or acc_sq_e.shape != (chains,)
        or acc_beta_m.shape != (chains, 2) or acc_beta_e.shape != (chains, 2)
        or acc_se2_m.shape != (chains, 2) or acc_se2_e.shape != (chains, 2)
        or acc_accepts.shape != (chains,)
    ):
        raise ValueError(f"corrupt checkpoint {ckpt_path}: mismatched accumulator shapes")
    if np.any(acc_accepts < 0) or np.any(acc_accepts > done_sweeps * slices):
        raise ValueError(f"corrupt checkpoint {ckpt_path}: out-of-range acc_accepts")

    any_pos_w = False
    sqrt_n = xf_sqrt(xf_from_float(done_sweeps)) if done_sweeps > 0 else (0.0, 0)
    for c in range(chains):
        W = (float(acc_w_m[c]), int(acc_w_e[c]))
        sU2 = (float(acc_su2_m[c]), int(acc_su2_e[c]))
        sQ = (float(acc_sq_m[c]), int(acc_sq_e[c]))
        if not (
            xf_is_canonical(W[0], W[1], nonneg=True)
            and xf_is_canonical(sU2[0], sU2[1], nonneg=True)
            and xf_is_canonical(sQ[0], sQ[1], nonneg=True)
        ):
            raise ValueError(f"corrupt checkpoint {ckpt_path}: non-canonical weight moments on chain {c}")
        for k in range(2):
            if not (
                xf_is_canonical(acc_wy_m[c, k], acc_wy_e[c, k], nonneg=False)
                and xf_is_canonical(acc_beta_m[c, k], acc_beta_e[c, k], nonneg=False)
                and xf_is_canonical(acc_se2_m[c, k], acc_se2_e[c, k], nonneg=True)
            ):
                raise ValueError(f"corrupt checkpoint {ckpt_path}: non-canonical observable moments on chain {c}")
        if unit_weights and (
            W != xf_from_float(done_sweeps)
            or not xf_rel_close(sU2, sqrt_n, rtol=1e-9)
            or not xf_is_zero(sQ)
        ):
            raise ValueError(f"corrupt checkpoint {ckpt_path}: inconsistent unit weights on chain {c}")
        if done_sweeps == 0:
            if not (xf_is_zero(W) and xf_is_zero(sU2) and xf_is_zero(sQ)):
                raise ValueError(f"corrupt checkpoint {ckpt_path}: nonzero moments at done_sweeps=0")
            continue
        if xf_is_zero(W):
            if not (xf_is_zero(sU2) and xf_is_zero(sQ)):
                raise ValueError(f"corrupt checkpoint {ckpt_path}: nonzero sU2/sQ with zero weight on chain {c}")
            for k in range(2):
                if not (xf_is_zero((acc_wy_m[c, k], acc_wy_e[c, k])) and xf_is_zero((acc_se2_m[c, k], acc_se2_e[c, k]))):
                    raise ValueError(f"corrupt checkpoint {ckpt_path}: nonzero observable sums with zero weight")
            continue
        any_pos_w = True
        if xf_is_zero(sU2):
            raise ValueError(f"corrupt checkpoint {ckpt_path}: zero sU2 with positive weight on chain {c}")
        # Nonnegative weights satisfy sqrt(sum w^2) <= sum w (Kish ESS >= 1)
        if not xf_le(sU2, W, rtol=1e-9):
            raise ValueError(f"corrupt checkpoint {ckpt_path}: impossible sU2 > W on chain {c}")
        # Exact identity U2 = Q + W^2 / n (guarantees Kish ESS <= n and consistent weight variance)
        expected_su2 = xf_hypot(sQ, xf_div(W, sqrt_n))
        if not xf_rel_close(sU2, expected_su2, rtol=1e-6):
            raise ValueError(
                f"corrupt checkpoint {ckpt_path}: inconsistent weight moments sU2 vs hypot(sQ, W/sqrt(n)) on chain {c}"
            )
        if done_sweeps == 1:
            if not xf_is_zero(sQ) or not xf_rel_close(sU2, W, rtol=1e-9):
                raise ValueError(f"corrupt checkpoint {ckpt_path}: impossible single-sweep weight moments")
            for k in range(2):
                if not xf_is_zero((acc_se2_m[c, k], acc_se2_e[c, k])):
                    raise ValueError(f"corrupt checkpoint {ckpt_path}: nonzero residual norm at done_sweeps=1")
    if done_sweeps > 0 and not any_pos_w:
        raise ValueError(f"corrupt checkpoint {ckpt_path}: all chain weights are zero at done_sweeps={done_sweeps}")


def _get_run_chains_fn(engine):
    if engine == "python":
        from .afqmc import run_chains_raw
        return run_chains_raw
    if engine == "cpp":
        repo_root = str(Path(__file__).resolve().parents[1])
        if repo_root not in sys.path:
            sys.path.insert(0, repo_root)
        from cpp_cpu.wrapper import run_chains_cpp
        return run_chains_cpp
    raise ValueError("engine must be python or cpp")


def _worker_task(task_cfg):
    """Execute one independent chunk of chains, optionally with strict atomic checkpointing."""
    from .correlators import _scaled_weighted_values
    from .resources import PhaseTimer, cpu_time_info, process_memory_info

    t0 = perf_counter()
    cpu0 = cpu_time_info()
    timer = PhaseTimer()

    chunk_id = int(task_cfg["chunk_id"])
    n = int(task_cfg["n"])
    g = float(task_cfg["g"])
    theta = float(task_cfg["theta"])
    slices = int(task_cfg["slices"])
    warmup = int(task_cfg["warmup"])
    sweeps = int(task_cfg["sweeps"])
    chains = int(task_cfg["chains"])
    step = float(task_cfg["step"])
    method = task_cfg["method"]
    backend = task_cfg["backend"]
    engine = str(task_cfg.get("engine", "python"))
    run_chains_fn = _get_run_chains_fn(engine)
    operator_args = {}
    if task_cfg.get("higher_order") or task_cfg.get("operators") is not None:
        operator_args = dict(higher_order=task_cfg.get("higher_order", False),
                             operators=task_cfg.get("operators"))
    angular = bool(task_cfg["angular"])
    multipoles = bool(task_cfg["multipoles"])
    propagator = task_cfg.get("propagator", "joint")
    fss_lmax = task_cfg.get("fss_lmax")
    extension_args = {}
    if propagator != "joint":
        extension_args["propagator"] = propagator
    if fss_lmax is not None:
        extension_args["fss_lmax"] = fss_lmax
    corr_steps = task_cfg["correlator_tau_steps"]
    measure_every = int(task_cfg["measure_every"])
    n_anchors = int(task_cfg["n_anchors"])
    min_buffer = int(task_cfg["min_buffer"])
    avg_spatial = bool(task_cfg["avg_spatial"])
    auto_tune_step = bool(task_cfg["auto_tune_step"])
    bridge_weight = float(task_cfg.get("bridge_weight", 0.0))
    bridge_theta0 = float(task_cfg.get("bridge_theta0", 0.9))
    batch_sweeps = task_cfg["batch_sweeps"]
    ckpt_path = Path(task_cfg["ckpt_path"]) if task_cfg["ckpt_path"] else None
    resume = bool(task_cfg["resume"])
    seed_entropy = task_cfg["seed_entropy"]

    expected_meta = _expected_ckpt_meta(task_cfg)
    rng = np.random.default_rng(np.random.SeedSequence(seed_entropy))

    done_sweeps = 0
    done_warmup = False
    cur_steps = np.full(chains, step, dtype=float)
    fields = None
    # Per-chain extended-exponent (mantissa, exp2) orthogonal OLS moments:
    # immune to extreme weight/observable overflow/underflow and cross-term cancellation.
    acc_w_m = np.zeros(chains, dtype=float)
    acc_w_e = np.zeros(chains, dtype=np.int64)
    acc_wy_m = np.zeros((chains, 2), dtype=float)
    acc_wy_e = np.zeros((chains, 2), dtype=np.int64)
    acc_su2_m = np.zeros(chains, dtype=float)
    acc_su2_e = np.zeros(chains, dtype=np.int64)
    acc_sq_m = np.zeros(chains, dtype=float)
    acc_sq_e = np.zeros(chains, dtype=np.int64)
    acc_beta_m = np.zeros((chains, 2), dtype=float)
    acc_beta_e = np.zeros((chains, 2), dtype=np.int64)
    acc_se2_m = np.zeros((chains, 2), dtype=float)
    acc_se2_e = np.zeros((chains, 2), dtype=np.int64)
    acc_accepts = np.zeros(chains, dtype=int)
    acc_ang_wy_m = np.zeros((chains, 2), dtype=float) if angular else None
    acc_ang_wy_e = np.zeros((chains, 2), dtype=np.int64) if angular else None
    acc_mp_wy_m = np.zeros((chains, 6), dtype=float) if multipoles else None
    acc_mp_wy_e = np.zeros((chains, 6), dtype=np.int64) if multipoles else None
    fss_shape = (chains, 3 * (fss_lmax + 1) + 1) if fss_lmax is not None else None
    acc_fss_wy = _xf_zeros(fss_shape) if fss_shape is not None else None
    fss_exact = None
    w_lo = _xf_zeros((chains,))
    wy_lo = _xf_zeros((chains, 2))
    low_sums = {"w": w_lo, "wy": wy_lo}
    if angular:
        low_sums["ang_wy"] = _xf_zeros((chains, 2))
    if multipoles:
        low_sums["mp_wy"] = _xf_zeros((chains, 6))
    if fss_shape is not None:
        low_sums["fss_wy"] = _xf_zeros(fss_shape)
    acc_corr_2pt = None
    acc_corr_1pt_t2 = None
    acc_corr_1pt_t1 = None
    acc_corr_1pt_by_time = None
    acc_corr_w_sum = None
    acc_corr_w_exp = None
    acc_corr_count = 0
    corr_meta = None
    hist_u = None
    hist_r = None
    hist_u_exp = np.full(chains, -10**9, dtype=np.int64)
    hist_beta_ref = None
    hist_c_ref = None
    hist_beta_locked = np.zeros(chains, dtype=bool)
    pending_u_sum = None
    pending_r_sum = None
    pending_count = 0
    hist_bin_size = 1
    prior_wall_s = 0.0
    prior_cpu_s = 0.0

    if resume and ckpt_path is not None and ckpt_path.exists():
        with timer.phase("checkpoint_io"):
            with np.load(ckpt_path, allow_pickle=False) as data:
                saved_meta = json.loads(str(data["meta_json"].item()))
                _validate_ckpt_meta(ckpt_path, saved_meta, expected_meta, sweeps)
                done_sweeps = int(saved_meta["done_sweeps"])
                done_warmup = bool(saved_meta["done_warmup"])
                cur_steps = np.array(data["cur_step_by_chain"], dtype=float, copy=True)
                fields = np.array(data["final_fields"], copy=True)
                if cur_steps.shape != (chains,) or not np.all(np.isfinite(cur_steps)) or np.any(cur_steps <= 0.0):
                    raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid cur_step_by_chain")
                if fields.ndim != 3 or fields.shape[:2] != (slices, chains) or not np.all(np.isfinite(fields)):
                    raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid final_fields shape {fields.shape}")
                rng.bit_generator.state = json.loads(str(data["rng_state_json"].item()))
                req_keys = (
                    "acc_w_m", "acc_w_e", "acc_wy_m", "acc_wy_e",
                    "acc_su2_m", "acc_su2_e", "acc_sq_m", "acc_sq_e",
                    "acc_beta_m", "acc_beta_e", "acc_se2_m", "acc_se2_e",
                    "acc_accepts",
                )
                for req_k in req_keys:
                    if req_k not in data:
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: missing {req_k}")
                acc_w_m = np.array(data["acc_w_m"], dtype=float, copy=True)
                acc_w_e = _checkpoint_int_array(data, "acc_w_e", ckpt_path)
                acc_wy_m = np.array(data["acc_wy_m"], dtype=float, copy=True)
                acc_wy_e = _checkpoint_int_array(data, "acc_wy_e", ckpt_path)
                acc_su2_m = np.array(data["acc_su2_m"], dtype=float, copy=True)
                acc_su2_e = _checkpoint_int_array(data, "acc_su2_e", ckpt_path)
                acc_sq_m = np.array(data["acc_sq_m"], dtype=float, copy=True)
                acc_sq_e = _checkpoint_int_array(data, "acc_sq_e", ckpt_path)
                acc_beta_m = np.array(data["acc_beta_m"], dtype=float, copy=True)
                acc_beta_e = _checkpoint_int_array(data, "acc_beta_e", ckpt_path)
                acc_se2_m = np.array(data["acc_se2_m"], dtype=float, copy=True)
                acc_se2_e = _checkpoint_int_array(data, "acc_se2_e", ckpt_path)
                acc_accepts = _checkpoint_int_array(data, "acc_accepts", ckpt_path)
                _load_checkpoint_lows(data, low_sums, ckpt_path)
                if bridge_weight == 0.0 and np.any(w_lo[0]):
                    raise ValueError(f"corrupt checkpoint {ckpt_path}: nonzero unit-weight remainder")
                _validate_xf_moments(
                    ckpt_path, done_sweeps, chains, slices,
                    acc_w_m, acc_w_e, acc_wy_m, acc_wy_e,
                    acc_su2_m, acc_su2_e, acc_sq_m, acc_sq_e,
                    acc_beta_m, acc_beta_e, acc_se2_m, acc_se2_e,
                    acc_accepts, unit_weights=(bridge_weight == 0.0),
                )
                if angular:
                    if "acc_ang_wy_m" not in data or "acc_ang_wy_e" not in data:
                        raise ValueError(f"checkpoint {ckpt_path} missing acc_ang_wy")
                    acc_ang_wy_m = np.array(data["acc_ang_wy_m"], dtype=float, copy=True)
                    acc_ang_wy_e = _checkpoint_int_array(data, "acc_ang_wy_e", ckpt_path)
                    if acc_ang_wy_m.shape != (chains, 2) or acc_ang_wy_e.shape != (chains, 2):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid acc_ang_wy shape")
                    for c in range(chains):
                        for j in range(2):
                            if not xf_is_canonical(acc_ang_wy_m[c, j], acc_ang_wy_e[c, j], nonneg=False):
                                raise ValueError(f"corrupt checkpoint {ckpt_path}: non-canonical acc_ang_wy")
                if multipoles:
                    if "acc_mp_wy_m" not in data or "acc_mp_wy_e" not in data:
                        raise ValueError(f"checkpoint {ckpt_path} missing acc_mp_wy")
                    acc_mp_wy_m = np.array(data["acc_mp_wy_m"], dtype=float, copy=True)
                    acc_mp_wy_e = _checkpoint_int_array(data, "acc_mp_wy_e", ckpt_path)
                    if acc_mp_wy_m.shape != (chains, 6) or acc_mp_wy_e.shape != (chains, 6):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid acc_mp_wy shape")
                    for c in range(chains):
                        for j in range(6):
                            if not xf_is_canonical(acc_mp_wy_m[c, j], acc_mp_wy_e[c, j], nonneg=False):
                                raise ValueError(f"corrupt checkpoint {ckpt_path}: non-canonical acc_mp_wy")
                if fss_shape is not None:
                    if "acc_fss_wy_m" not in data or "acc_fss_wy_e" not in data:
                        raise ValueError(f"checkpoint {ckpt_path} missing FSS moments")
                    acc_fss_wy = (np.array(data["acc_fss_wy_m"], dtype=float, copy=True),
                                  _checkpoint_int_array(data, "acc_fss_wy_e", ckpt_path))
                    if any(a.shape != fss_shape for a in acc_fss_wy):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid FSS shape")
                    for m, e in zip(acc_fss_wy[0].flat, acc_fss_wy[1].flat):
                        if not xf_is_canonical(m, e, nonneg=False):
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: non-canonical FSS moment")
                    fss_exact = {}
                    for name, shape in (("weight", (chains,)), ("wy", fss_shape)):
                        key = "fss_exact_"+name
                        if key+"_terms" not in data or key+"_exponent" not in data:
                            raise ValueError(f"checkpoint {ckpt_path} missing exact FSS state")
                        raw_terms = data[key+"_terms"]
                        if raw_terms.shape != shape or raw_terms.dtype.kind != "U":
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid exact FSS terms")
                        try:
                            terms = np.array([int(x) for x in raw_terms.flat], dtype=object).reshape(shape)
                        except ValueError:
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid exact FSS integer") from None
                        exponent = _checkpoint_int_array(data, key+"_exponent", ckpt_path)
                        if exponent.shape != () or not -100000 <= int(exponent) <= 100000:
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid exact FSS exponent")
                        if name == "weight" and np.any(terms <= 0):
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid exact FSS weights")
                        fss_exact[name+"_terms"], fss_exact[name+"_exponent"] = terms, int(exponent)
                    if ("fss_exact_sha256" not in data or str(data["fss_exact_sha256"].item())
                            != _fss_exact_digest(fss_exact)):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: exact FSS integrity mismatch")
                    for c in range(chains):
                        exact_w = xf_from_dyadic(fss_exact["weight_terms"][c], fss_exact["weight_exponent"])
                        old_w = xf_add((acc_w_m[c], acc_w_e[c]), (w_lo[0][c], w_lo[1][c]))
                        if not xf_rel_close(exact_w, old_w, rtol=8*np.finfo(float).eps):
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: inconsistent exact FSS weights")
                        if bridge_weight == 0.0 and exact_w != xf_from_float(done_sweeps):
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: inconsistent exact unit FSS weights")
                if corr_steps is not None and len(corr_steps) > 0:
                    if "corr_meta_json" in data:
                        corr_meta = json.loads(str(data["corr_meta_json"].item()))
                        acc_corr_count = int(corr_meta["count"])
                        acc_corr_w_sum = np.array(data["acc_corr_w_sum"], dtype=float, copy=True)
                        acc_corr_w_exp = _checkpoint_int_array(data, "acc_corr_w_exp", ckpt_path)
                        if (
                            acc_corr_w_sum.shape != (chains,) or acc_corr_w_exp.shape != (chains,)
                            or not np.all(np.isfinite(acc_corr_w_sum)) or np.any(acc_corr_w_sum < 0.0)
                            or np.any((acc_corr_w_sum > 0) & ((acc_corr_w_exp < -100000) | (acc_corr_w_exp > 100000)))
                            or np.any((acc_corr_w_sum == 0) & (acc_corr_w_exp != -10**9) & (acc_corr_w_exp != 0))
                        ):
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid acc_corr_w")
                        if acc_corr_count != (done_sweeps + measure_every - 1) // measure_every:
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: inconsistent correlator count")
                        if bridge_weight == 0.0 and not np.all(
                            np.ldexp(acc_corr_w_sum, acc_corr_w_exp) == acc_corr_count
                        ):
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: inconsistent unit correlator weights")
                        acc_corr_2pt = {k: np.array(data[f"c2_{k}"], copy=True) for k in corr_meta["keys_2pt"]}
                        acc_corr_1pt_t2 = {k: np.array(data[f"c1t2_{k}"], copy=True) for k in corr_meta["keys_1pt"]}
                        acc_corr_1pt_t1 = {k: np.array(data[f"c1t1_{k}"], copy=True) for k in corr_meta["keys_1pt"]}
                        acc_corr_1pt_by_time = {
                            k: np.array(data[f"c1bt_{k}"], copy=True) for k in corr_meta["keys_1pt_by_time"]
                        }
                    elif done_sweeps > 0:
                        raise ValueError(f"checkpoint {ckpt_path} missing correlator state")
                if done_sweeps:
                    history_keys = (
                        "hist_u", "hist_r", "hist_u_exp", "hist_beta_ref", "hist_c_ref",
                        "hist_beta_locked", "pending_u_sum", "pending_r_sum",
                    )
                    for key in history_keys:
                        if key not in data:
                            raise ValueError(f"corrupt checkpoint {ckpt_path}: missing {key}")
                    hist_bin_size = saved_meta.get("hist_bin_size")
                    pending_count = saved_meta.get("pending_count")
                    if (
                        type(hist_bin_size) is not int or hist_bin_size <= 0
                        or type(pending_count) is not int or not 0 <= pending_count < hist_bin_size
                    ):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid tau history bin counts")
                    hist_u = data["hist_u"]
                    hist_r = data["hist_r"]
                    hist_u_exp = _checkpoint_int_array(data, "hist_u_exp", ckpt_path)
                    hist_beta_ref = data["hist_beta_ref"]
                    hist_c_ref = data["hist_c_ref"]
                    hist_beta_locked = data["hist_beta_locked"]
                    pending_u_sum = data["pending_u_sum"]
                    pending_r_sum = data["pending_r_sum"]
                    rows, remainder = divmod(done_sweeps, hist_bin_size)
                    if (
                        rows == 0 or pending_count != remainder or hist_u.shape != (rows, chains)
                        or hist_r.shape != (rows, chains, 2) or hist_u_exp.shape != (chains,)
                        or hist_beta_ref.shape != (chains, 2) or hist_c_ref.shape != (chains, 2)
                        or hist_beta_locked.shape != (chains,) or hist_beta_locked.dtype.kind != "b"
                        or pending_u_sum.shape != (chains,) or pending_r_sum.shape != (chains, 2)
                    ):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: inconsistent tau history dimensions")
                    if not all(np.isfinite(a).all() for a in (
                        hist_u, hist_r, hist_beta_ref, hist_c_ref, pending_u_sum, pending_r_sum
                    )):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: nonfinite tau history")
                    if np.any(hist_u < 0) or np.any(pending_u_sum < 0):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: negative tau history weights")
                    if np.any(np.where(
                        acc_w_m > 0.0, (hist_u_exp < -1073) | (hist_u_exp > 1026 + np.iinfo(np.intp).bits),
                        hist_u_exp != -10**9,
                    )):
                        raise ValueError(f"corrupt checkpoint {ckpt_path}: invalid history weight exponent")
                prior_wall_s = float(saved_meta.get("acc_worker_wall_s", 0.0))
                prior_cpu_s = float(saved_meta.get("acc_worker_cpu_s", 0.0))
                if "phase_timings_json" in data:
                    timer.merge(json.loads(str(data["phase_timings_json"].item())))

    batch_sz = int(batch_sweeps) if (batch_sweeps and batch_sweeps > 0) else sweeps

    # Keep the historical Gaussian path (including RNG draws and checkpoint
    # metadata) untouched.  A resumed chain always uses its stored fields.
    if fields is None and not done_warmup and task_cfg.get("init_mode", "gaussian") == "zeros":
        from .banded import make_channels
        n_fields = make_channels(n, g, theta / slices, propagator=propagator).n_fields
        fields = np.zeros((slices, chains, n_fields), dtype=float)

    while done_sweeps < sweeps:
        cur_sweeps = min(batch_sz, sweeps - done_sweeps)
        cur_warmup = 0 if done_warmup else warmup
        cur_tune = (not done_warmup) and auto_tune_step
        raw = run_chains_fn(
            n, g, theta, slices, cur_warmup, cur_sweeps, chains, rng, float(np.mean(cur_steps)),
            method=method, backend=backend, angular=angular, multipoles=multipoles,
            correlator_tau_steps=corr_steps, measure_every=measure_every,
            measure_offset=done_sweeps, n_anchors=n_anchors, min_buffer=min_buffer,
            avg_spatial=avg_spatial, auto_tune_step=cur_tune,
            bridge_weight=bridge_weight, bridge_theta0=bridge_theta0,
            initial_fields=fields, initial_steps=cur_steps, return_state=True, timer=timer,
            **operator_args,
            **extension_args,
            **({"anchor_grid_step": task_cfg["anchor_grid_step"]} if task_cfg.get("anchor_grid_step") is not None else {}),
        )
        if not math.isclose(
            float(raw.get("weight_log_scale", 0.0)),
            expected_meta["weight_log_scale"],
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            raise RuntimeError("inconsistent weight_log_scale between sampler and worker state")
        prev_sweeps = done_sweeps
        done_warmup = True
        cur_steps = np.array(raw["tuned_step_by_chain"], dtype=float, copy=True)
        done_sweeps += cur_sweeps
        fields = raw["final_fields"]
        s = raw["samples"]
        w = raw["weights"]

        # Exact extended-exponent orthogonal OLS moment update per chain
        for c in range(chains):
            wc = w[:, c]
            st_b = [batch_chain_moments(wc, s[:, c, 0]), batch_chain_moments(wc, s[:, c, 1])]
            if prev_sweeps == 0:
                merged = st_b
            else:
                merged = []
                for k in range(2):
                    old_k = {
                        "n": prev_sweeps,
                        "W": (float(acc_w_m[c]), int(acc_w_e[c])),
                        "WY": (float(acc_wy_m[c, k]), int(acc_wy_e[c, k])),
                        "W_lo": (w_lo[0][c], w_lo[1][c]),
                        "WY_lo": (wy_lo[0][c, k], wy_lo[1][c, k]),
                        "sU2": (float(acc_su2_m[c]), int(acc_su2_e[c])),
                        "sQ": (float(acc_sq_m[c]), int(acc_sq_e[c])),
                        "beta": (float(acc_beta_m[c, k]), int(acc_beta_e[c, k])),
                        "sE2": (float(acc_se2_m[c, k]), int(acc_se2_e[c, k])),
                    }
                    merged.append(combine_chain_moments(old_k, st_b[k]))
            acc_w_m[c], acc_w_e[c] = merged[0]["W"]
            w_lo[0][c], w_lo[1][c] = merged[0]["W_lo"]
            acc_su2_m[c], acc_su2_e[c] = merged[0]["sU2"]
            acc_sq_m[c], acc_sq_e[c] = merged[0]["sQ"]
            for k in range(2):
                acc_wy_m[c, k], acc_wy_e[c, k] = merged[k]["WY"]
                wy_lo[0][c, k], wy_lo[1][c, k] = merged[k]["WY_lo"]
                acc_beta_m[c, k], acc_beta_e[c, k] = merged[k]["beta"]
                acc_se2_m[c, k], acc_se2_e[c, k] = merged[k]["sE2"]
        acc_accepts += raw["accepts"]

        # Per-chain bit-exact power-of-2 scaled OLS-centered coarsened history for coordinator tau_int
        u_hist_batch = np.zeros_like(w)
        for c in range(chains):
            wc = w[:, c]
            pos_c = wc > 0.0
            if np.any(pos_c):
                _, we_max = math.frexp(float(np.max(wc)))
                # Keep centered residuals and pending-bin sums representable in
                # history units when finite observations approach the float limit.
                y_exp = math.frexp(float(np.max(np.abs(s[:, c, :]))))[1]
                we_max += max(0, y_exp + 2 + sweeps.bit_length() - 1024)
                if int(hist_u_exp[c]) == -10**9:
                    hist_u_exp[c] = we_max
                elif we_max > int(hist_u_exp[c]):
                    shift = int(hist_u_exp[c]) - we_max
                    if hist_u is not None:
                        hist_u[:, c] = np.ldexp(hist_u[:, c], shift)
                        hist_r[:, c, :] = np.ldexp(hist_r[:, c, :], shift)
                    if pending_u_sum is not None:
                        pending_u_sum[c] = np.ldexp(pending_u_sum[c], shift)
                        pending_r_sum[c, :] = np.ldexp(pending_r_sum[c, :], shift)
                    if hist_c_ref is not None:
                        hist_c_ref[c, :] = np.ldexp(hist_c_ref[c, :], shift)
                    hist_u_exp[c] = we_max
                e_c = int(hist_u_exp[c])
                u_hist_batch[:, c] = np.ldexp(wc, -e_c)

        def _chain_c_ref(c_idx, k_idx, b_ref):
            e_c = int(hist_u_exp[c_idx])
            if e_c == -10**9 or done_sweeps <= 0:
                return 0.0
            n_xf = xf_from_float(done_sweeps)
            moments = {
                "W": (acc_w_m[c_idx], acc_w_e[c_idx]),
                "W_lo": (w_lo[0][c_idx], w_lo[1][c_idx]),
                "WY": (acc_wy_m[c_idx, k_idx], acc_wy_e[c_idx, k_idx]),
                "WY_lo": (wy_lo[0][c_idx, k_idx], wy_lo[1][c_idx, k_idx]),
            }
            c_xf = xf_div(xf_centered_first_moment(moments, xf_from_float(b_ref)), n_xf)
            offset = xf_to_float((c_xf[0], c_xf[1] - e_c))
            return offset if math.isfinite(offset) else 0.0

        if hist_beta_ref is None:
            hist_beta_ref = np.zeros((chains, 2), dtype=float)
            hist_c_ref = np.zeros((chains, 2), dtype=float)
            for c in range(chains):
                for k in range(2):
                    bf = xf_to_float((float(acc_beta_m[c, k]), int(acc_beta_e[c, k])))
                    hist_beta_ref[c, k] = bf if math.isfinite(bf) else 0.0
                    hist_c_ref[c, k] = _chain_c_ref(c, k, hist_beta_ref[c, k])
                hist_beta_locked[c] = bool(acc_sq_m[c] > 0.0)
        else:
            for c in range(chains):
                if (not hist_beta_locked[c]) and (acc_sq_m[c] > 0.0):
                    for k in range(2):
                        old_b = float(hist_beta_ref[c, k])
                        old_c = float(hist_c_ref[c, k])
                        bf = xf_to_float((float(acc_beta_m[c, k]), int(acc_beta_e[c, k])))
                        new_b = bf if math.isfinite(bf) else 0.0
                        new_c = _chain_c_ref(c, k, new_b)
                        db = xf_to_float(xf_sub(xf_from_float(old_b), xf_from_float(new_b)))
                        dc = xf_to_float(xf_sub(xf_from_float(old_c), xf_from_float(new_c)))
                        if not (math.isfinite(db) and math.isfinite(dc)):
                            continue
                        # The reference must describe both completed and pending
                        # rows. Switch only when both transformed histories fit.
                        with np.errstate(over="ignore", invalid="ignore"):
                            cand_hr = hist_r[:, c, k] + db * hist_u[:, c] + dc
                            cand_pr = pending_r_sum[c, k] + db * pending_u_sum[c] + pending_count * dc
                        if np.all(np.isfinite(cand_hr)) and math.isfinite(cand_pr):
                            hist_r[:, c, k] = cand_hr
                            pending_r_sum[c, k] = cand_pr
                            hist_beta_ref[c, k] = new_b
                            hist_c_ref[c, k] = new_c
                    hist_beta_locked[c] = True

        r_hist_batch = np.zeros_like(s)
        for c in range(chains):
            uc = u_hist_batch[:, c]
            for k in range(2):
                br = float(hist_beta_ref[c, k])
                cr = float(hist_c_ref[c, k])
                with np.errstate(over="ignore", invalid="ignore"):
                    residual = uc * (s[:, c, k] - br) - cr
                # A small weight may offset an overflowing difference, or its
                # scaled float may vanish before a large observation is applied.
                repair = ~np.isfinite(residual) | ((uc == 0.0) & (w[:, c] > 0.0))
                for t in np.flatnonzero(repair):
                    dy = xf_sub(xf_from_float(s[t, c, k]), xf_from_float(br))
                    rm, re = xf_mul(xf_from_float(w[t, c]), dy)
                    residual[t] = xf_to_float(xf_sub((rm, re - int(hist_u_exp[c])), xf_from_float(cr)))
                r_hist_batch[:, c, k] = residual
        hist_u, hist_r, pending_u_sum, pending_r_sum, pending_count, hist_bin_size = _append_tau_history(
            hist_u, hist_r, pending_u_sum, pending_r_sum, pending_count, hist_bin_size,
            u_hist_batch, r_hist_batch,
        )

        if angular:
            _accumulate_weighted_samples(
                raw["angular_samples"], w, (acc_ang_wy_m, acc_ang_wy_e), low_sums["ang_wy"]
            )
        if multipoles:
            _accumulate_weighted_samples(
                raw["multipole_samples"], w, (acc_mp_wy_m, acc_mp_wy_e), low_sums["mp_wy"]
            )
        if fss_shape is not None:
            _accumulate_weighted_samples(raw["fss_samples"], w, acc_fss_wy, low_sums["fss_wy"])
            fss_exact = _accumulate_fss_exact(raw["fss_samples"], w, fss_exact)
        if raw["correlator_data"] is not None:
            cd = raw["correlator_data"]
            cnt = cd["count"]
            if "chain_weights_xf" in cd and cd["chain_weights_xf"] is not None:
                cwm_b, cwe_b = xf_chain_weights(cd["chain_weights_xf"], chains)
            else:
                cw_raw = np.asarray(cd["chain_weights"], dtype=float)
                cwm_b = np.empty(chains, dtype=float)
                cwe_b = np.empty(chains, dtype=np.int64)
                for c in range(chains):
                    cwm_b[c], cwe_b[c] = xf_from_float(cw_raw[c])

            if acc_corr_2pt is None:
                acc_corr_w_sum = np.zeros(chains, dtype=float)
                acc_corr_w_exp = np.full(chains, -10**9, dtype=np.int64)
                acc_corr_2pt = {k: np.zeros_like(v, dtype=float) for k, v in cd["means_2pt"].items()}
                acc_corr_1pt_t2 = {k: np.zeros_like(v, dtype=float) for k, v in cd["means_1pt_t2"].items()}
                acc_corr_1pt_t1 = {k: np.zeros_like(v, dtype=float) for k, v in cd["means_1pt_t1"].items()}
                acc_corr_1pt_by_time = {k: np.zeros_like(v, dtype=float) for k, v in cd["means_1pt_by_time"].items()}
                corr_meta = {
                    "n": n,
                    "theta": cd["theta"],
                    "slices": cd["slices"],
                    "dt": cd["dt"],
                    "n_anchors": cd.get("n_anchors", n_anchors),
                    "min_buffer": cd.get("min_buffer", min_buffer),
                    "min_exterior_buffer_tau": cd["min_exterior_buffer_tau"],
                    "taus": cd["taus"],
                    "tau_steps": cd["tau_steps"],
                    "unique_times": cd["unique_times"],
                    "step_map": cd["step_map"],
                    **{k: cd[k] for k in ("block_metadata", "anchor_grid_step") if k in cd},
                    "singlet_labels": cd["singlet_labels"],
                    "keys_2pt": sorted(cd["means_2pt"].keys()),
                    "keys_1pt": sorted(cd["means_1pt_t2"].keys()),
                    "keys_1pt_by_time": sorted(cd["means_1pt_by_time"].keys()),
                }

            for key in ("block_metadata", "anchor_grid_step"):
                if cd.get(key) != corr_meta.get(key):
                    raise ValueError(f"incompatible correlator {key} in checkpoint or batch")

            # Store every numerator in the units of its chain's new total weight.
            # Apply exponent shifts to the observable product, so a tiny relative
            # weight can still contribute when multiplied by a large measurement.
            old_exp = acc_corr_w_exp.copy()
            for c in range(chains):
                acc_corr_w_sum[c], acc_corr_w_exp[c] = xf_add(
                    (acc_corr_w_sum[c], old_exp[c]), (cwm_b[c], cwe_b[c])
                )
            for acc_d, src_d in (
                (acc_corr_2pt, cd["means_2pt"]),
                (acc_corr_1pt_t2, cd["means_1pt_t2"]),
                (acc_corr_1pt_t1, cd["means_1pt_t1"]),
                (acc_corr_1pt_by_time, cd["means_1pt_by_time"]),
            ):
                for k, v in src_d.items():
                    col = (chains,) + (1,) * (v.ndim - 1)
                    active_values = np.where(cwm_b.reshape(col) > 0.0, v, 0.0)
                    acc_d[k] = np.ldexp(acc_d[k], (old_exp - acc_corr_w_exp).reshape(col))
                    acc_d[k] += _scaled_weighted_values(active_values, cwm_b, cwe_b - acc_corr_w_exp)
            acc_corr_count += cnt
            corr_meta["count"] = acc_corr_count

        if ckpt_path is not None:
            with timer.phase("checkpoint_io"):
                ckpt_path.parent.mkdir(parents=True, exist_ok=True)
                # Snapshot cumulative wall/CPU time prior to final np.savez/os.replace
                # (a single atomic file cannot record its own post-flush duration; subsequent
                # same-process checkpoints automatically include all prior writes via perf_counter()-t0).
                cur_wall = prior_wall_s + (perf_counter() - t0)
                cur_cpu = prior_cpu_s + max(0.0, cpu_time_info()["self_cpu_s"] - cpu0["self_cpu_s"])
                meta_out = dict(expected_meta)
                meta_out.update({
                    "done_sweeps": done_sweeps,
                    "done_warmup": done_warmup,
                    "hist_bin_size": int(hist_bin_size),
                    "pending_count": int(pending_count),
                    "checkpoint_timing_mode": "pre_final_write",
                    "acc_worker_wall_s": cur_wall,
                    "acc_worker_cpu_s": cur_cpu,
                })
                payload = {
                    "meta_json": np.asarray(json.dumps(meta_out), dtype=str),
                    "final_fields": fields,
                    "cur_step_by_chain": cur_steps,
                    "rng_state_json": np.asarray(json.dumps(raw["rng_state"]), dtype=str),
                    "acc_w_m": acc_w_m,
                    "acc_w_e": acc_w_e,
                    "acc_wy_m": acc_wy_m,
                    "acc_wy_e": acc_wy_e,
                    "acc_su2_m": acc_su2_m,
                    "acc_su2_e": acc_su2_e,
                    "acc_sq_m": acc_sq_m,
                    "acc_sq_e": acc_sq_e,
                    "acc_beta_m": acc_beta_m,
                    "acc_beta_e": acc_beta_e,
                    "acc_se2_m": acc_se2_m,
                    "acc_se2_e": acc_se2_e,
                    "acc_accepts": acc_accepts,
                    "phase_timings_json": np.asarray(json.dumps(timer.to_dict()), dtype=str),
                }
                for name, (m, e) in low_sums.items():
                    payload[f"acc_{name}_lo_m"] = m
                    payload[f"acc_{name}_lo_e"] = e
                if hist_u is not None:
                    payload["hist_u"] = hist_u
                    payload["hist_r"] = hist_r
                payload["hist_u_exp"] = hist_u_exp
                if hist_beta_ref is not None:
                    payload["hist_beta_ref"] = hist_beta_ref
                    payload["hist_c_ref"] = hist_c_ref
                payload["hist_beta_locked"] = hist_beta_locked
                if pending_u_sum is not None:
                    payload["pending_u_sum"] = pending_u_sum
                    payload["pending_r_sum"] = pending_r_sum
                if angular:
                    payload["acc_ang_wy_m"] = acc_ang_wy_m
                    payload["acc_ang_wy_e"] = acc_ang_wy_e
                if multipoles:
                    payload["acc_mp_wy_m"] = acc_mp_wy_m
                    payload["acc_mp_wy_e"] = acc_mp_wy_e
                if fss_shape is not None:
                    payload["acc_fss_wy_m"], payload["acc_fss_wy_e"] = acc_fss_wy
                    for name in ("weight", "wy"):
                        payload["fss_exact_"+name+"_terms"] = np.asarray(fss_exact[name+"_terms"], dtype=str)
                        payload["fss_exact_"+name+"_exponent"] = np.asarray(fss_exact[name+"_exponent"], dtype=np.int64)
                    payload["fss_exact_sha256"] = np.asarray(_fss_exact_digest(fss_exact), dtype=str)
                if acc_corr_2pt is not None:
                    payload["corr_meta_json"] = np.asarray(json.dumps(corr_meta), dtype=str)
                    payload["acc_corr_w_sum"] = acc_corr_w_sum
                    payload["acc_corr_w_exp"] = acc_corr_w_exp
                    for k, v in acc_corr_2pt.items():
                        payload[f"c2_{k}"] = v
                    for k, v in acc_corr_1pt_t2.items():
                        payload[f"c1t2_{k}"] = v
                    for k, v in acc_corr_1pt_t1.items():
                        payload[f"c1t1_{k}"] = v
                    for k, v in acc_corr_1pt_by_time.items():
                        payload[f"c1bt_{k}"] = v
                tmp_path = ckpt_path.with_name(f"{ckpt_path.stem}.{os.getpid()}.tmp.npz")
                np.savez(tmp_path, **payload)
                os.replace(tmp_path, ckpt_path)

    cpu1 = cpu_time_info()
    mem1 = process_memory_info()
    wall = prior_wall_s + (perf_counter() - t0)
    cpu_self = prior_cpu_s + max(0.0, cpu1["self_cpu_s"] - cpu0["self_cpu_s"])

    corr_out = None
    if acc_corr_2pt is not None and acc_corr_count > 0:
        def _norm_corr(d_map):
            out = {}
            for k, v in d_map.items():
                wb = acc_corr_w_sum.reshape((chains,) + (1,) * (v.ndim - 1))
                out[k] = np.divide(v, wb, out=np.full_like(v, np.nan), where=wb > 0.0)
            return out

        cw_m_out = np.zeros(chains, dtype=float)
        cw_e_out = np.zeros(chains, dtype=np.int64)
        cw_f_out = np.zeros(chains, dtype=float)
        for c in range(chains):
            if acc_corr_w_sum[c] > 0.0:
                ms, es = math.frexp(float(acc_corr_w_sum[c]))
                cw_m_out[c] = ms
                cw_e_out[c] = int(acc_corr_w_exp[c]) + es
                cw_f_out[c] = xf_to_float((ms, int(cw_e_out[c])))

        corr_out = {
            "n": n,
            "theta": corr_meta["theta"],
            "slices": corr_meta["slices"],
            "dt": corr_meta["dt"],
            "n_anchors": corr_meta.get("n_anchors", n_anchors),
            "min_buffer": corr_meta.get("min_buffer", min_buffer),
            "min_exterior_buffer_tau": corr_meta["min_exterior_buffer_tau"],
            "taus": corr_meta["taus"],
            "tau_steps": corr_meta["tau_steps"],
            "unique_times": corr_meta["unique_times"],
            "step_map": corr_meta["step_map"],
            **{k: corr_meta[k] for k in ("block_metadata", "anchor_grid_step") if k in corr_meta},
            "singlet_labels": corr_meta["singlet_labels"],
            "count": acc_corr_count,
            "chain_weights": cw_f_out,
            "chain_weights_xf": (cw_m_out, cw_e_out),
            "means_2pt": _norm_corr(acc_corr_2pt),
            "means_1pt_t2": _norm_corr(acc_corr_1pt_t2),
            "means_1pt_t1": _norm_corr(acc_corr_1pt_t1),
            "means_1pt_by_time": _norm_corr(acc_corr_1pt_by_time),
        }

    return {
        "chunk_id": chunk_id,
        "chains": chains,
        "done_sweeps": done_sweeps,
        "tuned_step_by_chain": cur_steps.copy(),
        "w_m": acc_w_m,
        "w_e": acc_w_e,
        "wy_m": acc_wy_m,
        "wy_e": acc_wy_e,
        "su2_m": acc_su2_m,
        "su2_e": acc_su2_e,
        "sq_m": acc_sq_m,
        "sq_e": acc_sq_e,
        "beta_m": acc_beta_m,
        "beta_e": acc_beta_e,
        "se2_m": acc_se2_m,
        "se2_e": acc_se2_e,
        "accepts": acc_accepts,
        "ang_wy": (acc_ang_wy_m, acc_ang_wy_e),
        "mp_wy": (acc_mp_wy_m, acc_mp_wy_e),
        **({"fss_wy": acc_fss_wy, "fss_exact": fss_exact} if fss_shape is not None else {}),
        "low_sums": low_sums,
        "correlator_data": corr_out,
        "hist_u": hist_u,
        "hist_r": hist_r,
        "hist_u_exp": hist_u_exp,
        "hist_beta_ref": hist_beta_ref,
        "hist_bin_size": int(hist_bin_size),
        "blas_threads_enforced": bool(_WORKER_BLAS_ENFORCED),
        "phase_timings": timer.to_dict(),
        "worker_wall_seconds": wall,
        "worker_cpu_seconds": cpu_self,
        "worker_peak_rss_mib": mem1["peak_rss_bytes"] / (1024.0 ** 2),
        "worker_final_rss_mib": mem1["rss_bytes"] / (1024.0 ** 2),
    }


def run_parallel(
    n, g, theta, slices, warmup, sweeps, chains, seed, step,
    method="mala", backend="banded", *,
    engine="python",
    workers=1, batch_sweeps=None, checkpoint_dir=None, resume=False,
    angular=False, multipoles=True, correlator_tau_steps=None,
    measure_every=1, n_anchors=1, min_buffer=0, avg_spatial=True,
    auto_tune_step=True, bridge_weight=0.0, bridge_theta0=0.9,
    monitor_interval=1.0, progress_label=None, shard_export_path=None,
    higher_order=False, operators=None, anchor_grid_step=None,
    propagator="joint", fss_lmax=None, init_mode="gaussian",
):
    """Run independent chains across worker processes with resource monitoring & checkpointing."""
    if init_mode not in ("gaussian", "zeros"):
        raise ValueError("init_mode must be gaussian or zeros")
    if init_mode == "zeros" and backend != "banded":
        raise ValueError("init_mode='zeros' requires backend='banded'")
    if propagator not in ("joint", "strang4"):
        raise ValueError("propagator must be joint or strang4")
    if fss_lmax is not None and (isinstance(fss_lmax, (bool, np.bool_))
            or not isinstance(fss_lmax, (int, np.integer)) or not 1 <= fss_lmax <= n - 1):
        raise ValueError("fss_lmax must be an integer in [1, n-1]")
    extension_meta = {}
    if init_mode != "gaussian":
        extension_meta["init_mode"] = init_mode
    if propagator != "joint":
        extension_meta["propagator"] = propagator
    if fss_lmax is not None:
        extension_meta["fss_lmax"] = int(fss_lmax)
    if anchor_grid_step is not None:
        if (engine != "cpp" or isinstance(anchor_grid_step, bool)
                or not isinstance(anchor_grid_step, (int, np.integer)) or anchor_grid_step < 1):
            raise ValueError("anchor_grid_step requires engine='cpp' and a positive integer")
        anchor_grid_step = int(anchor_grid_step)
    # Validate ALL arguments strictly BEFORE creating any checkpoint directory lock.
    for arg_name, arg_val, min_v in (
        ("n", n, 1),
        ("slices", slices, 2),
        ("warmup", warmup, 0),
        ("sweeps", sweeps, 1),
        ("chains", chains, 2),
        ("workers", workers, 1),
        ("measure_every", measure_every, 1),
        ("n_anchors", n_anchors, 1),
        ("min_buffer", min_buffer, 0),
    ):
        if not isinstance(arg_val, (int, np.integer)) or isinstance(arg_val, bool) or arg_val < min_v:
            raise ValueError(f"require integer {arg_name} >= {min_v}")
    if int(slices) % 2 != 0:
        raise ValueError("require even slices >= 2")
    if not isinstance(seed, (int, np.integer)) or isinstance(seed, bool):
        raise ValueError("require integer seed")
    if batch_sweeps is not None:
        if not isinstance(batch_sweeps, (int, np.integer)) or isinstance(batch_sweeps, bool) or batch_sweeps < 1:
            raise ValueError("batch_sweeps must be a positive integer or None")
    n = int(n)
    slices = int(slices)
    warmup = int(warmup)
    sweeps = int(sweeps)
    chains = int(chains)
    workers = int(workers)
    measure_every = int(measure_every)
    n_anchors = int(n_anchors)
    min_buffer = int(min_buffer)
    seed = int(seed)
    g = float(g)
    theta = float(theta)
    step = float(step)
    bridge_weight = float(bridge_weight)
    bridge_theta0 = float(bridge_theta0)
    if not np.isfinite(g) or not 0.0 <= g <= 4.0 or not np.isfinite(theta) or theta <= 0.0:
        raise ValueError("require finite 0 <= g <= 4 and theta > 0")
    if not np.isfinite(bridge_weight) or bridge_weight < 0.0 or not np.isfinite(bridge_theta0) or bridge_theta0 <= 0.0:
        raise ValueError("require finite bridge_weight >= 0 and bridge_theta0 > 0")
    if method not in ("pcn", "mala"):
        raise ValueError("method must be pcn or mala")
    if backend not in ("dense", "banded"):
        raise ValueError("backend must be dense or banded")
    if engine not in ("python", "cpp"):
        raise ValueError("engine must be python or cpp")
    if operators is not None:
        operators = tuple(operators)
    operator_meta = _operator_metadata(n, engine, higher_order, operators, avg_spatial)
    summary_specs = None
    if operator_meta:
        from cpp_cpu.operators import higher_order_operators, operator_spec
        resolved = operators if operators is not None else higher_order_operators(n, avg_spatial=avg_spatial)
        summary_specs = [operator_spec(spec) for spec in resolved]
    if engine == "cpp":
        if backend != "banded":
            raise ValueError("engine='cpp' requires backend='banded'")
        if angular:
            raise ValueError("engine='cpp' does not support angular=True")
        _get_run_chains_fn("cpp")
        from cpp_cpu.wrapper import HERE as _cpp_dir
        _lib_name = "libdqcp_cpu_audit.so" if os.environ.get("DQCP_AUDIT_NEW") == "1" else "libdqcp_cpu.so"
        if not (_cpp_dir / _lib_name).exists():
            raise FileNotFoundError(f"Missing native library {_cpp_dir / _lib_name}; compile cpp_cpu first")

    from .angular import summarize_angular, summarize_multipoles
    from .correlators import build_time_pairs, summarize_correlators
    from .resources import PhaseTimer, ResourceMonitor, host_hardware_info

    # Validate correlator_tau_steps upfront (supports Python lists or 1D NumPy arrays cleanly)
    corr_steps_clean = None
    pairs_per_meas = 0
    if correlator_tau_steps is not None:
        raw_steps = (
            correlator_tau_steps.tolist()
            if isinstance(correlator_tau_steps, np.ndarray)
            else list(correlator_tau_steps)
        )
        if len(raw_steps) > 0:
            _, step_map_val = build_time_pairs(
                slices, raw_steps, n_anchors=n_anchors, min_buffer=min_buffer, anchor_grid_step=anchor_grid_step
            )
            corr_steps_clean = sorted(step_map_val.keys())
            pairs_per_meas = sum(len(ps) for ps in step_map_val.values())

    n_workers = min(workers, chains)
    base = chains // n_workers
    rem = chains % n_workers
    chunk_sizes = [base + (1 if i < rem else 0) for i in range(n_workers)]
    child_seeds = np.random.SeedSequence(seed).spawn(n_workers)

    ckpt_root = Path(checkpoint_dir) if checkpoint_dir else None
    tasks = []
    for idx, (c_sz, c_seed) in enumerate(zip(chunk_sizes, child_seeds)):
        tasks.append({
            "chunk_id": idx,
            "n": n,
            "g": g,
            "theta": theta,
            "slices": slices,
            "warmup": warmup,
            "sweeps": sweeps,
            "chains": int(c_sz),
            "step": step,
            "method": method,
            "backend": backend,
            "engine": engine,
            "angular": bool(angular),
            "multipoles": bool(multipoles),
            "correlator_tau_steps": corr_steps_clean,
            "measure_every": measure_every,
            "anchor_grid_step": anchor_grid_step,
            "n_anchors": n_anchors,
            "min_buffer": min_buffer,
            "avg_spatial": bool(avg_spatial),
            "auto_tune_step": bool(auto_tune_step),
            "bridge_weight": bridge_weight,
            "bridge_theta0": bridge_theta0,
            "batch_sweeps": int(batch_sweeps) if batch_sweeps else None,
            "ckpt_path": str(ckpt_root / f"chunk_{idx:04d}.npz") if ckpt_root else None,
            "resume": bool(resume),
            "seed_entropy": int(c_seed.generate_state(1, dtype=np.uint64)[0]),
            "higher_order": higher_order, "operators": operators,
            **extension_meta,
        })

    lock_path = None
    chunk_results = [None] * n_workers
    try:
        if ckpt_root is not None:
            ckpt_root.mkdir(parents=True, exist_ok=True)
            cand_lock = ckpt_root / ".so5_ckpt.lock"
            try:
                fd = os.open(str(cand_lock), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                lock_path = cand_lock
                with os.fdopen(fd, "w", encoding="utf-8") as lf:
                    lf.write(f"pid={os.getpid()}\n")
            except FileExistsError:
                raise RuntimeError(
                    f"checkpoint directory {ckpt_root} is locked by another run ({cand_lock}); "
                    "use a dedicated checkpoint directory per concurrent run or remove a stale lockfile"
                ) from None

        with ResourceMonitor(interval_sec=monitor_interval) as mon:
            if n_workers == 1:
                chunk_results[0] = _worker_task(tasks[0])
            else:
                ctx = multiprocessing.get_context("spawn")
                with ProcessPoolExecutor(
                    max_workers=n_workers, mp_context=ctx, initializer=_init_worker
                ) as pool:
                    fut_map = {pool.submit(_worker_task, t): t["chunk_id"] for t in tasks}
                    completed = 0
                    for fut in as_completed(fut_map):
                        cid = fut_map[fut]
                        chunk_results[cid] = fut.result()
                        completed += 1
                        if progress_label and (completed == n_workers or completed % max(1, n_workers // 4) == 0):
                            print(
                                f"[{progress_label}] chunks {completed}/{n_workers} done "
                                f"(last peak_rss={chunk_results[cid]['worker_peak_rss_mib']:.1f} MiB)",
                                file=sys.stderr,
                                flush=True,
                            )
    finally:
        if lock_path is not None:
            lock_path.unlink(missing_ok=True)

    mon_summary = {k: v for k, v in mon.summary.items() if k != "timeline"}
    if shard_export_path is not None:
        exp_path = Path(shard_export_path)
        exp_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = exp_path.with_suffix(exp_path.suffix + ".tmp")
        shard_payload = {
            "shard_schema_version": 1,
            "meta": {
                "n": n, "g": g, "theta": theta, "slices": slices, "warmup": warmup,
                "sweeps": sweeps, "seed": seed, "step": step, "method": method, "backend": backend,
                "engine": engine,
                "auto_tune_step": bool(auto_tune_step), "bridge_weight": bridge_weight,
                "bridge_theta0": bridge_theta0, "angular": bool(angular),
                "multipoles": bool(multipoles), "correlator_tau_steps": corr_steps_clean,
                "measure_every": measure_every, "n_anchors": n_anchors,
                "min_buffer": min_buffer, "avg_spatial": bool(avg_spatial),
                "pairs_per_meas": pairs_per_meas,
                "monitor_summary": mon_summary,
                **({"anchor_grid_step": anchor_grid_step} if anchor_grid_step is not None else {}),
                **operator_meta,
                **extension_meta,
                **({"operator_specs": summary_specs} if operator_meta else {}),
            },
            "chunk_results": chunk_results,
        }
        with gzip.open(tmp_path, "wb") as gz:
            pickle.dump(shard_payload, gz, protocol=4)
        os.replace(tmp_path, exp_path)

    result = aggregate_chunk_results(
        chunk_results,
        n=n, g=g, theta=theta, slices=slices, warmup=warmup, seed=seed, step=step,
        method=method, backend=backend, engine=engine, auto_tune_step=auto_tune_step,
        bridge_weight=bridge_weight, bridge_theta0=bridge_theta0,
        angular=angular, multipoles=multipoles, corr_steps_clean=corr_steps_clean,
        measure_every=measure_every, n_anchors=n_anchors, min_buffer=min_buffer,
        pairs_per_meas=pairs_per_meas, monitor_summary=mon_summary, operator_specs=summary_specs,
        propagator=propagator, fss_lmax=fss_lmax,
    )
    result.update(operator_meta)
    if init_mode != "gaussian":
        result["init_mode"] = init_mode
    return result


def aggregate_chunk_results(
    chunk_results, *, n, g, theta, slices, warmup, seed, step, method, backend,
    engine="python",
    auto_tune_step, bridge_weight, bridge_theta0, angular, multipoles,
    corr_steps_clean, measure_every, n_anchors, min_buffer, pairs_per_meas,
    monitor_summary=None, operator_specs=None,
    propagator="joint", fss_lmax=None,
):
    """Aggregate worker chunk results across one or more independent shards."""
    from .angular import summarize_angular, summarize_multipoles
    from .correlators import summarize_correlators
    from .resources import PhaseTimer, host_hardware_info

    if not chunk_results:
        raise ValueError("chunk_results must be non-empty")
    n_workers = len(chunk_results)
    chunk_sizes = [int(r["chains"]) for r in chunk_results]
    chains = int(sum(chunk_sizes))
    if chains < 2:
        raise ValueError("need at least 2 chains to aggregate")

    done_sweeps_set = {int(r["done_sweeps"]) for r in chunk_results}
    if len(done_sweeps_set) != 1:
        raise RuntimeError(f"inconsistent done_sweeps across workers: {sorted(done_sweeps_set)}")
    actual_sweeps = next(iter(done_sweeps_set))

    # Extended-exponent orthogonal aggregation across all workers:
    # immune to extreme-weight numerator erasure, column/moment underflow, and cross-term NaN/cancellation.
    w_m = np.concatenate([r["w_m"] for r in chunk_results], axis=0)
    w_e = np.concatenate([r["w_e"] for r in chunk_results], axis=0)
    wy_m = np.concatenate([r["wy_m"] for r in chunk_results], axis=0)
    wy_e = np.concatenate([r["wy_e"] for r in chunk_results], axis=0)
    su2_m = np.concatenate([r["su2_m"] for r in chunk_results], axis=0)
    su2_e = np.concatenate([r["su2_e"] for r in chunk_results], axis=0)
    sq_m = np.concatenate([r["sq_m"] for r in chunk_results], axis=0)
    sq_e = np.concatenate([r["sq_e"] for r in chunk_results], axis=0)
    beta_m = np.concatenate([r["beta_m"] for r in chunk_results], axis=0)
    beta_e = np.concatenate([r["beta_e"] for r in chunk_results], axis=0)
    se2_m = np.concatenate([r["se2_m"] for r in chunk_results], axis=0)
    se2_e = np.concatenate([r["se2_e"] for r in chunk_results], axis=0)
    accepts = np.concatenate([r["accepts"] for r in chunk_results], axis=0)
    tuned_steps = np.concatenate([r["tuned_step_by_chain"] for r in chunk_results], axis=0)

    def pool_pairs(pairs):
        mantissas, exponents = zip(*pairs)
        return np.concatenate(mantissas), np.concatenate(exponents)

    def pool_lows(name):
        return pool_pairs(r["low_sums"][name] for r in chunk_results)

    w_lo, wy_lo = pool_lows("w"), pool_lows("wy")
    values, chain_means, _, _, se, jk_bias, w_tot_xf, _, _ = xf_weighted_mean_and_loo(
        w_m, w_e, wy_m, wy_e, w_lo=w_lo, wy_lo=wy_lo
    )

    total_n = actual_sweeps * chains
    w_bar_xf = xf_div(w_tot_xf, xf_from_float(total_n))
    denom_var_xf = xf_mul(xf_from_float(max(1, total_n - 1)), xf_mul(w_bar_xf, w_bar_xf))
    sum_u2_norm = (0.0, 0)
    for c in range(chains):
        sum_u2_norm = xf_hypot(sum_u2_norm, (float(su2_m[c]), int(su2_e[c])))

    mu_pool_xf = []
    ess = np.full(2, np.nan, dtype=float)
    within_var_xf_by_obs = [[None] * chains, [None] * chains]
    denom_within_xf = xf_from_float(max(1, actual_sweeps - 1))
    for k in range(2):
        wy_tot_k = xf_sum_1d(wy_m[:, k], wy_e[:, k], lo=(wy_lo[0][:, k], wy_lo[1][:, k]))
        mu_k = xf_div(wy_tot_k, w_tot_xf)
        mu_pool_xf.append(mu_k)
        resid_norm_k = (0.0, 0)
        for c in range(chains):
            st_ck = {
                "n": actual_sweeps,
                "W": (float(w_m[c]), int(w_e[c])),
                "WY": (float(wy_m[c, k]), int(wy_e[c, k])),
                "W_lo": (w_lo[0][c], w_lo[1][c]),
                "WY_lo": (wy_lo[0][c, k], wy_lo[1][c, k]),
                "sU2": (float(su2_m[c]), int(su2_e[c])),
                "sQ": (float(sq_m[c]), int(sq_e[c])),
                "beta": (float(beta_m[c, k]), int(beta_e[c, k])),
                "sE2": (float(se2_m[c, k]), int(se2_e[c, k])),
            }
            tr_ck, wi_ck = chain_resid_norms(st_ck, mu_k)
            resid_norm_k = xf_hypot(resid_norm_k, tr_ck)
            within_var_xf_by_obs[k][c] = xf_div(xf_mul(wi_ck, wi_ck), denom_within_xf)
        var_k_xf = xf_div(xf_mul(resid_norm_k, resid_norm_k), denom_var_xf)
        if not xf_is_zero(var_k_xf) and np.isfinite(se[k]) and se[k] > 0.0:
            se_k_xf = xf_from_float(se[k])
            ess[k] = xf_to_float(xf_div(var_k_xf, xf_mul(se_k_xf, se_k_xf)))

    if not xf_is_zero(sum_u2_norm):
        ratio_u = xf_div(w_tot_xf, sum_u2_norm)
        rw_ess = xf_to_float(xf_div(xf_mul(ratio_u, ratio_u), xf_from_float(total_n)))
    else:
        rw_ess = 0.0

    result = {
        "n": int(n),
        "g": float(g),
        "theta": float(theta),
        "slices": int(slices),
        "dt": float(theta / slices),
        "warmup": int(warmup),
        "sweeps": int(actual_sweeps),
        "chains": int(chains),
        "workers": int(n_workers),
        "seed": int(seed),
        "step": float(step),
        "tuned_step_mean": float(np.mean(tuned_steps)),
        "tuned_step_by_chain": tuned_steps.tolist(),
        "auto_tune_step": bool(auto_tune_step),
        "bridge_weight": float(bridge_weight),
        "bridge_theta0": float(bridge_theta0),
        "reweight_ess_fraction": rw_ess,
        "method": method,
        "backend": backend,
        "engine": str(engine),
        "acceptance": float(accepts.mean() / (actual_sweeps * slices)),
        "acceptance_by_chain": (accepts / (actual_sweeps * slices)).tolist(),
        "wall_seconds": (
            float(monitor_summary["wall_seconds"])
            if monitor_summary is not None and "wall_seconds" in monitor_summary
            else float(max(r["worker_wall_seconds"] for r in chunk_results))
        ),
    }
    for i, name in enumerate(("energy", "m2")):
        result[name] = float(values[i])
        result[name + "_se"] = float(se[i])
        result[name + "_jk_bias"] = float(jk_bias[i])
        result[name + "_chain_means"] = [
            (float(v) if np.isfinite(v) else None) for v in chain_means[:, i]
        ]
        result[name + "_ess_estimate"] = (
            float(ess[i])
            if np.isfinite(ess[i]) and ess[i] > 0.0 else None
        )

    # Coordinator-level global-pooled-mean tau_int: worker-partition invariant (#36) and
    # cancellation-free via OLS-centered histories + non-negative orthogonal raw variances (R4-6).
    n_blocks_tau = 8
    tau_by_obs = [None, None]
    if actual_sweeps > 1:
        for k in range(2):
            tau_vals_k = []
            c_offset = 0
            for r in chunk_results:
                c_loc = int(r["chains"])
                hu = r.get("hist_u")
                hr = r.get("hist_r")
                he = r.get("hist_u_exp")
                hb = r.get("hist_beta_ref")
                bsize = int(r.get("hist_bin_size", 1))
                if hu is None or hr is None or he is None or hb is None or hu.shape[0] < n_blocks_tau * 4:
                    c_offset += c_loc
                    continue
                n_rows = hu.shape[0]
                usable = (n_rows // n_blocks_tau) * n_blocks_tau
                for lc in range(c_loc):
                    gc = c_offset + lc
                    e_u = int(he[lc])
                    if e_u == -10**9:
                        continue
                    u_col = hu[:usable, lc]
                    r_col = hr[:usable, lc, k]
                    if not np.all(np.isfinite(r_col)):
                        continue
                    dr, exp_r = _scaled_differences(r_col)
                    du, exp_du = _scaled_differences(u_col)
                    dm, exp_dm = xf_sub(xf_from_float(hb[lc, k]), mu_pool_xf[k])
                    if dm != 0.0 and np.any(du):
                        exp_weight_term = exp_du + exp_dm
                        common = max(exp_r, exp_weight_term) if np.any(dr) else exp_weight_term
                        dr = np.ldexp(dr, exp_r - common) + np.ldexp(dm * du, exp_weight_term - common)
                        exp_r = common
                    raw_var = within_var_xf_by_obs[k][gc] if bsize > 1 else None
                    t_c = _tau_block_ratio(dr, n_blocks_tau, bsize, e_u + exp_r, raw_var)
                    if t_c is not None and math.isfinite(t_c) and t_c >= 0.0:
                        tau_vals_k.append(t_c)
                c_offset += c_loc
            if tau_vals_k:
                t_mean = float(np.mean(tau_vals_k))
                tau_by_obs[k] = t_mean if (math.isfinite(t_mean) and t_mean > 0.0) else None
    result["tau_int_energy"] = tau_by_obs[0]
    result["tau_int_m2"] = tau_by_obs[1]

    if angular:
        result.update(summarize_angular(
            None, already_chain_means=True, chain_weights_xf=(w_m, w_e), chain_weights_lo=w_lo,
            wy_xf=pool_pairs(r["ang_wy"] for r in chunk_results), wy_lo=pool_lows("ang_wy"),
        ))
    if multipoles:
        result["multipoles"] = summarize_multipoles(
            None, already_chain_means=True, chain_weights_xf=(w_m, w_e), chain_weights_lo=w_lo,
            wy_xf=pool_pairs(r["mp_wy"] for r in chunk_results), wy_lo=pool_lows("mp_wy"),
        )
    if propagator != "joint":
        result["propagator"] = propagator
    if fss_lmax is not None:
        from .angular import summarize_fss
        result["fss_lmax"] = int(fss_lmax)
        result["fss"] = summarize_fss(
            None, lmax=fss_lmax, already_chain_means=True,
            chain_weights_xf=(w_m, w_e), chain_weights_lo=w_lo,
            wy_xf=pool_pairs(r["fss_wy"] for r in chunk_results), wy_lo=pool_lows("fss_wy"),
            exact_dyadic=_pool_fss_exact([r["fss_exact"] for r in chunk_results]),
        )
        result["fss_chain_means"] = result["fss"]["fss_chain_means"]
        result["fss"].update(_fss_projection_diagnostics(result["fss"]))
    if corr_steps_clean is not None:
        c0 = chunk_results[0]["correlator_data"]
        for chunk in chunk_results[1:]:
            other = chunk['correlator_data']
            for key in ('block_metadata', 'anchor_grid_step'):
                if other.get(key) != c0.get(key):
                    raise ValueError(f'incompatible correlator {key} across chunks')
        merged_corr = {
            **{k: c0[k] for k in ("block_metadata", "anchor_grid_step") if k in c0},
            "n": int(n),
            "theta": c0["theta"],
            "slices": c0["slices"],
            "dt": c0["dt"],
            "n_anchors": c0.get("n_anchors", n_anchors),
            "min_buffer": c0.get("min_buffer", min_buffer),
            "min_exterior_buffer_tau": c0["min_exterior_buffer_tau"],
            "taus": c0["taus"],
            "tau_steps": c0["tau_steps"],
            "unique_times": c0["unique_times"],
            "step_map": c0["step_map"],
            "singlet_labels": c0["singlet_labels"],
            "count": c0["count"],
            "chain_weights": np.concatenate(
                [r["correlator_data"]["chain_weights"] for r in chunk_results], axis=0
            ),
            "chain_weights_xf": (
                np.concatenate([r["correlator_data"]["chain_weights_xf"][0] for r in chunk_results], axis=0),
                np.concatenate([r["correlator_data"]["chain_weights_xf"][1] for r in chunk_results], axis=0),
            ),
            "means_2pt": {
                k: np.concatenate([r["correlator_data"]["means_2pt"][k] for r in chunk_results], axis=0)
                for k in c0["means_2pt"]
            },
            "means_1pt_t2": {
                k: np.concatenate([r["correlator_data"]["means_1pt_t2"][k] for r in chunk_results], axis=0)
                for k in c0["means_1pt_t2"]
            },
            "means_1pt_t1": {
                k: np.concatenate([r["correlator_data"]["means_1pt_t1"][k] for r in chunk_results], axis=0)
                for k in c0["means_1pt_t1"]
            },
            "means_1pt_by_time": {
                k: np.concatenate([r["correlator_data"]["means_1pt_by_time"][k] for r in chunk_results], axis=0)
                for k in c0["means_1pt_by_time"]
            },
        }
        weights_are_fixed = float(bridge_weight) == 0.0
        if operator_specs is None:
            result["correlators"] = summarize_correlators(merged_corr, deterministic_weights=weights_are_fixed,
                                                     calibration_diagnostics=(fss_lmax is not None))
        else:
            from cpp_cpu.wrapper import summarize_plan_correlators
            result["correlators"] = summarize_plan_correlators(
                merged_corr, operator_specs, deterministic_weights=weights_are_fixed,
                calibration_diagnostics=(fss_lmax is not None),
            )

    merged_timer = PhaseTimer()
    for r in chunk_results:
        merged_timer.merge(r["phase_timings"])
    phase_dict = merged_timer.to_dict()

    worker_walls = [r["worker_wall_seconds"] for r in chunk_results]
    worker_cpus = [r["worker_cpu_seconds"] for r in chunk_results]
    worker_peaks = [r["worker_peak_rss_mib"] for r in chunk_results]
    sum_worker_cpu = float(sum(worker_cpus))
    sum_worker_wall = float(sum(worker_walls))
    mon_wall = float(monitor_summary["wall_seconds"]) if (monitor_summary and "wall_seconds" in monitor_summary) else 0.0
    wall_s = float(max(mon_wall, max(worker_walls)))
    total_slice_updates = (warmup + actual_sweeps) * slices * chains
    sum_sweep_update_s = sum(
        phase_dict.get(k, {}).get("seconds", 0.0)
        for k in ("assemble", "expm", "mala_drift", "pcn_weight", "qr_right", "qr_left", "cpp_sweep")
    )
    eq_meas_s = phase_dict.get("equal_measure", {}).get("seconds", 0.0)
    corr_meas_s = (
        phase_dict.get("correlator_greens", {}).get("seconds", 0.0)
        + phase_dict.get("correlator_wick", {}).get("seconds", 0.0)
    )
    n_corr_calls = (
        ((actual_sweeps + measure_every - 1) // measure_every) * chains * pairs_per_meas
        if corr_steps_clean is not None else 0
    )

    e_ess = result.get("energy_ess_estimate")
    result["resources"] = {
        "host": host_hardware_info(),
        "coordinator": dict(monitor_summary) if monitor_summary is not None else {"wall_seconds": wall_s},
        "workers_aggregate": {
            "workers": int(n_workers),
            "chains": int(chains),
            "chains_per_worker_max": int(max(chunk_sizes)),
            "worker_blas_threads_enforced": (
                all(bool(r.get("blas_threads_enforced", False)) for r in chunk_results)
                if n_workers > 1 else None
            ),
            "checkpoint_timing_mode": "pre_final_write",
            "sum_worker_wall_seconds": round(sum_worker_wall, 4),
            "mean_worker_wall_seconds": round(float(np.mean(worker_walls)), 4),
            "max_worker_wall_seconds": round(float(np.max(worker_walls)), 4),
            "sum_worker_cpu_seconds": round(sum_worker_cpu, 4),
            "total_core_hours": round(sum_worker_cpu / 3600.0, 6),
            "effective_parallel_cores": round(sum_worker_cpu / max(wall_s, 1e-9), 3),
            "parallel_efficiency": round(sum_worker_cpu / max(wall_s * n_workers, 1e-9), 4),
            "max_worker_peak_rss_mib": round(float(np.max(worker_peaks)), 3),
            "mean_worker_peak_rss_mib": round(float(np.mean(worker_peaks)), 3),
            "sum_worker_peak_rss_gib": round(float(sum(worker_peaks)) / 1024.0, 4),
        },
        "phase_breakdown": phase_dict,
        "unit_costs": {
            "slice_update_ms_per_chain": round(1000.0 * sum_sweep_update_s / max(total_slice_updates, 1), 5),
            "equal_measure_ms_per_chain": round(1000.0 * eq_meas_s / max(actual_sweeps * chains, 1), 5),
            "correlator_ms_per_tau_per_chain": (
                round(1000.0 * corr_meas_s / max(n_corr_calls, 1), 5) if n_corr_calls > 0 else 0.0
            ),
            "core_seconds_per_energy_ess": round(sum_worker_cpu / e_ess, 5) if (e_ess and e_ess > 0) else None,
        },
    }
    return result


def merge_shard_files(shard_paths, *, higher_order=None, operators=None):
    """Merge matching independent shards. An explicit plan also checks the caller's target."""
    paths = [Path(p) for p in shard_paths]
    if not paths:
        raise ValueError("shard_paths must be non-empty")
    payloads = []
    for p in paths:
        with gzip.open(p, "rb") as gz:
            payloads.append(pickle.load(gz))

    m0 = payloads[0]["meta"]
    if higher_order is not None or operators is not None:
        requested = _operator_metadata(m0["n"], m0.get("engine", "python"), bool(higher_order),
                                       operators, m0["avg_spatial"])
        _check_operator_metadata(m0, requested, paths[0])
    match_keys = (
        "n", "g", "theta", "slices", "warmup", "sweeps", "method", "backend",
        "auto_tune_step", "bridge_weight", "bridge_theta0", "angular", "multipoles",
        "correlator_tau_steps", "measure_every", "n_anchors", "min_buffer", "anchor_grid_step",
        "avg_spatial", "pairs_per_meas",
    )
    seeds = []
    shard_walls = []
    all_chunks = []
    for idx, pl in enumerate(payloads):
        if pl.get("shard_schema_version") != 1:
            raise ValueError(f"unsupported shard_schema_version in {paths[idx]}")
        m = pl["meta"]
        for key, default in (("propagator", "joint"), ("fss_lmax", None)):
            if m.get(key, default) != m0.get(key, default):
                raise ValueError(f"shard metadata mismatch on {key} in {paths[idx]}")
        _check_operator_metadata(m, m0, paths[idx])
        if m.get("operator_plan_fingerprint") is not None:
            if m.get("operator_specs") is None:
                raise ValueError(f"missing operator specifications in {paths[idx]}")
            _check_operator_metadata(
                m, _operator_metadata(m["n"], m.get("engine"), False, m["operator_specs"], m["avg_spatial"]),
                paths[idx],
            )
        for k in match_keys:
            if m.get(k) != m0.get(k):
                raise ValueError(f"shard metadata mismatch on '{k}' in {paths[idx]}: {m.get(k)} != {m0.get(k)}")
        if m.get("engine", "python") != m0.get("engine", "python"):
            raise ValueError(
                f"shard metadata mismatch on 'engine' in {paths[idx]}: "
                f"{m.get('engine', 'python')} != {m0.get('engine', 'python')}"
            )
        seeds.append(int(m["seed"]))
        sw = float(m.get("monitor_summary", {}).get("wall_seconds", 0.0))
        shard_walls.append(sw)
        all_chunks.extend(pl["chunk_results"])
    if len(set(seeds)) != len(seeds):
        raise ValueError(f"duplicate shard seeds detected: {seeds}")

    merged_mon = {
        "wall_seconds": max(shard_walls) if shard_walls else 0.0,
        "sum_shard_wall_seconds": round(sum(shard_walls), 4),
        "shard_count": len(paths),
    }
    res = aggregate_chunk_results(
        all_chunks,
        n=m0["n"], g=m0["g"], theta=m0["theta"], slices=m0["slices"],
        warmup=m0["warmup"], seed=seeds[0], step=m0["step"],
        method=m0["method"], backend=m0["backend"],
        engine=m0.get("engine", "python"),
        auto_tune_step=m0["auto_tune_step"], bridge_weight=m0["bridge_weight"],
        bridge_theta0=m0["bridge_theta0"], angular=m0["angular"],
        multipoles=m0["multipoles"], corr_steps_clean=m0["correlator_tau_steps"],
        measure_every=m0["measure_every"], n_anchors=m0["n_anchors"],
        min_buffer=m0["min_buffer"], pairs_per_meas=m0["pairs_per_meas"],
        monitor_summary=merged_mon, operator_specs=m0.get("operator_specs"),
        propagator=m0.get("propagator", "joint"), fss_lmax=m0.get("fss_lmax"),
    )
    res["shard_merge_info"] = {
        "shard_count": len(paths),
        "shard_seeds": seeds,
        "shard_wall_seconds": [round(w, 3) for w in shard_walls],
        "sum_shard_wall_seconds": round(sum(shard_walls), 3),
        "max_shard_wall_seconds": round(max(shard_walls), 3) if shard_walls else 0.0,
    }
    if "operator_plan_fingerprint" in m0:
        res.update(higher_order=bool(m0.get("higher_order")),
                   operator_plan_fingerprint=m0["operator_plan_fingerprint"])
    return res
