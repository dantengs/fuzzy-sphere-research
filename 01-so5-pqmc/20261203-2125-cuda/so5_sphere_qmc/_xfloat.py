"""Bit-exact extended-exponent float (mantissa, exp2) arithmetic and streaming orthogonal moments.

Represents real scalars as canonical pairs (m, e) representing m * 2**e with
m == 0.0 -> (0.0, 0), else 0.5 <= abs(m) < 1.0 and Python int / int64 e.
Using math.frexp / math.ldexp preserves full 53-bit IEEE-754 significand accuracy
without log/exp rounding loss while eliminating intermediate overflow and underflow
across extreme importance-weight and observable exponents.
"""

import math
import numpy as np


def xf_from_float(x):
    """Convert a finite float64 scalar to canonical (mantissa, exp2)."""
    xv = float(x)
    if not math.isfinite(xv):
        raise FloatingPointError(f"nonfinite value in extended-exponent conversion: {xv!r}")
    if xv == 0.0:
        return 0.0, 0
    m, e = math.frexp(xv)
    return float(m), int(e)


def xf_to_float(a):
    """Convert canonical (m, e) back to float64 (0.0 on underflow, +/-inf on overflow)."""
    m, e = float(a[0]), int(a[1])
    if m == 0.0:
        return 0.0
    if e > 1024:
        return math.copysign(math.inf, m)
    if e < -1075:
        return 0.0
    try:
        return math.ldexp(m, e)
    except OverflowError:
        return math.copysign(math.inf, m)


def xf_is_zero(a):
    return float(a[0]) == 0.0


def xf_abs(a):
    m, e = float(a[0]), int(a[1])
    return (0.0, 0) if m == 0.0 else (abs(m), e)


def xf_neg(a):
    m, e = float(a[0]), int(a[1])
    return (0.0, 0) if m == 0.0 else (-m, e)


def xf_add(a, b):
    m1, e1 = float(a[0]), int(a[1])
    m2, e2 = float(b[0]), int(b[1])
    if m1 == 0.0:
        return (0.0, 0) if m2 == 0.0 else (m2, e2)
    if m2 == 0.0:
        return m1, e1
    if e2 > e1:
        m1, e1, m2, e2 = m2, e2, m1, e1
    de = e2 - e1
    if de < -60:
        return m1, e1
    s = m1 + math.ldexp(m2, de)
    if s == 0.0:
        return 0.0, 0
    ms, es = math.frexp(s)
    return float(ms), int(e1 + es)


def xf_sub(a, b):
    return xf_add(a, (-float(b[0]), int(b[1])))


def xf_mul(a, b):
    m1, e1 = float(a[0]), int(a[1])
    m2, e2 = float(b[0]), int(b[1])
    if m1 == 0.0 or m2 == 0.0:
        return 0.0, 0
    m, de = math.frexp(m1 * m2)
    return float(m), int(e1 + e2 + de)


def xf_div(a, b):
    m1, e1 = float(a[0]), int(a[1])
    m2, e2 = float(b[0]), int(b[1])
    if m2 == 0.0:
        raise ZeroDivisionError("division by zero in extended-exponent float")
    if m1 == 0.0:
        return 0.0, 0
    m, de = math.frexp(m1 / m2)
    return float(m), int(e1 - e2 + de)


def xf_sqrt(a):
    m, e = float(a[0]), int(a[1])
    if m < 0.0:
        raise ValueError("sqrt of negative extended-exponent float")
    if m == 0.0:
        return 0.0, 0
    if e & 1:
        m *= 2.0
        e -= 1
    ms, es = math.frexp(math.sqrt(m))
    return float(ms), int((e // 2) + es)


def xf_hypot(a, b):
    m1, e1 = abs(float(a[0])), int(a[1])
    m2, e2 = abs(float(b[0])), int(b[1])
    if m1 == 0.0:
        return (m2, e2) if m2 > 0.0 else (0.0, 0)
    if m2 == 0.0:
        return m1, e1
    if e2 > e1:
        m1, e1, m2, e2 = m2, e2, m1, e1
    de = e2 - e1
    if de < -60:
        return m1, e1
    mh, eh = math.frexp(math.hypot(m1, math.ldexp(m2, de)))
    return float(mh), int(e1 + eh)


def xf_rel_close(a, b, rtol=1e-6):
    """Compare two nonnegative or signed (m, e) values with pure relative tolerance."""
    if xf_is_zero(a) and xf_is_zero(b):
        return True
    if xf_is_zero(a) or xf_is_zero(b):
        return False
    diff = xf_abs(xf_sub(a, b))
    if xf_is_zero(diff):
        return True
    aa, bb = xf_abs(a), xf_abs(b)
    scale = aa if (aa[1] > bb[1] or (aa[1] == bb[1] and aa[0] >= bb[0])) else bb
    ratio = xf_to_float(xf_div(diff, scale))
    return ratio <= rtol


def xf_le(a, b, rtol=0.0):
    """Check a <= b * (1 + rtol) for nonnegative (m, e) pairs."""
    if xf_is_zero(a):
        return float(b[0]) >= 0.0
    if xf_is_zero(b):
        return float(a[0]) <= 0.0
    rhs = xf_mul(b, xf_from_float(1.0 + rtol)) if rtol > 0.0 else b
    d = xf_sub(a, rhs)
    return float(d[0]) <= 0.0


def xf_is_canonical(m, e, *, nonneg=False, max_abs_exp=100000):
    """Verify (m, e) is a canonical finite extended-exponent representation."""
    if not isinstance(e, (int, np.integer)) or isinstance(e, (bool, np.bool_)):
        return False
    mv = float(m)
    ev = int(e)
    if not math.isfinite(mv) or abs(ev) > max_abs_exp:
        return False
    if mv == 0.0:
        return ev == 0
    if nonneg and mv < 0.0:
        return False
    am = abs(mv)
    return 0.5 <= am < 1.0


def xf_chain_weights(chain_weights_xf, chains):
    """Validate public extended-exponent weights before narrowing their exponents."""
    m, e = map(np.asarray, chain_weights_xf)
    if (m.shape != (chains,) or e.shape != (chains,) or e.dtype.kind not in "iu"
            or np.any(e > 100000) or np.any(e < -100000)):
        raise ValueError("chain_weights_xf requires integer exponents in range and shape (chains,)")
    m = np.asarray(m, dtype=float)
    if not np.all(((m == 0.0) & (e == 0)) | ((m >= 0.5) & (m < 1.0))):
        raise ValueError("chain_weights_xf requires canonical nonnegative weights")
    return m, e.astype(np.int64, copy=False)


def xf_signed_pairs(pair, shape, name):
    """Validate signed first moments before narrowing checkpoint or summary inputs."""
    m, e = map(np.asarray, pair)
    if (m.shape != shape or e.shape != shape or m.dtype.kind not in "fiu"
            or e.dtype.kind not in "iu"
            or not all(xf_is_canonical(a, b) for a, b in zip(m.flat, e.flat))):
        raise ValueError(f"{name} requires canonical pairs of shape {shape} with integer exponents")
    return m.astype(float, copy=False), e.astype(np.int64, copy=False)


def xf_dyadic_parts(m_arr, e_arr):
    """Represent a tensor of finite (mantissa, exponent) pairs on one binary lattice.

    Each result is an exact Python integer times 2**base_exp. Integer addition,
    multiplication, and subtraction on this lattice retain arbitrarily small
    terms until the final rounding, even after leading signed terms cancel.
    """
    m = np.asarray(m_arr, dtype=float)
    e = np.asarray(e_arr, dtype=np.int64)
    if not np.isfinite(m).all():
        raise FloatingPointError("nonfinite mantissa in extended-exponent reduction")
    nonzero = m != 0.0
    min_exp = int(np.min(e[nonzero])) if np.any(nonzero) else 0
    significands = np.ldexp(m, 53).astype(np.int64).astype(object)
    shifts = np.where(nonzero, e - min_exp, 0).astype(object)
    return np.left_shift(significands, shifts), min_exp - 53


def xf_from_dyadic(integer, base_exp):
    """Round integer * 2**base_exp to a canonical extended-exponent float."""
    i = int(integer)
    if not i:
        return 0.0, 0
    bits = i.bit_length()
    # Python integer division rounds the significand even when i exceeds float range.
    mantissa, adjustment = math.frexp(i / (1 << bits))
    return mantissa, int(base_exp) + bits + adjustment


def _chain_terms(m_arr, e_arr, lo):
    if lo is None:
        return xf_dyadic_parts(m_arr, e_arr)
    terms, base = xf_dyadic_parts(np.stack((m_arr, lo[0])), np.stack((e_arr, lo[1])))
    return terms[0] + terms[1], base


def xf_sum_1d(m_arr, e_arr, *, lo=None):
    terms, base = _chain_terms(m_arr, e_arr, lo)
    return xf_from_dyadic(sum(terms), base)


def xf_sum_vec(arr):
    """Sum a finite float64 array without intermediate overflow or cancellation loss."""
    return xf_sum_1d(*np.frexp(np.asarray(arr, dtype=float).ravel()))


def xf_norm_vec(arr):
    """Exact overflow/underflow-free Euclidean 2-norm of a 1D finite float64 array -> (m, e)."""
    x = np.asarray(arr, dtype=float).ravel()
    if x.size == 0:
        return 0.0, 0
    ax = np.abs(x)
    nz = ax > 0.0
    if not np.any(nz):
        return 0.0, 0
    xm, xe = np.frexp(ax[nz])
    e_max = int(np.max(xe))
    de = xe - e_max
    active = de >= -540
    scaled = np.ldexp(xm[active], de[active])
    norm_s = math.sqrt(float(np.sum(scaled * scaled)))
    if norm_s == 0.0:
        return 0.0, 0
    mn, en = math.frexp(norm_s)
    return float(mn), int(e_max + en)


def xf_sum_products(w, y, *, return_lo=False, initial=None):
    """Accumulate a dot product and optional prior (high, low) sum before rounding."""
    w = np.asarray(w, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    positive = w > 0.0
    wi, w_exp = xf_dyadic_parts(*np.frexp(w[positive]))
    yi, y_exp = xf_dyadic_parts(*np.frexp(y[positive]))
    total = (np.dot(wi, yi) if wi.size else 0, w_exp + y_exp)
    if initial is not None:
        high, low = initial
        total = _dyadic_add(total, _dyadic_add(_xf_dyadic(high), _xf_dyadic(low)))
    return _split_dyadic(*total) if return_lo else xf_from_dyadic(*total)


def xf_sum_and_loo_1d(m_arr, e_arr, *, lo=None):
    """Return the total and every leave-one-out sum in O(chains) operations."""
    terms, base = _chain_terms(m_arr, e_arr, lo)
    total = sum(terms)
    loo_m = np.empty(len(terms), dtype=float)
    loo_e = np.empty(len(terms), dtype=np.int64)
    for i, term in enumerate(terms):
        loo_m[i], loo_e[i] = xf_from_dyadic(total - term, base)
    return xf_from_dyadic(total, base), loo_m, loo_e


def xf_loo_sums_1d(m_arr, e_arr):
    return xf_sum_and_loo_1d(m_arr, e_arr)[1:]


def jackknife_mean_se(loo_vals):
    """Mean and delete-one jackknife SE along axis zero, in the original units."""
    vals = np.asarray(loo_vals, dtype=float)
    n = len(vals)
    mean = np.empty(vals.shape[1:], dtype=float)
    se = np.empty_like(mean)
    for idx in np.ndindex(mean.shape):
        col = vals[(slice(None),) + idx]
        if not np.isfinite(col).all():
            with np.errstate(invalid="ignore"):
                mean[idx] = np.mean(col)
            se[idx] = np.nan
            continue
        terms, base = xf_dyadic_parts(*np.frexp(col))
        total = sum(terms)
        n_xf = xf_from_float(n)
        mean[idx] = xf_to_float(xf_div(xf_from_dyadic(total, base), n_xf))
        # n * sum((v - mean)**2) as an exact integer; even a half-ulp
        # displacement from the mean contributes its full squared deviation.
        scatter = n * np.dot(terms, terms) - total * total
        norm = xf_sqrt(xf_from_dyadic((n - 1) * scatter, 2 * base))
        se[idx] = xf_to_float(xf_div(norm, n_xf))
    return mean, se


def xf_weighted_mean_and_loo(w_m, w_e, wy_m, wy_e, *, w_lo=None, wy_lo=None):
    """Compute exact pooled mean, chain means, LOO values, jackknife SE and bias from (W, WY) pairs.

    w_m, w_e: shape (chains,) nonnegative
    wy_m, wy_e: shape (chains, n_obs) signed
    w_lo, wy_lo: optional pairs holding the corresponding first-moment remainders
    Returns (values, means, loo_vals, jmean, se, jk_bias, w_tot_xf, loo_w_m, loo_w_e).
    """
    chains = len(w_m)
    n_obs = wy_m.shape[1]
    w_tot, loo_w_m, loo_w_e = xf_sum_and_loo_1d(w_m, w_e, lo=w_lo)
    if float(w_tot[0]) <= 0.0:
        raise FloatingPointError("nonpositive or nonfinite total importance weight")

    if np.any(loo_w_m <= 0.0):
        raise FloatingPointError("degenerate leave-one-chain importance weights")

    values = np.empty(n_obs, dtype=float)
    means = np.full((chains, n_obs), np.nan, dtype=float)
    loo_vals = np.empty((chains, n_obs), dtype=float)

    for k in range(n_obs):
        low = (wy_lo[0][:, k], wy_lo[1][:, k]) if wy_lo is not None else None
        wy_tot, loo_wy_m, loo_wy_e = xf_sum_and_loo_1d(wy_m[:, k], wy_e[:, k], lo=low)
        for c in range(chains):
            if float(w_m[c]) > 0.0:
                means[c, k] = xf_to_float(xf_div((float(wy_m[c, k]), int(wy_e[c, k])), (float(w_m[c]), int(w_e[c]))))
        val_xf = xf_div(wy_tot, w_tot)
        values[k] = xf_to_float(val_xf)
        for c in range(chains):
            loo_vals[c, k] = xf_to_float(
                xf_div((float(loo_wy_m[c]), int(loo_wy_e[c])), (float(loo_w_m[c]), int(loo_w_e[c])))
            )

    jmean, se = jackknife_mean_se(loo_vals)
    jk_bias = (chains - 1.0) * (jmean - values)
    return values, means, loo_vals, jmean, se, jk_bias, w_tot, loo_w_m, loo_w_e


def _xf_dyadic(pair):
    """Exact integer and binary exponent for one canonical XF pair."""
    return int(math.ldexp(float(pair[0]), 53)), int(pair[1]) - 53


def _dyadic_add(a, b):
    if not a[0]:
        return b
    if not b[0]:
        return a
    base = min(a[1], b[1])
    return (a[0] << (a[1] - base)) + (b[0] << (b[1] - base)), base


def _split_dyadic(integer, base_exp):
    """Store the rounded sum and its separately rounded signed remainder."""
    high = xf_from_dyadic(integer, base_exp)
    high_int, high_exp = _xf_dyadic(high)
    remainder = _dyadic_add((integer, base_exp), (-high_int, high_exp))
    return high, xf_from_dyadic(*remainder)


def _first_moment(st, key):
    return _dyadic_add(_xf_dyadic(st[key]), _xf_dyadic(st.get(key + "_lo", (0.0, 0))))


def _merge_first_moment(a, b, key):
    first, second = _first_moment(a, key), _first_moment(b, key)
    high, low = _split_dyadic(*_dyadic_add(first, second))
    # n_a*n_b times the difference of batch means. Cross-multiplication
    # keeps a half-ulp offset intact until the means have been subtracted.
    delta = _dyadic_add((first[0] * int(b["n"]), first[1]),
                        (-second[0] * int(a["n"]), second[1]))
    return high, low, delta


def _centered_sum(x, w, mean):
    m, e = _xf_dyadic(mean)
    return _dyadic_add(x, (-w[0] * m, w[1] + e))


def batch_chain_moments(w_1d, y_1d):
    """Compute exact extended-exponent orthogonal OLS sufficient statistics for one chain batch.

    Returns dict with keys:
      n (int), W, W_lo, WY, WY_lo, sU2, sQ, beta, sE2 (each an (m, e) tuple)
    where x_t = w_t * y_t = xbar + beta * (w_t - wbar) + eps_t with eps_t orthogonal to (w_t - wbar).
    """
    w = np.asarray(w_1d, dtype=float).ravel()
    y = np.asarray(y_1d, dtype=float).ravel()
    n = int(len(w))
    pos = w > 0.0
    if not np.any(pos):
        z = (0.0, 0)
        return {"n": n, "W": z, "W_lo": z, "WY": z, "WY_lo": z,
                "sU2": z, "sQ": z, "beta": z, "sE2": z}

    wi, w_exp = xf_dyadic_parts(*np.frexp(w))
    yi, y_exp = xf_dyadic_parts(*np.frexp(np.where(pos, y, 0.0)))
    xi = wi * yi
    x_exp = w_exp + y_exp
    sw, sx = sum(wi), sum(xi)
    sw2 = np.dot(wi, wi)
    W, W_lo = _split_dyadic(sw, w_exp)
    WY, WY_lo = _split_dyadic(sx, x_exp)
    sU2 = xf_sqrt(xf_from_dyadic(sw2, 2 * w_exp))

    # n times the centered sums of squares/cross-products. The integer
    # lattice permits exact centering before taking norms, including when
    # differences exceed the float range or the absolute mean rounds away.
    ww = n * sw2 - sw * sw
    xx = n * np.dot(xi, xi) - sx * sx
    n_xf = xf_from_float(n)
    sQ = xf_sqrt(xf_div(xf_from_dyadic(ww, 2 * w_exp), n_xf))
    if ww:
        wx = n * np.dot(wi, xi) - sw * sx
        beta = xf_div(xf_from_dyadic(wx, y_exp), xf_from_dyadic(ww, 0))
        # Regression residual scatter after projection orthogonal to w.
        residual = xf_div(xf_from_dyadic(xx * ww - wx * wx, 2 * x_exp),
                          xf_from_dyadic(n * ww, 0))
    else:
        beta = xf_div(WY, W)
        residual = xf_div(xf_from_dyadic(xx, 2 * x_exp), n_xf)
    sE2 = xf_sqrt(residual)
    return {"n": n, "W": W, "W_lo": W_lo, "WY": WY, "WY_lo": WY_lo,
            "sU2": sU2, "sQ": sQ, "beta": beta, "sE2": sE2}


def combine_chain_moments(a, b):
    """Exact non-negative orthogonal combine of two disjoint batches a and b on the same chain."""
    n_a, n_b = int(a["n"]), int(b["n"])
    if n_a == 0:
        return dict(b)
    if n_b == 0:
        return dict(a)
    n = n_a + n_b
    W, W_lo, delta_w = _merge_first_moment(a, b, "W")
    WY, WY_lo, delta_x = _merge_first_moment(a, b, "WY")
    sU2 = xf_hypot(a["sU2"], b["sU2"])

    n_a_xf = xf_from_float(n_a)
    n_b_xf = xf_from_float(n_b)
    n_xf = xf_from_float(n)
    fac_sq = xf_div(xf_mul(n_a_xf, n_b_xf), n_xf)
    fac = xf_sqrt(fac_sq)

    cross_count = xf_from_float(n_a * n_b)
    dwb = xf_div(xf_from_dyadic(*delta_w), cross_count)
    dxb = xf_div(xf_from_dyadic(*delta_x), cross_count)
    sQ = xf_hypot(xf_hypot(a["sQ"], b["sQ"]), xf_mul(fac, dwb))

    if xf_is_zero(sQ):
        beta = xf_div(WY, W) if not xf_is_zero(W) else (0.0, 0)
        sE2 = xf_hypot(xf_hypot(a["sE2"], b["sE2"]), xf_mul(fac, dxb))
        return {"n": n, "W": W, "W_lo": W_lo, "WY": WY, "WY_lo": WY_lo,
                "sU2": sU2, "sQ": sQ, "beta": beta, "sE2": sE2}

    q_a = xf_mul(a["sQ"], a["sQ"])
    q_b = xf_mul(b["sQ"], b["sQ"])
    t1 = xf_mul(a["beta"], q_a)
    t2 = xf_mul(b["beta"], q_b)
    t3 = xf_mul(fac_sq, xf_mul(dxb, dwb))
    sxu = xf_sum_1d(*zip(t1, t2, t3))
    between_q = xf_mul(fac_sq, xf_mul(dwb, dwb))
    q = xf_sum_1d(*zip(q_a, q_b, between_q))
    beta = xf_div(sxu, q)

    sE2 = xf_hypot(a["sE2"], b["sE2"])
    if not xf_is_zero(a["sQ"]):
        sE2 = xf_hypot(sE2, xf_mul(xf_sub(a["beta"], beta), a["sQ"]))
    if not xf_is_zero(b["sQ"]):
        sE2 = xf_hypot(sE2, xf_mul(xf_sub(b["beta"], beta), b["sQ"]))
    rem = xf_div(xf_from_dyadic(*_centered_sum(delta_x, delta_w, beta)), cross_count)
    if not xf_is_zero(rem):
        sE2 = xf_hypot(sE2, xf_mul(fac, rem))

    return {"n": n, "W": W, "W_lo": W_lo, "WY": WY, "WY_lo": WY_lo,
            "sU2": sU2, "sQ": sQ, "beta": beta, "sE2": sE2}


def xf_centered_first_moment(st, mean):
    """Compute WY - mean * W using both first-moment remainders."""
    return xf_from_dyadic(*_centered_sum(_first_moment(st, "WY"), _first_moment(st, "W"), mean))


def chain_resid_norms(st, mu_pool_xf):
    """Return exact (total_resid_norm_xf, within_resid_norm_xf) as sums of non-negative squares.

    within^2 = sum_t (w_t (y_t - mu_pool) - mean_t)^2 = sE2^2 + (beta - mu_pool)^2 * sQ^2
    total^2  = sum_t w_t^2 (y_t - mu_pool)^2          = within^2 + (WY - mu_pool * W)^2 / n
    """
    n = int(st["n"])
    if n <= 0:
        return (0.0, 0), (0.0, 0)
    within = st["sE2"]
    if not xf_is_zero(st["sQ"]):
        within = xf_hypot(within, xf_mul(xf_sub(st["beta"], mu_pool_xf), st["sQ"]))
    shift = xf_centered_first_moment(st, mu_pool_xf)
    if not xf_is_zero(shift):
        total = xf_hypot(within, xf_div(shift, xf_sqrt(xf_from_float(n))))
    else:
        total = within
    return total, within
