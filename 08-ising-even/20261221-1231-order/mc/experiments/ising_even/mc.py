"""Blind 0+ projector with stratified sampling from four Poisson laws."""
import argparse
import ctypes as ct
from decimal import Decimal, localcontext
import json
import math
import os
from pathlib import Path
import time
import warnings

import numpy as np
from scipy.linalg import eigh
from scipy.special import pdtr, pdtrc

import jack

H, V0, V1 = 3.160, 9.5, 2.0
BETA = np.array([0.4, 0.8, 1.2])
GROUPS, PER_GROUP, SEED = 32, 16, 0xA4C35F29
MIXTURE_COEFF = np.array([3, 3, 1, 1])/8
COLUMNS = ["G00", "G01", "G11", "K00", "K01", "K11", "E0", "E1", "gap"]


def rate(n, h, v0):
    # 0 <= H + Nh <= 2Nh + v0 floor(n^2/4), hence 1/2 <= R <= 1.
    q = 4*(n*h + (v0/2)*(n*n//4))
    return q, q-n*h


def mixture_rates(beta, q, offset):
    """Flank the two central rates by 1.5 Poisson standard deviations."""
    if not 0 < offset < q or not beta > 0:
        raise ValueError("invalid proposal")
    mu, nu = beta*q, beta*(q-offset)
    return np.array([mu, nu, mu+1.5*math.sqrt(mu), max(nu-1.5*math.sqrt(nu), nu/2)])


def proposal(beta, q, offset, u):
    """Invert the mixture and reweight to Poisson(beta*q) on all orders."""
    if not np.all((u > 0) & (u < 1)):
        raise ValueError("invalid quantiles")
    rates = mixture_rates(beta, q, offset)

    def reached(m):
        cdf = (pdtr(m[..., None], rates)*MIXTURE_COEFF).sum(axis=-1)
        tail = (pdtrc(m[..., None], rates)*MIXTURE_COEFF).sum(axis=-1)
        return np.where(u <= 0.5, cdf >= u, tail <= 1-u)

    upper = math.ceil(beta*q)
    while not reached(np.asarray(upper)).all():
        upper *= 2
    lo = np.full(u.shape, -1, dtype=np.int64)
    hi = np.full_like(lo, upper)
    while (hi-lo).max() > 1:
        mid = np.maximum((hi+lo)//2, 0)
        right = reached(mid)
        hi = np.where(right, mid, hi)
        lo = np.where(right, lo, mid)
    # A transfer mode r in [1/2, 1] contributes at rate beta*q*r.
    # The left flank limits rare low-order contributions when beta*q*r
    # is below the two central rates. The nominal component bounds p/Q.
    ratios = np.exp((rates[0]-rates)+hi[..., None]*np.log(rates/rates[0]))
    weights = 1/(ratios*MIXTURE_COEFF).sum(axis=-1)
    return hi, weights


def generate(n, q):
    seeds = np.empty((len(BETA), GROUPS, 4), dtype=np.int64)
    u = np.empty((len(BETA), GROUPS, PER_GROUP))
    orders = np.empty(u.shape+(2,), dtype=np.int64)
    weights = np.empty_like(u)
    # Offset on the two-flip scale, fixed without fitting to a sampled spectrum.
    offset = 4*H+(2*n-3)*V1/2
    for b, beta in enumerate(BETA):
        for r in range(GROUPS):
            seed = [SEED, n, b, r]
            seeds[b, r] = seed
            rng = np.random.Generator(np.random.PCG64(seed))
            # Independent group, one randomized point within each stratum.
            d = rng.integers(0, 2**48, size=PER_GROUP, dtype=np.int64)
            u[b, r] = (np.arange(PER_GROUP)+(d+0.5)*2**-48)/PER_GROUP
        m, weights[b] = proposal(beta, q, offset, u[b])
        orders[b, ..., 0], orders[b, ..., 1] = m//2, m-m//2
    rates = np.stack([mixture_rates(beta, q, offset) for beta in BETA])
    return seeds, orders, u, weights, rates


def kernel():
    fn = ct.CDLL(str(Path(__file__).with_name("even.so").resolve())).even_batch
    i64 = np.ctypeslib.ndpointer(np.int64, flags=("C_CONTIGUOUS", "ALIGNED"))
    f64 = np.ctypeslib.ndpointer(np.float64, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE"))
    fn.argtypes = ([ct.c_int]+[ct.c_double]*5+[ct.c_int64]*2+[i64]*2+[f64]*6)
    fn.restype = ct.c_int
    return fn


def measure(fn, n, h, v0, v1, q, shift, orders, anchor):
    # C order [time, group, stratum, half] -> [time, group, stratum, row, col].
    if (orders.ndim != 4 or orders.shape[-1] != 2 or orders.size == 0
            or anchor.shape != orders.shape[:1] or not 2 <= n <= (2**31-1)//2):
        raise ValueError("invalid dimensions")
    bases = np.full((anchor.size, 2, 2), np.nan)
    matrices = [np.full(orders.shape+(2,), np.nan) for _ in range(4)]
    times = np.full(2, np.nan)
    start = time.perf_counter()
    rc = fn(n, h, v0, v1, q, shift, anchor.size, orders.size//(2*anchor.size),
            orders, anchor, bases, *matrices, times)
    seconds = time.perf_counter()-start
    if rc or not all(np.isfinite(x).all() for x in [bases, *matrices, times]):
        raise ArithmeticError("moment kernel failed")
    timing = dict(kernel_seconds=seconds, cache_seconds=float(times[0]),
                  preconditioner_seconds=float(times[1]))
    return bases, matrices, timing


def verify_roots(g, k, energy):
    """Independent determinant polynomial on the represented means."""
    with localcontext() as ctx:
        ctx.prec = 60
        a, b, c = (Decimal.from_float(float(x)) for x in g[np.triu_indices(2)])
        u, v, w = (Decimal.from_float(float(x)) for x in k[np.triu_indices(2)])
        d, f, t = a*c-b*b, u*w-v*v, a*w+c*u-2*b*v
        s = (t*t-4*d*f).sqrt()
        reference = np.array([float((t-s)/(2*d)), float((t+s)/(2*d))])
        if np.any(np.abs(reference-energy) > 1e-6*np.maximum(1, np.abs(energy))):
            raise ArithmeticError("root verification failed")


def solve(g, k):
    if not np.array_equal(g, g.T) or not np.array_equal(k, k.T):
        raise ArithmeticError("asymmetric moments")
    s = np.linalg.eigvalsh(g)
    if s[0] <= 0:
        return None, None
    condition = float(s[1]/s[0])
    if condition > 1e9:
        return condition, None
    try:
        e, v = eigh(k, g, driver="gvd")
        norm = np.linalg.norm
        for ei, vi in zip(e, v.T):
            residual = norm(k@vi-ei*(g@vi))
            scale = (norm(k, 2)+abs(ei)*norm(g, 2))*norm(vi)
            if residual > 1e-11*scale:
                raise ArithmeticError("backward error failed")
        verify_roots(g, k, e)
        tri = np.triu_indices(2)
        estimate = np.r_[g[tri]/np.trace(g), k[tri]/np.trace(g), e, e[1]-e[0]]
        if not np.isfinite(estimate).all():
            raise ArithmeticError("invalid estimate")
        return condition, estimate.tolist()
    except (np.linalg.LinAlgError, ArithmeticError):
        return condition, None


def mean(x):
    rows = x.reshape(-1, 4)
    return np.array([math.fsum(col)/len(rows) for col in rows.T]).reshape(2, 2)


def debias(full, deleted):
    """Delete-group jackknife. Each group contains all 16 strata."""
    delta = np.asarray(deleted)-np.asarray(full)
    bias = np.array([math.fsum(col) for col in delta.T])*((len(delta)-1)/len(delta))
    return np.asarray(full)-bias, bias


def summarize(beta, restore, g, k, gb, kb):
    """Python reference for the synthetic C++ cross-check only."""
    count = len(g)
    conditions, raw_conditions = [], []

    def evaluate(omit):
        keep = np.ones(count, dtype=bool)
        keep[list(omit)] = False
        raw_cond, raw = solve(mean(g[keep]), mean(k[keep]))
        cond, balanced = solve(mean(gb[keep]), mean(kb[keep]))
        raw_conditions.append(raw_cond)
        conditions.append(cond)
        if raw is None or balanced is None:
            return None
        return raw[:6]+balanced[6:]

    gm, km = mean(g), mean(k)
    estimate = evaluate(())
    loo = [evaluate((i,)) for i in range(count)]
    pairs = {(i, j): evaluate((i, j)) for i in range(count) for j in range(i+1, count)}
    result = dict(beta=float(beta), restore=float(restore), condition=conditions[0],
                  raw_condition=raw_conditions[0],
                  max_condition=None if None in conditions else max(conditions),
                  max_raw_condition=None if None in raw_conditions else max(raw_conditions),
                  G_abs=(gm*restore).tolist(), K_abs=(km*restore).tolist(),
                  estimate=estimate, leave_one=loo, se=None, bias=None,
                  corrected=None, corrected_leave_one=None, covariance=None, status="failed")
    if estimate is None or None in loo or None in pairs.values():
        return result
    corrected, bias = debias(estimate, loo)
    # The outer variance must include variation of the bias correction itself.
    nested = []
    for i in range(count):
        deleted = [pairs[min(i, j), max(i, j)] for j in range(count) if j != i]
        nested.append(debias(loo[i], deleted)[0])
    nested = np.asarray(nested)
    delta = nested-np.mean(nested, axis=0)
    cov = ((count-1)/count)*(delta.T@delta)
    result.update(covariance=cov.tolist(), se=np.sqrt(cov.diagonal()).tolist(),
                  corrected=corrected.tolist(), corrected_leave_one=nested.tolist(),
                  bias=bias.tolist(), status="ok")
    return result


def run(n, out):
    if not out.is_absolute() or not 2 <= n <= (2**31-1)//2:
        raise ValueError("expected absolute fresh output path and N >= 2")
    out.mkdir(mode=0o700)
    fn = kernel()
    start = time.perf_counter()
    q, shift = rate(n, H, V0)
    restore = np.exp(BETA*(n*H))
    anchor = np.floor(BETA*q/2+0.5).astype(np.int64)
    seeds, orders, u, weights, rates = generate(n, q)
    inputs = dict(N=np.int64(n), h=H, v0=V0, v1=V1, beta=BETA, q=q, shift=shift,
                  seeds=seeds, restore=restore, orders=orders, u=u,
                  weights=weights, anchor=anchor, mixture_rates=rates,
                  mixture_coeff=MIXTURE_COEFF)
    # Preserve the realized draws even on abnormal termination of the kernel.
    pending = out/"draws.npz"
    with pending.open("xb") as f:
        np.savez(f, **inputs)
    bases, matrices, timing = measure(fn, n, H, V0, V1, q, shift, orders, anchor)
    g, k, gb, kb = (x*weights[..., None, None] for x in matrices)
    with (out/"raw.npz").open("xb") as f:
        np.savez(f, **inputs, B=bases, G=g, K=k, GB=gb, KB=kb)
    pending.unlink()
    jack_start = time.perf_counter()
    levels = [jack.summarize(*row) for row in zip(BETA, restore, g, k, gb, kb)]
    jack_seconds = time.perf_counter()-jack_start
    report = dict(method="even-order-v3", N=n, h=H, v0=V0, v1=V1, q=q,
                  shift=shift, groups=GROUPS, per_group=PER_GROUP,
                  seed=SEED, rng="PCG64", columns=COLUMNS, levels=levels,
                  **timing, jackknife_seconds=jack_seconds,
                  initialized_seconds=time.perf_counter()-start)
    with (out/"summary.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, allow_nan=False, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    os.umask(0o077)
    warnings.simplefilter("error")
    np.seterr(all="raise")
    parser = argparse.ArgumentParser()
    mode = parser.add_subparsers(dest="mode", required=True)
    mode.add_parser("test")
    task = mode.add_parser("run")
    task.add_argument("--n", type=int, required=True)
    task.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.mode == "test":
        from checks import check
        jack.check(summarize)
        check(kernel(), measure, rate, solve, proposal, jack.summarize)
    else:
        run(args.n, args.out)
