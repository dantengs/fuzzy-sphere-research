"""Blind 0+ Poisson projector. CLI run creates a fresh private directory."""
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

H, V0, V1 = 3.160, 9.5, 2.0
BETA = np.array([0.4, 0.8, 1.2])
GROUPS, PER_GROUP, SEED = 32, 16, 0xC6F24D17
COLUMNS = ["G00", "G01", "G11", "K00", "K01", "K11", "E0", "E1", "gap"]


def rate(n, h, v0):
    # 0 <= H + Nh <= 2Nh + v0 floor(n^2/4), hence 1/2 <= R <= 1.
    q = 4*(n*h + (v0/2)*(n*n//4))
    return q, q-n*h


def generate(n, q):
    seeds = np.empty((len(BETA), GROUPS, 4), dtype=np.int64)
    labels = np.empty((len(BETA), GROUPS, PER_GROUP), dtype=np.int64)
    orders = np.empty(labels.shape+(2,), dtype=np.int64)
    for b, beta in enumerate(BETA):
        for r in range(GROUPS):
            seed = [SEED, n, b, r]
            seeds[b, r] = seed
            rng = np.random.Generator(np.random.PCG64(seed))
            orders[b, r] = rng.poisson(beta*q/2, size=(PER_GROUP, 2))
            labels[b, r] = rng.integers(2, size=PER_GROUP, dtype=np.int64)
    return seeds, orders, labels


def kernel():
    fn = ct.CDLL(str(Path(__file__).with_name("even.so").resolve())).even_batch
    i64 = np.ctypeslib.ndpointer(np.int64, flags=("C_CONTIGUOUS", "ALIGNED"))
    f64 = np.ctypeslib.ndpointer(np.float64, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE"))
    fn.argtypes = [ct.c_int] + [ct.c_double]*5 + [ct.c_int64, i64, i64, f64, f64]
    fn.restype = ct.c_int
    return fn


def measure(fn, n, h, v0, v1, q, shift, orders, labels):
    if orders.shape != labels.shape+(2,) or not 2 <= n <= (2**31-1)//2:
        raise ValueError("invalid dimensions")
    g = np.full(labels.shape+(2, 2), np.nan)
    k = np.full_like(g, np.nan)
    start = time.perf_counter()
    rc = fn(n, h, v0, v1, q, shift, labels.size, orders, labels, g, k)
    seconds = time.perf_counter()-start
    if rc or not np.isfinite(g).all() or not np.isfinite(k).all():
        raise ArithmeticError("moment kernel failed")
    return g, k, seconds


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


def summarize(beta, restore, g, k):
    gm, km = mean(g), mean(k)
    cond, estimate = solve(gm, km)
    loo = []
    for r in range(GROUPS):
        keep = np.arange(GROUPS) != r
        loo.append(solve(mean(g[keep]), mean(k[keep]))[1])
    result = dict(beta=float(beta), restore=float(restore), condition=cond,
                  G_abs=(gm*restore).tolist(), K_abs=(km*restore).tolist(),
                  estimate=estimate, leave_one=loo, se=None, bias=None,
                  covariance=None, status="failed")
    if estimate is not None and all(row is not None for row in loo):
        avg = np.mean(loo, axis=0)
        delta = np.asarray(loo)-avg
        cov = ((GROUPS-1)/GROUPS)*(delta.T@delta)
        result.update(covariance=cov.tolist(), se=np.sqrt(cov.diagonal()).tolist(),
                      bias=((GROUPS-1)*(avg-estimate)).tolist(), status="ok")
    return result


def run(n, out):
    if not out.is_absolute() or not 2 <= n <= (2**31-1)//2:
        raise ValueError("expected absolute fresh output path and N >= 2")
    out.mkdir(mode=0o700)
    fn = kernel()
    start = time.perf_counter()
    q, shift = rate(n, H, V0)
    restore = np.exp(BETA*(n*H))
    seeds, orders, labels = generate(n, q)
    inputs = dict(N=np.int64(n), h=H, v0=V0, v1=V1, beta=BETA, q=q, shift=shift,
                  seeds=seeds, restore=restore, orders=orders, labels=labels)
    # Preserve the realized draws even on abnormal termination of the kernel.
    pending = out/"draws.npz"
    with pending.open("xb") as f:
        np.savez(f, **inputs)
    g, k, seconds = measure(fn, n, H, V0, V1, q, shift, orders, labels)
    with (out/"raw.npz").open("xb") as f:
        np.savez(f, **inputs, G=g, K=k)
    pending.unlink()
    levels = [summarize(*row) for row in zip(BETA, restore, g, k)]
    report = dict(method="even-poisson-v1", N=n, h=H, v0=V0, v1=V1, q=q,
                  shift=shift, groups=GROUPS, per_group=PER_GROUP,
                  seed=SEED, rng="PCG64", columns=COLUMNS, levels=levels,
                  kernel_seconds=seconds, initialized_seconds=time.perf_counter()-start)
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
        check(kernel(), measure, rate, solve)
    else:
        run(args.n, args.out)
