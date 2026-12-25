"""Independent v3 review. External locks and N=6 pass before N=7 required.

order.py test N
order.py compare N MC_DIR ED_DIR NEW_DIR

Retain v2 reference, moment replay, numerical tolerances, full gates,
report and fail-closed publication. Only the order law and MC schema change.
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

import balanced as v2
from compare import BETA, COLS, GROUPS, H, KEEP, V0, V1, check, require


SEED = 0xA4C35F29
COEFF = np.array([3., 3., 1., 1.])/8
LD = np.longdouble


def rates(beta, q, tilt):
    mu, nu = beta*q, beta*(q-tilt)
    return np.array([mu, nu, mu+1.5*math.sqrt(mu), max(nu/2, nu-1.5*math.sqrt(nu))])


def masses(r):
    """Long-double PMF recurrence, independent of production CDF and log ratios."""
    r = np.asarray(r, dtype=LD)
    pmf = np.empty((1024, len(r)), dtype=LD)
    pmf[0] = np.exp(-r)
    pmf[1:] = r/np.arange(1, len(pmf), dtype=LD)[:, None]
    np.cumprod(pmf, out=pmf, axis=0)
    # Geometric remainder below the finest accessible grid interval.
    require((r < len(pmf)).all() and (pmf[-1]*r/(len(pmf)-r) < 1e-40).all())
    check(pmf.sum(axis=0), np.ones(len(r)), 2e-15)
    return pmf


def verify_draws(seed, pmf, u, orders, weights):
    bits = np.random.PCG64(seed).random_raw(KEEP) >> 16
    check(u, (np.arange(KEEP)+(bits.astype(float)+.5)/2**48)/KEEP, 0)
    require(((orders >= 0) & (orders < len(pmf))).all())
    m = orders.sum(axis=1)
    require((m < len(pmf)).all())
    check(orders[:, 0], m//2, 0)
    mix = pmf@COEFF
    cdf = np.r_[LD(0), np.cumsum(mix)]
    survival = np.r_[np.cumsum(mix[::-1])[::-1], LD(0)]
    require(np.where(u <= .5, (cdf[m] < u) & (u <= cdf[m+1]),
                     (survival[m] > 1-u) & (1-u >= survival[m+1])).all())
    check(weights, pmf[m, 0]/mix[m], 2e-13)


def audit_v3(mc, ham, trial, q, shift, anchor, b, orders, w, x):
    require(min(mc['cache_seconds'], mc['preconditioner_seconds']) >= 0 and
            mc['cache_seconds']+mc['preconditioner_seconds'] <= mc['kernel_seconds'])
    for i in range(len(BETA)):
        v2.audit_moments(ham, trial, q, shift, anchor[i], b[i], orders[i], w[i], x[i])


def raw(n, path, ham, trial, *, method='even-order-v3', master=SEED, audit=audit_v3):
    q = 4*(n*H+V0/2*(n*n//4))
    shift = q-n*H
    tilt = 4*H+(2*n-3)*V1/2
    restore = np.exp(BETA*(n*H))
    laws = np.stack([rates(b, q, tilt) for b in BETA])
    mc = json.loads((path/'summary.json').read_text())
    require(mc['method'] == method and mc['rng'] == 'PCG64'
            and mc['columns'] == COLS[:9] and len(mc['levels']) == len(BETA))
    kernel, jack = mc['kernel_seconds'], mc['jackknife_seconds']
    require(min(kernel, jack) > 0 and kernel+jack <= mc['initialized_seconds'] < math.inf)
    check([mc[k] for k in ('groups', 'per_group', 'seed')], [GROUPS, KEEP, master], 0)
    s = (len(BETA), GROUPS, KEEP)
    with np.load(path/'raw.npz', allow_pickle=False) as d:
        for k, val in dict(N=n, h=H, v0=V0, v1=V1, q=q, shift=shift).items():
            check([mc[k], d[k].item()], [val, val], 0)
        def read(k, shape, dtype=float):
            a = d[k]
            require(a.shape == shape and a.dtype == dtype and np.isfinite(a).all())
            return a
        check(read('beta', s[:1]), BETA, 0)
        check(read('restore', s[:1]), restore)
        check(read('mixture_coeff', COEFF.shape), COEFF, 0)
        check(read('mixture_rates', laws.shape), laws, 0)
        seeds = read('seeds', s[:2]+(4,), np.int64)
        orders = read('orders', s+(2,), np.int64)
        anchor = read('anchor', s[:1], np.int64)
        check(anchor, np.floor(BETA*q/2+.5), 0)
        b = read('B', s[:1]+(2, 2))
        u, w = read('u', s), read('weights', s)
        x = np.stack([read(k, s+(2, 2)) for k in ('G', 'K', 'GB', 'KB')], axis=3)
    check(x, x.swapaxes(-2, -1), 0)
    for i, law in enumerate(laws):
        pmf = masses(law)
        for j in range(GROUPS):
            seed = [master, n, i, j]
            check(seeds[i, j], seed, 0)
            verify_draws(seed, pmf, u[i, j], orders[i, j], w[i, j])
    audit(mc, ham, trial, q, shift, anchor, b, orders, w, x)
    x = x.astype(LD).mean(axis=2)
    x[:, :, :2] *= restore[:, None, None, None, None]
    return mc, x, b, restore, laws


def compare(n, mc_dir, ed_dir, *, method='even-order-v3', master=SEED, audit=audit_v3):
    ham, trial = v2.fock(n, H, V0, V1)
    mc, x, transform, restore, laws = raw(n, mc_dir, ham, trial, method=method, master=master, audit=audit)
    ed = json.loads((ed_dir/'reference.json').read_text())
    target, w, ref = v2.reference(n, ed, ham, trial, transform, restore)
    levels = [v2.level(i, x[i], mc['levels'][i], ref[i], restore[i]) for i in range(len(BETA))]
    report = v2.decide(n, levels, ed, target, w, ref)
    report.update(method=mc['method'], seed=master, mixture_coeff=COEFF, mixture_rates=laws)
    return report


def check_transfer(pmf, law):
    """Two damped modes, a rotated trial, and analytic G01,K01 influences.

    Scale the second mode so that its integrated weight is one. The raw
    components at order m are then proportional to p_mu and p_kappa.
    Include both the numerator and trace fluctuations in each variance.
    """
    energy = law[0]-law[-1]
    rotate = np.array([[3, 4], [-4, 3]], dtype=LD)/5
    target = rotate.T@np.diag([LD(0), energy])@rotate
    check(law, [64., 56., 76., 56.-1.5*math.sqrt(56.)], 0)
    def variance(mix):
        cdf = np.r_[LD(0), np.cumsum(mix)]
        left = np.arange(KEEP, dtype=LD)[:, None]/KEEP
        prob = KEEP*np.maximum(0, np.minimum(left+1/KEEP, cdf[1:])-np.maximum(left, cdf[:-1]))
        check(prob.sum(axis=1), np.ones(KEEP))
        modes = pmf[:, [0, -1]]/mix[:, None]
        g = rotate.T@(modes[..., None]*rotate)
        k = rotate.T@((modes*[0, energy])[..., None]*rotate)
        check(np.einsum('sm,mij->ij', prob, g)/KEEP, np.eye(2))
        check(np.einsum('sm,mij->ij', prob, k)/KEEP, target)
        t = g.trace(axis1=1, axis2=2)
        z = np.column_stack([g[:, 0, 1], k[:, 0, 1]-target[0, 1]*t/2])/2
        centered = z-(prob@z)[:, None, :]
        return (prob[..., None]*centered**2).sum(axis=1)/(KEEP**2*GROUPS)
    old = variance(pmf[:, :2].mean(axis=1))
    new = variance(pmf@COEFF)
    require((old[0] > old.sum(axis=0)/2).all())
    require(((new.sum(axis=0) > 0) & (new.sum(axis=0) < old.sum(axis=0))).all())


def test(n):
    v2.test(n)
    law = rates(1., 64., 8.)
    pmf = masses(law)
    check_transfer(pmf, law)
    seed = [1234, n, 2, 8]
    rng = np.random.Generator(np.random.PCG64(seed))
    u = (np.arange(KEEP)+(rng.integers(2**48, size=KEEP)+.5)*2**-48)/KEEP
    mix = pmf@COEFF
    m = np.searchsorted(np.cumsum(mix), u)
    o = np.column_stack([m//2, (m+1)//2])
    w = pmf[m, 0]/mix[m]
    verify_draws(seed, pmf, u, o, w)
    for args in ((u, o, w*1.01), (u, o+1, w), (u, o+[1, -1], w), (u[::-1], o, w)):
        try:
            verify_draws(seed, pmf, *args)
        except ValueError:
            continue
        raise AssertionError('invalid synthetic draw accepted')
    # Deliberate discrepancy in every column. Neither basis can mask errors.
    y = np.ones(len(v2.NAMES))
    stat = dict(estimate=y, bias=y*0, se=y*0)
    verdict = v2.assess(stat, [stat, dict(stat, estimate=y*0)], y*0)
    for kind in ('FINITE_MISMATCH_', 'HALF_MISMATCH_'):
        require(all(kind+name in verdict['issues'] for name in v2.NAMES))


if __name__ == '__main__':
    os.umask(0o077)
    np.seterr(divide='raise', invalid='raise', over='raise')
    require(np.finfo(LD).nmant >= 63 and len(sys.argv) in (3, 6))
    n = int(sys.argv[2])
    require(n in (6, 7))
    if len(sys.argv) == 3 and sys.argv[1] == 'test':
        test(n)
    else:
        require(len(sys.argv) == 6 and sys.argv[1] == 'compare')
        mc, ed, out = map(Path, sys.argv[3:])
        require(out.is_absolute())
        out.mkdir(mode=0o700)
        v2.publish(out, compare(n, mc, ed))
