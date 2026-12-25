"""Sealed diagnostic for the archived v2 N=6, beta=0.4 point only.

forensic.py test
forensic.py diagnose MC_DIR ED_DIR NEW_DIR

No new draws, fit or replacement gate. External locks and quarantine required.
"""
import json
import math
import os
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.special import pdtr

import balanced as v2
from compare import BETA, COLS, GROUPS, H, KEEP, V0, V1, check, require


LD = np.longdouble
N, B = 6, BETA[0]
FIELDS = [*range(6), *range(11, 17)]
FFT_SIZE = 2**18


def distribution(q, tilt):
    """Nominal order law and implemented inverse CDF, including ties.

    With 16 strata and 48 random bits the global half-grid quantiles are
    exactly representable. Count those <= each production CDF boundary.
    """
    m = np.arange(512)
    mu = B*q
    p = np.empty(len(m), dtype=LD)
    p[0] = np.exp(-LD(mu))
    p[1:] = LD(mu)/m[1:]
    np.cumprod(p, out=p)
    ratio = LD(mu)/len(p)
    missing = p[-1]*ratio/(1-ratio)
    require(0 < missing < 1e-100)
    check(p.sum(), 1.)
    cdf = (pdtr(m, mu)+pdtr(m, B*(q-tilt)))/2
    count = 2**48
    end = np.floor(cdf*(KEEP*count)+.5).astype(np.int64)
    require(end[-1] == KEEP*count and (np.diff(end) >= 0).all())
    within = np.clip(end-count*np.arange(KEEP)[:, None], 0, count)
    prob = np.diff(within, prepend=np.zeros((KEEP, 1), dtype=np.int64), axis=1)/count
    check(prob.sum(axis=1), np.ones(KEEP), 0)
    weights = 2/(1+np.exp(B*tilt+m*math.log1p(-tilt/q)))
    return p, prob.astype(LD), weights, missing


def moments(ham, trial, transform, q, shift, length):
    """Independent one-sided recurrence with no energy spectrum input."""
    v = np.column_stack([trial, trial@transform])
    x = v.copy()
    rows = []
    for _ in range(length):
        hx = ham@x
        row = []
        for sl in (slice(2), slice(2, 4)):
            row.extend([v[:, sl].T@x[:, sl], v[:, sl].T@hx[:, sl]])
        rows.append(row)
        x = (LD(shift)*x-hx)/q
    return np.asarray(rows)


def ratio_moments(prob, numerator, trace, groups, degree):
    """Pooled E[Y] and SD(Y) by Laplace integrals of 1/T and 1/T².

    Center numerator first. Integrate to 64 divided by the minimum total
    trace. The omitted first moment is bounded by max|N/T-theta| exp(-64),
    the second by max|N/T-theta|² (1+64) exp(-64).
    """
    theta = (prob@numerator).sum()/(prob@trace).sum()
    z = numerator-theta*trace
    lo = groups*np.where(prob > 0, trace, np.inf).min(axis=1).sum()
    require(lo > 0)
    nodes, weights = np.polynomial.legendre.leggauss(degree)
    t = (nodes.astype(LD)+1)*32/lo
    w = weights*LD(32)/lo
    kernel = np.exp(-t[:, None]*trace)
    phi = kernel@prob.T
    first = (kernel*z)@prob.T/phi
    second = (kernel*z**2)@prob.T/phi
    mean = groups*first.sum(axis=1)
    total = mean**2 + groups*(second-first**2).sum(axis=1)
    weight = w*np.prod(phi, axis=1)**groups
    shift = weight@mean
    return np.array([theta+shift, np.sqrt((weight*t)@total-shift**2)], dtype=LD)


def tail(prob, observable, groups):
    """P(sum >= 0) for independent stratified draws, no Gaussian assumption.

    Bin each centered summand to the nearest 1/8192 total SD. Circular
    convolution can wrap only outside (16 - bins_error/8192) total SDs.
    Bound wrap with the fourth central moment of the independent sum.
    Bounds account for binning and wrap. Floating errors are checked
    empirically with a guard, not interval arithmetic.
    """
    mean = prob@observable
    d = observable-mean[:, None]
    v = (prob*d**2).sum(axis=1)
    sd = np.sqrt(groups*v.sum())
    if sd == 0:
        return np.repeat(float(mean.sum() >= 0), 2)
    d /= sd
    fourth = 3 + groups*((prob*d**4).sum()-3*((v/sd**2)**2).sum())
    radius = groups*len(prob)/2
    wrap = fourth/(FFT_SIZE/2/8192-radius/8192)**4
    cf = np.ones(FFT_SIZE//2+1, dtype=complex)
    for p, x in zip(prob, d):
        active = p > 0
        bins = np.rint(x[active]*8192).astype(np.int64) % FFT_SIZE
        pmf = np.bincount(bins, weights=p[active].astype(float), minlength=FFT_SIZE)
        cf *= np.fft.rfft(pmf)**groups
    pmf = np.fft.fftshift(np.fft.irfft(cf))
    require(abs(pmf.sum()-1) < 1e-9 and -pmf[pmf < 0].sum() < 1e-9)
    y = np.arange(FFT_SIZE)-FFT_SIZE//2 + groups*mean.sum()*8192/sd
    guard = wrap+5e-9
    return np.array([pmf[y >= radius+1e-7].sum()-guard, pmf[y >= -radius-1e-7].sum()+guard])


def entry(prob, m, numerator, trace, observed, adjusted):
    """Decompose Yhat-theta exactly. Only the SE split uses a linearization."""
    theta = (prob@numerator).sum()/(prob@trace).sum()
    z = numerator-theta*trace
    deviations = z-(prob@z)[:, None]
    v = (prob*deviations**2).sum(axis=1)
    a, b = numerator[m].sum(axis=1), trace[m].sum(axis=1)
    replay = a.sum()/b.sum()
    deleted = (a.sum()-a)/(b.sum()-b)
    corrected_replay = replay-(GROUPS-1)*(deleted-replay).mean()
    check([replay, corrected_replay], [observed, adjusted], 2e-10)
    diff = (z[m].mean(axis=0)-prob@z)/(KEEP*trace[m].mean())
    check(diff.sum(), replay-theta)
    ys = []
    for g in (GROUPS, GROUPS-1):
        y = ratio_moments(prob, numerator, trace, g, 96)
        check(y, ratio_moments(prob, numerator, trace, g, 64), 1e-12)
        ys.append(y)
    pooled, sd = ys[0]
    corrected = GROUPS*pooled-(GROUPS-1)*ys[1][0]
    delta = abs(observed-theta)
    limits = np.array([1., 1.]) if delta == 0 else np.clip(
        tail(prob, z-delta*trace, GROUPS)+tail(prob, -z-delta*trace, GROUPS), 0, 1)
    require(limits[0] <= limits[1])
    interpretation = ('compatible' if limits[0] >= .05 else
                      'unusual' if limits[1] < .05/len(FIELDS) else 'unresolved')
    return dict(grid_ratio_of_means=theta, replay=replay, pooled_replay_error=observed-replay,
                corrected_replay=corrected_replay, corrected_replay_error=adjusted-corrected_replay,
                stratum_delta=diff, variance_fraction=v/v.sum(),
                empirical_over_expected_variance=[a/b if b > 0 else None
                    for a, b in zip(z[m].var(axis=0, ddof=1), v)],
                pooled_expectation=pooled, corrected_expectation=corrected,
                pooled_design_sd=sd, pooled_tail_bracket=limits,
                pooled_tail_class=interpretation)


def diagnose(mc_dir, ed_dir):
    mc = json.loads((mc_dir/'summary.json').read_text())
    ed = json.loads((ed_dir/'reference.json').read_text())
    require(mc['method'] == 'even-balanced-v2' and mc['rng'] == 'PCG64'
            and mc['columns'] == COLS[:9] and ed['valid'] is True)
    check([mc[k] for k in ('groups', 'per_group', 'seed')], [GROUPS, KEEP, v2.SEED], 0)
    check([ed[k] for k in ('N', 'h', 'V0', 'V1')], [N, H, V0, V1], 0)
    check(ed['beta'][0], B, 0)
    q = 4*(N*H+V0/2*(N*N//4))
    shift, tilt = q-N*H, 4*H+(2*N-3)*V1/2
    restore = np.exp(B*(N*H))
    with np.load(mc_dir/'raw.npz', allow_pickle=False) as data:
        for key, value in dict(N=N, h=H, v0=V0, v1=V1, q=q, shift=shift).items():
            check([mc[key], data[key].item()], [value, value], 0)
        check(data['beta'][0], B, 0)
        check(data['restore'][0], restore)
        anchor, transform = data['anchor'][0], data['B'][0]
        check(anchor, np.floor(B*q/2+.5), 0)
        seeds, orders, u, w = (data[k][0] for k in ('seeds', 'orders', 'u', 'weights'))
        x = np.stack([data[k][0] for k in ('G', 'K', 'GB', 'KB')], axis=2)
    require(x.shape == (GROUPS, KEEP, 4, 2, 2) and orders.shape == (GROUPS, KEEP, 2)
            and u.shape == w.shape == (GROUPS, KEEP) and seeds.shape == (GROUPS, 4))
    check(x, x.swapaxes(-1, -2), 0)
    for g in range(GROUPS):
        seed = [v2.SEED, N, 0, g]
        check(seeds[g], seed, 0)
        v2.verify_draws(seed, B, q, tilt, u[g], orders[g], w[g])
    ham, trial = v2.fock(N, H, V0, V1)
    v2.audit_moments(ham, trial, q, shift, anchor, transform, orders, w, x)
    p, prob, weight, missing = distribution(q, tilt)
    m = orders.sum(axis=2)
    check(weight[m], w, 2e-13)
    require((prob[np.arange(KEEP), m] > 0).all())
    active = (prob > 0).any(axis=0)
    powers = moments(ham, trial, transform, q, shift, len(p))
    ideal = np.einsum('m,mijk->ijk', p, powers)
    weighted = powers*weight[:, None, None, None]
    check(weighted[m], x, 2e-11)

    absolute = np.array([ed[k][0] for k in ('G_absolute', 'K_absolute')])
    check(absolute, restore*ideal[:2], 2e-10)
    check([ed[k][0] for k in ('G', 'K')], absolute/absolute[0].trace())
    v = expm(np.asarray(-B/2*(ham+N*H*np.eye(len(ham))), dtype=float))@trial@transform
    check([v.T@v, v.T@ham@v], ideal[2:], 2e-10)
    ref = v2.pair([*absolute, v.T@v, v.T@ham@v])
    check(ref[6:8], ed['finite'][0], 2e-6)
    ref[6:8] = ed['finite'][0]
    ref[8] = ref[7]-ref[6]
    groups = x.astype(LD).mean(axis=1)
    groups[:, :2] *= restore
    archived = v2.level(0, groups, mc['levels'][0], ref, restore)
    terms, explained = {}, []
    for j in FIELDS:
        name = v2.NAMES[j]
        basis, index = divmod(j, 11)
        i, col = np.triu_indices(2)
        numerator = weighted[:, 2*basis+index//3, i[index%3], col[index%3]]
        trace = weighted[:, 2*basis].trace(axis1=1, axis2=2)
        require((trace[active] > 0).all())
        info = entry(prob, m, numerator, trace, archived['pooled']['estimate'][j],
                     archived['corrected']['estimate'][j])
        info['grid_shift_vs_ed'] = info['grid_ratio_of_means']-ref[j]
        for estimator in ('pooled', 'corrected'):
            row = archived[estimator]
            systematic = info[estimator+'_expectation']-ref[j]
            info[estimator+'_expected_shift_vs_ed'] = systematic
            info[estimator+'_observed_shift_vs_ed'] = row['finite_difference'][j]
            if 'FINITE_MISMATCH_'+name in row['issues']:
                # Would the mismatch survive removing expected bias and
                # independently replayed floating error, without refitting?
                explained.append(abs(row['finite_difference'][j])-abs(systematic)
                                 -abs(info[estimator+'_replay_error']) > row['finite_limit'][j])
        terms[name] = info
    return dict(diagnostic_only=True, N=N, beta=B, archived=archived, columns=v2.NAMES,
                entries=terms, nominal_omitted_mass_bound=missing,
                max_replay_error=np.max(abs(weighted[m]-x)),
                max_absolute_projection_error=np.max(abs(restore*ideal[:2]-absolute)),
                status='complete' if explained and all(explained) else 'unresolved',
                scope='Arithmetic localization of legacy finite mismatches in 12 normalized '
                      'G and K entries only. Excludes roots, traces, rank and half contrasts. '
                      'No acceptance decision. Complete does not imply typical draws.',
                statistics='Independent uniform 48-bit grid model with implemented CDF and '
                           'ideal real-valued moment recurrence. Laplace quadratures 64/96, '
                           'scaled cutoff 64. Pooled absolute ratio tails about ratio of means '
                           'only, not corrected or studentized gate probabilities. FFT 2^18, '
                           'bin 1/8192 total SD, fourth moment wrap bound, empirical 5e-9 '
                           'roundoff guard. No interval arithmetic. Compatible if lower >=.05, '
                           'unusual if upper <.05/12. Otherwise unresolved.')


def test():
    # Enumerate all outcomes of an unequal, nonconstant-denominator toy.
    prob = np.array([[.25, .75, 0], [0, .5, .5]], dtype=LD)
    a, b = np.array([-2, 5, 4], dtype=LD), np.array([1, 3, 2], dtype=LD)
    for g in (2, 3):
        x = np.array(list(product(range(3), repeat=2*g)))
        p = prob[np.arange(2*g)%2, x].prod(axis=1)
        y = a[x].sum(axis=1)/b[x].sum(axis=1)
        check(ratio_moments(prob, a, b, g, 64), [p@y, np.sqrt(p@(y-p@y)**2)])
        for r in (1.125, 1.53125):
            low, high = tail(prob, a-r*b, g)
            require(low <= p[y >= r].sum() <= high)
    p, prob, w, _ = distribution(230., 20.)
    check(prob.mean(axis=0)*w, p, 1e-13)


if __name__ == '__main__':
    os.umask(0o077)
    np.seterr(divide='raise', invalid='raise', over='raise')
    require(np.finfo(LD).nmant >= 63)
    if sys.argv[1:] == ['test']:
        test()
    else:
        require(len(sys.argv) == 5 and sys.argv[1] == 'diagnose')
        mc, ed, out = map(Path, sys.argv[2:])
        require(out.is_absolute())
        out.mkdir(mode=0o700)
        report = diagnose(mc, ed)
        def native(x):
            return x.astype(float).tolist() if isinstance(x, np.ndarray) else float(x)
        encoded = json.dumps(report, default=native, allow_nan=False)+'\n'
        with (out/'report.json').open('x') as f:
            f.write(encoded)
        require((out/'report.json').read_text() == encoded)
        with (out/'status').open('x') as f:
            f.write(report['status']+'\n')
