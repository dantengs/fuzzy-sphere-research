"""Single-cut Spin(5) budget for released N10 double-SU(2) singlet spectra.

Input: (prefix particles, 2sA, 2sB, prefix 2Lz) -> multiplet probabilities.
A right spectrum still uses prefix labels.  For the two-root density use its
actual spectrum, not a concatenation of single-root probabilities.
No J polarizations or cuts dividing an orbital. No energy or time guarantee.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import fsum

import numpy as np
from scipy.optimize import isotonic_regression

from multiplet_bounds import AB, C2, dimension, half_weights


@lru_cache(None)
def branches(a, b):
    """Sp(4) orthogonal (a,b) -> (2sA,2sB); Caprio et al. Eq. (25)."""
    labels = tuple(((x+y)//2, (x-y)//2)
                   for x in range(a-b, a+b+1, 2) for y in range(b-a, a-b+1, 2))
    if not a >= b >= 0 or sum(dimension(*q, AB) for q in labels) != dimension(a, b, C2):
        raise ValueError("inconsistent Spin(5) branching")
    return labels


@lru_cache(None)
def _capacity(k):
    """Physical multiplicities in the first k complete orbitals at N=10."""
    # half_weights(8) supplies the first four orbitals after a -2 shift of
    # each 2m. Extend its exterior character one spin-orbital at a time.
    w = Counter({(n, m-2*n, a, b): v for (n, m, a, b), v in half_weights(8).items()})
    for z in range(-1, 2*k-9, 2):
        for i, j in ((1, 0), (0, 1), (-1, 0), (0, -1)):
            w.update({(n+1, m+z, a+i, b+j): v for (n, m, a, b), v in w.items()})

    def ab(n, m, a, b):
        return w[n,m,a,b] - w[n,m,a+2,b] - w[n,m,a,b+2] + w[n,m,a+2,b+2]

    out = {}
    restrict = Counter()
    for n, m, a, b in w:
        if not a >= b >= 0:
            continue
        v = sum(sign*ab(n, m, x, y) for sign, x, y in _weyl(a, b))
        if v < 0:
            raise ValueError("negative exterior multiplicity")
        if v:
            out[n,a,b,m] = v
            for x, y in branches(a, b):
                restrict[n,x,y,m] += v
    if (sum(dimension(a,b,C2)*v for (_,a,b,_), v in out.items()) != 16**k
            or any(v != ab(n,m,a,b) for (n,a,b,m), v in restrict.items())):
        raise ValueError("inconsistent exterior dimensions")
    return out


def _weyl(a, b):
    # The two positive roots not in SU(2)xSU(2); the b=-1 boundary vanishes.
    return ((1,a,b), (-1,a+1,b+1), (-1,a+1,b-1), (1,a+2,b))


def _infer(per_state, q, cap):
    """Invert exact branching at every per-state probability threshold.

    In a broken multiplet the signed cumulative counts can no longer be
    interpreted as ranks. Project onto monotone counts in weighted L2, with
    weights given by threshold-interval lengths. Then round, imposing capacity.
    """
    n, a, b, m = q
    events = [(p, sign) for sign,x,y in _weyl(a,b) for p in per_state.get((n,x,y,m), ())]
    if not events:
        return np.empty(0)
    p, increments = np.asarray(sorted(events, reverse=True)).T
    widths = -np.diff(p, append=0.)
    keep = widths > 0
    y = np.cumsum(increments)[keep]
    fit = isotonic_regression(y, weights=widths[keep]).x
    count = np.rint(np.clip(fit, 0, cap)).astype(int)
    return np.repeat(p[keep], np.diff(count, prepend=0))


def _ranked(blocks):
    # Rank by total multiplet probability (single-copy cost), not the
    # per-magnetic-state ordering used by schmidt_symmetry_gain.kept.
    items = sorted(((p,q) for q,v in blocks.items() for p in v if p > 0),
                   key=lambda z: (-z[0], z[1]))
    tail = np.cumsum([p for p,_ in reversed(items)])
    return items, tail


def _keep(ranked, eps):
    items, tail = ranked
    drop = int(np.searchsorted(tail, eps, side="right"))
    rem = float(tail[drop-1]) if drop else 0.
    return Counter(q for _,q in items[:len(items)-drop]), rem


def _distance(first, second):
    return 0.5*fsum(np.abs(u-v).sum() for q in first.keys() | second.keys()
                    for u,v in [_pad(first.get(q, ()), second.get(q, ()))])


def _pad(a, b):
    n = max(len(a), len(b))
    return np.pad(a, (0,n-len(a))), np.pad(b, (0,n-len(b)))


def analyze(spec, epsilons=(1e-5,1e-6,1e-7,1e-8), *, cut=10, roots=1, right=False,
            return_counts=False):
    """Fit a compatible spectrum and measure its mismatch, not a basis change.

    spin5_fit and fit_ab refer to the same ideal normalized density. The
    measured AB count is reported separately. The optimal-projection loss
    floor lets us reject some model budgets even without the embedding.
    """
    if cut not in (8,10,12) or roots not in (1,2):
        raise ValueError("expected an N10 orbital cut and one or two singlets")
    obs = {}
    for q, v in spec.items():
        n, a, b, m = map(int, q)
        v = np.asarray(v, float)
        if (v.ndim != 1 or not np.isfinite(v).all() or np.any(v < 0)
                or min(a,b) < 0 or (a+b-n)%2):
            raise ValueError("invalid multiplet spectrum")
        if np.any(v > 0):
            obs[n,a,b,m] = np.sort(v[v>0])[::-1]
    norm = fsum(v.sum() for v in obs.values())
    if abs(norm-1.) > 1e-9:
        raise ValueError("input must include each multiplet dimension exactly once")
    obs = {q:v/norm for q,v in obs.items()}
    mirror = {(n,b,a,m):v for (n,a,b,m),v in obs.items()}
    per = {}
    for q in obs.keys() | mirror.keys():
        _,a,b,_ = q
        u,v = _pad(obs.get(q, ()), mirror.get(q, ()))
        per[q] = (u+v)/(2*dimension(a,b,AB))

    left = _capacity(cut//2)
    other = {(20-n,a,b,m): v for (n,a,b,m),v in _capacity(10-cut//2).items()}
    if right:
        left, other = other, left
    # A singlet requires the same irrep on both sides. Reflection flips
    # the right 2Lz back to m. The actual side alone limits orbit lifts.
    caps, fit = {}, {}
    for q,l in left.items():
        _,a,b,_ = q
        r = other.get(q, 0)
        if l:
            caps[q] = l
        k = min(l, roots*r)
        if k and q in per:
            p = _infer(per, q, k)
            if p.size:
                fit[q] = p*dimension(a,b,C2)
    scale = fsum(v.sum() for v in fit.values())
    if not scale > 0:
        raise ValueError("no Spin(5) match")
    model = defaultdict(list)
    for q in fit:
        n,a,b,m = q
        fit[q] /= scale
        per_m = fit[q]/dimension(a,b,C2)
        for x,y in branches(a,b):
            model[n,x,y,m].extend(per_m*dimension(x,y,AB))
    model = {q: np.sort(v)[::-1] for q,v in model.items()}
    if abs(fsum(v.sum() for v in model.values())-1.) > 1e-12:
        raise ValueError("branch expansion changed total probability")

    # At fixed (n,m), K parent copies can retain at most K directions in
    # EACH AB branch, irrespective of how the multiplicity spaces align.
    envelope = defaultdict(Counter)
    for (n,a,b,m),v in obs.items():
        envelope[n,m].update(dict(enumerate(v)))
    floor = _ranked({k: v.values() for k,v in envelope.items()})
    orig, ideal, expanded = map(_ranked, (obs, fit, model))
    report = dict(cut=cut, roots=roots, right=right, fit_mass=scale,
                  spectral_tv=_distance(obs, model), exchange_tv=_distance(obs, mirror),
                  rows=[])
    counts = {}
    for eps in map(float, epsilons):
        if not 0 <= eps < 1:
            raise ValueError("invalid discarded weight")
        ab, da = _keep(orig, eps)
        g, dg = _keep(ideal, eps)
        sub, ds = _keep(expanded, eps)
        low, _ = _keep(floor, eps)
        lift = sum(min(l, sum(ab[n,x,y,m] for x,y in branches(a,b)))
                   for (n,a,b,m),l in caps.items())
        exposed = Counter()
        for (n,a,b,m), rank in g.items():
            for x,y in branches(a,b):
                exposed[n,x,y,m] += rank
        # Best possible orientation in each AB block, even allowing
        # unrelated rotations across branches (Ky Fan).
        loss = fsum(v[exposed[q]:].sum() for q,v in obs.items())
        dim = sum(k*dimension(a,b,C2) for (_,a,b,_),k in g.items())
        if dim != sum(k*dimension(a,b,AB) for (_,a,b,_),k in exposed.items()):
            raise ValueError("physical dimension changed across branching")
        ka, kg, ks = sum(ab.values()), sum(g.values()), sum(sub.values())
        report["rows"].append(dict(eps=eps, ab=ka, ab_loss=da, spin5_fit=kg,
            spin5_fit_loss=dg, fit_ab=ks, fit_ab_loss=ds, ab_per_spin5=ka/kg,
            fit_ab_per_spin5=ks/kg, spin5_fit_expanded_ab=sum(exposed.values()),
            spin5_fit_physical_dim=dim, fit_loss_floor=loss,
            rank_lower=sum(low.values()), rank_lift_upper=lift))
        counts[eps] = dict(ab=dict(ab), spin5_fit=dict(g), fit_ab=dict(sub))
    return (report, counts) if return_counts else report
