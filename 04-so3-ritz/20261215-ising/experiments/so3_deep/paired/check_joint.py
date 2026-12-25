"""Independent blind audit of correlated delete-group estimates."""
import re
import numpy as np

L = np.longdouble
EPS = np.finfo(L).eps
U = np.finfo(float).eps
Z = 1.959963984540054
FIELDS = ["E0", "ES", "EJ", "s", "j", "DeltaS_J"]


def need(ok):
    if not ok:
        raise ArithmeticError("joint audit mismatch")


def token(x):
    return type(x) is str and re.fullmatch(r"[A-Za-z0-9_.-]{1,120}", x)


def real(x):
    a = np.asarray(x)
    need(a.dtype.kind in "fiu" and np.isfinite(a).all())
    return np.asarray(a, dtype=L)


def match(x, y):
    # A tuple in the expected tree carries an absolute roundoff allowance.
    if type(y) is dict:
        need(type(x) is dict and x.keys() == y.keys())
        for k in y:
            match(x[k], y[k])
    elif type(y) is list:
        need(type(x) is list and len(x) == len(y))
        for a, b in zip(x, y):
            match(a, b)
    elif isinstance(y, (tuple, float, np.floating, np.ndarray)):
        ref, pad = y if type(y) is tuple else (y, 0)
        a, b = real(x), real(ref)
        need(a.shape == b.shape and np.all(np.isfinite(pad)))
        need(np.all(abs(a-b) <= 5e-12*abs(b) + pad))
    else:
        need(type(x) is type(y) and x == y)


def join(raw):
    need(isinstance(raw, dict) and raw)
    blocks, groups = {}, {}
    for k in sorted(raw):
        r = raw[k]
        need(token(k) and type(r) is dict)
        need(set(r) == {"stream", "ids", "values"})
        g, ids = r["stream"], r["ids"]
        need(token(g) and isinstance(ids, (tuple, list)) and len(ids) >= 3)
        need(all(token(t) for t in ids) and len(set(ids)) == len(ids))
        a = real(r["values"])
        need(a.ndim and a.size and len(a) == len(ids))
        need(groups.setdefault(g, sorted(ids)) == sorted(ids))
        blocks[k] = g, dict(zip(ids, a))
    return blocks, groups


def replay(blocks, groups, solve, row, source=None, tag=None, base=None, *, atol, totals):
    avg, exact = {}, {}
    for k, (g, tab) in blocks.items():
        numerator = totals[k] - tab[tag] if g == source else totals[k]
        exact[k] = np.array(numerator / (len(tab) - (g == source)), copy=True)
        kept = [tab[t] for t in groups[g] if g != source or t != tag]
        avg[k] = np.mean(kept, axis=0, dtype=L)
    # Independent retained-block summation, followed by a canonical replay
    # with the specified arithmetic order. Never derive acceptance from
    # the archive or from the looser cross-summation tolerance.
    alt = solve(avg)
    altflags, altranks = list(alt["flags"]), list(alt["ranks"])
    altenergy = None if alt["energy"] is None else real(alt["energy"]).copy()
    out = solve(exact)
    need(altflags == out["flags"] and altranks == out["ranks"])
    need((altenergy is None) == (out["energy"] is None))
    need(type(out) is dict and {"energy", "flags", "ranks"} <= out.keys())
    f, r = out["flags"], out["ranks"]
    need(isinstance(f, list) and all(token(t) for t in f))
    need(isinstance(r, list) and all(type(t) is int and t >= 0 for t in r))
    flags, ranks = list(f), list(r)
    need(len(ranks)==2)
    if out["energy"] is None:
        vals = None
        need(row["values"] is None)
        flags.append("MISSING")
    else:
        if r[0]<2 or r[1]<1:
            flags.append("RANK_INSUFFICIENT")
        e = real(out["energy"])
        need(e.shape == altenergy.shape == (3,))
        need(np.all(abs(e-altenergy) <= L(atol)))
        gs,gj=e[1:]-e[0]
        vals=[float(t) for t in (*e,gs,gj)]
        vals.append(float((gs+gs)/gj) if gs>0 and gj>0 else None)
        need(vals==row["values"])
        need(type(vals) is list and len(vals) == 6)
        x = real(vals[:5])
        need(e.shape == (3,) and x.shape == (5,))
        need(np.all(abs(e-x[:3]) <= L(atol)))
        gap = x[3:5]
        err = 2*U*(abs(x[0])+abs(x[1:3])+abs(gap))
        need(np.all(abs(gap-(x[1:3]-x[0])) <= err))
        need(np.array_equal(gap > 0, e[1:] > e[0]))
        for v, code in zip(gap, ("S_NONPOSITIVE", "J_NONPOSITIVE")):
            if v <= 0:
                flags.append(code)
        ratio = 2*gap[0]/gap[1] if np.all(gap > 0) else None
        match(vals[5], ratio)
    if source is not None and ranks != base:
        flags.append("RANK_CHANGED")
    expected = dict(values=vals, ranks=ranks, flags=flags)
    if source is not None:
        expected["id"] = tag
    match(row, expected)
    return expected


def root_error(value, scale):
    t = 64*EPS*scale**2
    return t/(value+np.sqrt(t)) if t else L(0)


def fieller(s, j, v, dev, codes):
    q = L(Z**2)
    p = np.array([2*s, -j], dtype=L)
    h = np.outer(p, p)-q*v*np.array([[4, -2], [-2, 1]], dtype=L)
    a, b, c = h[1, 1], 2*h[0, 1], h[0, 0]
    out = dict(z=Z, quadratic=[a, b, c])
    if a <= 0:
        codes.add("FIELLER_EMPTY" if a==b==0 and c>0 else "FIELLER_UNBOUNDED")
    if a==0:
        if b==0:
            return dict(out,kind="EMPTY" if c>0 else "ALL",limits=None)
        return dict(out,kind="LEFT" if b>0 else "RIGHT",limits=[-c/b])
    # Regress the numerator fluctuations on denominator fluctuations.
    beta = v[0, 1]/v[1, 1] if v[1, 1] else L(0)
    residual = dev[:, 0]-beta*dev[:, 1]
    u = residual @ residual
    radicand=q*(a*u+v[1, 1]*(s-beta*j)**2)
    if a<0 and radicand<=0:
        return dict(out,kind="ALL",limits=None)
    radius = 2*np.sqrt(radicand)/abs(a)
    mid = -b/(2*a)
    scale = 2*np.sqrt(q)*(abs(j)*np.sqrt(v[0, 0])
                          + abs(s)*np.sqrt(v[1, 1]))/a
    pad = root_error(radius, scale)+32*U*(abs(mid)+radius)
    limits = np.array([mid-radius, mid+radius], dtype=L)
    return dict(out, kind="BOUNDED" if a>0 else "DISJOINT", limits=(limits, pad))


def covariance(v):
    sd = np.sqrt(v.diagonal())
    return v, 5e-13*np.outer(sd, sd)


def statistics(y, deleted, codes):
    d = len(y)
    cov = np.zeros((d, d), dtype=L)
    bias, budget = np.zeros((2, d), dtype=L)
    parts, directions, contributions = {}, [], []
    for g in sorted(deleted):
        x = real([r["values"][:d] for r in deleted[g]])
        n = len(x)
        w = L(n-1)/n
        h = x-x.sum(axis=0, dtype=L)/n
        h[:, np.ptp(x, axis=0) == 0] = 0
        v = np.einsum("ni,nj->ij", h, h)*w
        b = (x-y).sum(axis=0, dtype=L)*w
        err = 4*EPS*n*(n-1)*np.max(abs(x), axis=0)
        err *= np.any(x != y, axis=0)
        e = v[:3, :3]
        projected = e[1:, 1:]-e[1:, :1]-e[:1, 1:]+e[0, 0]
        scale = np.sqrt(max(v.diagonal()[:5]))
        rounding = 8*U*np.sqrt(L(n))*np.max(abs(x[:, :3]))
        tol = rounding*(2*scale+rounding)+2e-12*scale**2
        need(np.max(abs(projected-v[3:5, 3:5])) <= tol)
        parts[g] = dict(n=n, cov=covariance(v), bias=(b, err))
        directions.append(np.sqrt(w)*h[:, 3:5])
        contributions.append(np.sqrt(w)*h[:, :3])
        cov += v
        bias += b
        budget += err
    sd = np.sqrt(cov.diagonal())
    s, j = y[3:5]
    v = cov[3:5, 3:5]
    dev = np.concatenate(directions)
    rho = v[0, 1]/(sd[3]*sd[4]) if sd[3] and sd[4] else None
    conf = fieller(s, j, v, dev, codes)
    for k, code in ((3, "S_LOW_SIGNAL"), (4, "J_LOW_SIGNAL")):
        if y[k] <= 5*sd[k]:
            codes.add(code)
    stats = dict(fields=FIELDS[:d], se=sd, covariance=covariance(cov),
                 bias=(bias, budget), streams=parts, fieller=conf,
                 gap_correlation=None if rho is None else (rho, 5e-13))
    if d == 6:
        z = 2*(dev[:, 0]-(s/j)*dev[:, 1])/j
        delta = np.sqrt(z @ z)
        independent = 2*np.hypot(sd[3], (s/j)*sd[4])/j
        e0,es,ej=np.concatenate(contributions).T
        ds=2*(es+(s/j-1)*e0)/j
        dj=-2*s*ej/(j*j)
        separate=np.sqrt(ds@ds+dj@dj)
        stats.update(separate_sector_se=(separate,root_error(separate,independent)),delta_se=(delta, root_error(delta, independent)),
                     no_covariance_se=independent)
        if sd[5] == 0:
            codes.add("NO_RATIO_SCATTER")
        if abs(bias[5]) > sd[5]/2+1e-12*max(1, abs(y[5])):
            codes.add("RATIO_BIAS")
    return stats, sd


def check(raw, solve, report, *, atol=3.e-7):
    try:
        need(0 < atol <= 3.e-7)
        blocks, groups = join(raw)
        totals={k:np.ascontiguousarray(np.stack([tab[t] for t in groups[g]]),dtype=L)
                .sum(axis=0,dtype=L) for k,(g,tab) in blocks.items()}
        full = replay(blocks, groups, solve, report["full"], atol=atol, totals=totals)
        archived = report["deletions"]
        need(type(archived) is dict and archived.keys() == groups.keys())
        codes, failures = set(full["flags"]), []
        rows, deleted, count = [full], {}, 0
        for g in sorted(groups):
            tab = archived[g]
            need(type(tab) is list and [r["id"] for r in tab] == groups[g])
            deleted[g] = []
            for tag, row in zip(groups[g], tab):
                r = replay(blocks, groups, solve, row, g, tag, full["ranks"], atol=atol, totals=totals)
                count += 1
                rows.append(r)
                deleted[g].append(r)
                if r["flags"]:
                    failures.append([g, tag, r["flags"]])
                    codes.update(r["flags"])
        stats, estimate = None, None
        if all(r["values"] is not None for r in rows):
            d = 6 if all(r["values"][5] is not None for r in rows) else 5
            y = real(full["values"][:d])
            stats, sd = statistics(y, deleted, codes)
            if d == 6:
                need(report["uncertainty"]["delta_se"] >= 0)
                if not codes:
                    estimate = dict(value=2*y[3]/y[4], se=sd[5])
        match(report, dict(fields=FIELDS, full=full, deletions=deleted,
                           failures=failures, flags=sorted(codes),
                           uncertainty=stats, estimate=estimate,
                           accepted=estimate is not None))
        return count
    except Exception:
        raise ArithmeticError("joint audit failed") from None
