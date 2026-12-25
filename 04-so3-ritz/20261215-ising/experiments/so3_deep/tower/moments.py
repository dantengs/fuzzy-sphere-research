# Static review only, dispatcher-verified branch. No numerical tests were run.
# The caller authenticates vector_hash. Unstored cross-products admit bounds only.
def validate_moments(item, trial):
    from math import fsum, hypot, isfinite, sqrt
    if not __debug__:
        raise RuntimeError("verification requires assertions")
    tol, cut = 1.e-9, 1.e-12
    flags = set()

    def _keys(obj, names):
        expected = names.split() if isinstance(names, str) else names
        assert type(obj) is dict and set(obj) == set(expected)

    def _num(x, signed=False):
        assert type(x) in (int, float) and isfinite(x) and (signed or x >= 0)
        return float(x)

    def _eq(a, b, scale=None, extra=0.):
        if scale is None:
            scale = max(1., abs(a), abs(b))
        assert all(isfinite(v) for v in (a, b, scale, extra))
        assert abs(a-b) <= tol*scale + extra

    def _mark(name, condition):
        if condition:
            flags.add(name)

    _keys(item, "n basis energies positive density flags difference unit_difference vector_hash")
    for key, src in (("n", "n"), ("basis", "dim")):
        assert type(item[key]) is type(trial[src]) is int and item[key] == trial[src]
    assert 3 <= item["n"] <= 7 and 4 <= item["basis"] < 2**31
    digest = item["vector_hash"]
    assert type(digest) is str and len(digest) == 64
    assert all(c in "0123456789abcdef" for c in digest)
    states = ("0", "S", "J", "T")
    E, D, U = item["energies"], item["difference"], item["unit_difference"]
    _keys(E, states)
    _keys(D, "0 S J T x y u b comm t")
    ca = trial["connected"]["S"]
    _keys(ca, "norm weights")
    cn, weights = _num(ca["norm"]), ca["weights"]
    assert (weights is None) == (cn <= cut)
    if weights is not None:
        assert type(weights) is list and 2 <= len(weights) <= 3
        assert fsum(_num(v) for v in weights) <= 1.+tol

    def _side(r):
        _keys(r, "amplitude norm weight labels energy errors length moments response")
        _keys(r["length"], "x y")
        _keys(r["energy"], states)
        _keys(r["errors"], states)
        x, y = (_num(r["length"][k]) for k in ("x", "y"))
        t, m, w = _num(r["norm"]), _num(r["amplitude"]), r["weight"]
        norms = dict(x=x, y=y, t=t)
        units = {k: 1. for k in ("x", "y") if norms[k] > cut}
        _keys(r["labels"], set(states) | set(units))
        for k, values in r["labels"].items():
            assert type(values) is list and len(values) == 3
            _mark(k+"_LABEL", max(_num(v) for v in values) >= 1.e-8)
        for k in states:
            path = trial["paths"]["S" if k == "0" else k]
            assert type(path) is list and path
            row, i = path[-1], int(k == "S")
            assert type(row["depth"]) is int and row["depth"] == 64
            assert type(row["roots"]) is type(row["H"]) is list
            assert len(row["roots"]) == len(row["H"]) > i
            e = _num(E[k], True)
            assert e == _num(row["roots"][i], True)
            h, res = _num(r["energy"][k], True), _num(r["errors"][k])
            _eq(h, e)
            _eq(res, _num(row["H"][i]))
            _mark(k+"_RESIDUAL", res >= 1.e-8)
            norms[k] = _num(hypot(h, res)*(1.+tol))
            for j, field in enumerate(("L2", "C2", "PH")):
                if field in row:
                    _eq(r["labels"][k][j], _num(row[field][i]))

        _eq(t, cn)
        assert m <= t*(1.+tol) and (w is None) == (t <= cut)
        if w is not None:
            assert _num(w) <= 1.+tol
            _eq(w*t*t, m*m, max(w*t*t, m*m))
        if weights is not None:
            _eq(m, cn*sqrt(weights[1]))
        _mark("t_SENSITIVE", (w is None) != (weights is None) or
              (w is not None and weights is not None and abs(w-weights[1]) > tol))

        g, response = r["moments"], r["response"]
        _keys(g, "xx xu uu bb cc xc ub xb")
        xx, uu, bb, cc = (_num(g[k]) for k in ("xx", "uu", "bb", "cc"))
        xu, xb, ub, xc = (_num(g[k], True) for k in ("xu", "xb", "ub", "xc"))
        u, b, c = sqrt(uu), sqrt(bb), sqrt(cc)
        norms.update(u=u, b=b, comm=c)
        _eq(xx, x*x, max(xx, x*x))
        for v, bound in ((xu, x*u), (xb, x*b), (ub, u*b), (xc, x*c)):
            assert isfinite(bound) and abs(v) <= (1.+tol)*bound
        prod = xx*uu*bb
        det = fsum((prod, 2*xu*xb*ub, -xx*ub*ub, -uu*xb*xb, -bb*xu*xu))
        assert isfinite(prod) and isfinite(det) and det >= -tol*prod
        ec = tol*max(1., c)/(1.-tol)
        _eq(xc, xu-xb, x*max(u, b), x*ec)
        _eq(cc, fsum((uu, bb, -2*ub)), max(uu, bb), ec*(2*c+ec))
        if x <= cut:
            assert response is None
            return norms, units, 0.

        _keys(response, "mean width vacuum_ratio J T")
        a, width = _num(response["mean"], True), _num(response["width"])
        _eq(_num(response["vacuum_ratio"])*x, y, y)
        z = units["z"] = _num(hypot(a, width))
        eu = tol*max(1., u, x*z)
        _eq(a*xx, xu, 0., x*eu)
        _eq((x*z)**2, uu, 0., eu*(u+x*z))
        for k, divisor in (("J", 2), ("T", 3)):
            omega = _num((E[k]-E["0"])/divisor, True)
            f = response[k]
            if omega <= 0.:
                assert f is None
                continue
            _keys(f, "omega eta epsilon commutator")
            assert _num(f["omega"]) == omega
            eta, eps, other = (_num(f[j]) for j in ("eta", "epsilon", "commutator"))
            q = 2*omega*x
            _eq((2*omega*eta)**2, (a-omega)**2+width**2)
            _eq((q*eps)**2, bb, bb)
            _eq((q*other)**2, fsum((cc, -2*omega*xc, omega**2*xx)), max(cc, (omega*x)**2))
            _eq((q*eta)**2, fsum((uu, -2*omega*xu, omega**2*xx)),
                max(uu, (omega*x)**2), eu*(2*q*eta+eu))
            assert abs(eta-other) <= eps+tol*max(1., eta, other)
        return norms, units, eu

    p, r = item["positive"], item["density"]
    A, P, ep = _side(p)
    B, R, er = _side(r)
    weights_by_side = [v["weight"] for v in (p, r) if v["weight"] is not None]
    _mark("t_SENSITIVE", len(weights_by_side) == 1 or
          (len(weights_by_side) == 2 and max(weights_by_side)-min(weights_by_side) > tol))
    for k, delta in D.items():
        lo, hi = sorted((A[k], B[k]))
        assert _num(delta) <= tol*max(1., hi)
        if k in states:
            _eq(p["energy"][k], r["energy"][k], hi, delta*(1.+tol))
            lo, hi = sorted((p["errors"][k], r["errors"][k]))
        assert hi-lo <= delta+tol*hi and delta <= hi+lo+tol*hi
        if k in ("x", "y", "t"):
            _mark(k+"_SENSITIVE", lo <= cut < hi or (hi >= cut and delta > 1.e-8*hi))
    for key, i, j in (("xu", "x", "u"), ("xb", "x", "b"), ("ub", "u", "b"), ("xc", "x", "comm")):
        _eq(p["moments"][key], r["moments"][key], max(A[i]*A[j], B[i]*B[j]),
            A[i]*D[j]+B[j]*D[i])
    lo, hi = sorted((p["amplitude"], r["amplitude"]))
    _eq(lo, hi)
    assert hi-lo <= D["t"]*(1.+tol)+tol*max(A["t"], B["t"])
    _mark("AMPLITUDE_MISSING", lo <= cut)
    _mark("AMPLITUDE_SENSITIVE", lo <= cut < hi or (lo > cut and hi-lo > 1.e-8*hi))

    _keys(U, set(P) & set(R))
    for k, entry in U.items():
        _keys(entry, "difference scale")
        delta, scale = _num(entry["difference"]), _num(entry["scale"])
        a, b = P[k], R[k]
        assert scale >= 1.
        _eq(scale, max(1., a, b))
        assert abs(a-b) <= delta+tol*scale and delta <= a+b+tol*scale
        key = "x" if k == "z" else k
        _mark(key+"_SENSITIVE", delta > tol*scale)
        l, h = A[key], B[key]
        raw = D["u" if k == "z" else k]
        err = ep+er if k == "z" else tol*max(l, h)
        _eq(raw**2, l*h*delta**2+(l-h)*(l*a*a-h*b*b),
            (abs(l-h)*scale)**2+l*h*delta**2, err*(2*raw+err))

    missing = min(A["x"], B["x"]) <= cut
    _mark("DIPOLE_MISSING", missing)
    if not missing:
        f, g = p["response"], r["response"]
        pairs = [(f[k], g[k]) for k in ("mean", "width", "vacuum_ratio")]
        for k in ("J", "T"):
            if f[k] is None:
                assert g[k] is None
                flags.add(k+"_SCALE")
            else:
                pairs.extend((f[k][j], g[k][j]) for j in ("omega", "eta", "epsilon", "commutator"))
        _mark("x_SENSITIVE", any(abs(a-b) > tol*max(1., abs(a), abs(b)) for a, b in pairs))
    assert type(item["flags"]) is list and item["flags"] == sorted(flags)
