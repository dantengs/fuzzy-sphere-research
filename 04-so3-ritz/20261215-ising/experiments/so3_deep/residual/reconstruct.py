"""Independent exact rational replay in the authenticated receipt reader.

No solver imports. Rebuild each variance as a sum over upper-triangle
entries, with the two off-diagonal orders kept separate until summation.
"""
def recheck(audit,previous):
    from fractions import Fraction as D
    import math
    q = D
    def match(actual,expected):
        if expected is None:
            assert actual is None
        else:
            # Includes signed underflow and round-to-nearest binary64.
            assert math.isfinite(actual) and float(actual).hex()==float(expected).hex()

    sources = {}
    for item in previous.values():
        assert item["case"]["kind"]=="pole" and item["schema"]=="so3-block/2"
        for r in item["rows"]:
            n = r["matrix"]["n"]
            assert n not in sources
            sources[n] = r
    assert [m["n"] for m in audit["assessments"]]==audit["sizes"]
    for row in audit["assessments"]:
        n = row["n"]
        full = sources[n]
        names = full["matrix"]["columns"]
        take = [i for i,x in enumerate(names) if x not in {"T","DT"}]
        assert len(take)==2*(1+(n+1)//2)
        def sub(m):
            a = full["matrix"][m]
            return [[q(a[i][j]) for j in take] for i in take]
        g,h = sub("G"),sub("H")
        legs = row["matrices"]
        labels = {"0","1","exact"} if n<=6 else {"0","1"}
        assert set(legs)==labels
        arrays = {t:[[[q(x) for x in line] for line in legs[t][k]]
                     for k in ("G","B","K")] for t in legs}
        u = D(2*n-1)
        result = row["states"]
        assert set(result)=={"one","pair","shared1","shared2","all1","all2"}
        for kind,out in result.items():
            old = full["levels"][kind]
            energy = old["roots"]
            assert len(energy)==len(out["roots"])==old["rank"]
            gap = q(energy[1])-q(energy[0]) if len(energy)>1 else None
            match(out["gap"],gap)
            for a,r in enumerate(out["roots"]):
                assert r["E"]==energy[a] and r["index"]==a
                c = [q(old["coefficients"][a][i]) for i in take]
                e = q(r["E"])-u
                norm=rayleigh=uncertainty=D(0)
                sq = {t:D(0) for t in legs}
                mag = dict(sq)
                # The quadratic form in [c, -e c] is the joint
                # Gram norm of the complete Hamiltonian difference.
                for first in range(len(c)):
                    for last in range(first+1):
                        x = c[first]*c[last]
                        if not x:
                            continue
                        order = [(first,last)]
                        if last!=first:
                            order.append((last,first))
                        for i,j in order:
                            b = h[i][j]-u*g[i][j]
                            norm+=x*g[i][j]
                            rayleigh+=x*b
                            for degree,factor in enumerate((x*e*e,-2*x*e,x)):
                                terms = {t:factor*arr[degree][i][j] for t,arr in arrays.items()}
                                for t,w in terms.items():
                                    sq[t]+=w
                                    mag[t]+=abs(w)
                                uncertainty+=abs(terms["1"]-terms["0"])
                                if degree==2 and n>6:
                                    continue
                                truth = (terms["exact"] if degree==2 else
                                         factor*(b if degree==1 else g[i][j]))
                                uncertainty+=abs(truth-terms["1"])+abs(truth-terms["0"])
                mismatch = abs(rayleigh-e)
                assert max(abs(norm-1),mismatch)<D("1e-48")
                uncertainty+=max(1,mag["0"],mag["1"])*(
                    D(2)**-45+abs(1-norm)+2*mismatch+D("1e-48"))
                assert abs(sq["0"]-sq["1"])<=D("5e-9")*max(1,abs(sq["0"]))
                assert all(v>=-uncertainty and abs(v-sq["0"])<=uncertainty for v in sq.values())
                assert uncertainty<=D("5e-9")*max(1,mag["0"],mag["1"])
                match(r["sensitivity"],uncertainty)
                match(r["absolute_terms"],mag["0"])
                for key,t in (("r2","0"),("r2_alternate","1"),("r2_explicit","exact")):
                    match(r[key],sq.get(t))
                if n<=6:
                    assert max(abs(sq[t]-sq["exact"]) for t in ("0","1"))<=(
                        D("1e-7")*max(1,abs(sq["exact"])))
                good = sq["0"]>uncertainty
                assert r["status"]==("RESOLVED" if good else "ROUNDOFF")
                width = math.sqrt(float(sq["0"])) if good else None
                match(r["r"],width)
                match(r["relative"],width/float(gap) if good and gap and gap>0 else None)
