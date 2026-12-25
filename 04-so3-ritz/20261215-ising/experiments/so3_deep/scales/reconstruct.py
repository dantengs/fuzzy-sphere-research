"""Check scale residuals in the authenticated reader without solver imports."""
def recheck(audit,previous):
    from fractions import Fraction as Q
    import math

    def same(x,y):
        if y is None:
            assert x is None
        else:
            assert math.isfinite(x)
            assert abs(Q(x)-Q(y))<=max(Q(1,10**32),abs(Q(y))/10**12)

    def integrate(n,ell,leg,items):
        if leg=="explicit":
            return [[[Q(x) for x in r] for r in items[k]] for k in ("G","B","K")],None
        # Solve by moments of magnetic quantum numbers, without interpolation.
        h = n-1
        axis = [(a-h)**2 for a in range(2*n-1)]
        coordinates = [axis[v["t"]] for v in items]
        p0,p1,p2 = len(axis),sum(axis),sum(x*x for x in axis)
        assert len(coordinates)==len(set(coordinates))==ell+1
        weights = []
        for x in coordinates:
            other = [y for y in coordinates if y!=x]
            if ell==1:
                y, = other
                weights.append(Q(p1-y*p0,x-y))
            else:
                y,z = other
                weights.append(Q(p2-(y+z)*p1+y*z*p0,(x-y)*(x-z)))
        assert sum(weights)==p0
        def join(tag,i,j,err):
            result = Q()
            for w,obj in zip(weights,items):
                v = Q(obj[tag][i][j])+Q(obj["low"][tag][i][j])
                if err:
                    result+=abs(w*v)*Q(256,2**obj["counts"][4])
                else:
                    result+=w*v
            return result/p0 if tag=="G" else result
        return tuple([[[join(tag,i,j,err) for j in (0,1)] for i in (0,1)]
                      for tag in ("G","B","K")] for err in (False,True))

    poles,anchors = {},{}
    for old in previous.values():
        assert old["schema"]=="so3-block/2"
        if old["case"]["kind"]=="pole":
            for t in old["rows"]:
                assert t["matrix"]["n"] not in poles
                poles[t["matrix"]["n"]] = t
        else:
            assert old["case"]["kind"]=="anchor"
            for t in old["document"]["points"]:
                assert t["n"] not in anchors
                anchors[t["n"]] = t
    for row in audit["assessments"]:
        n = row["n"]
        u = 2*n-1
        p,a = poles[n],anchors[n]
        v0 = a["roots"]["vac2"][0]
        assert set(row["states"])=={"J","T"}
        for ell,k in ((1,"J"),(2,"T")):
            if k=="J":
                m = list(map(Q,a["moments"]["J"]))
                assert m[2]==m[3]
                mu = [m[i]*u**j for j,i in enumerate((0,1,2,4))]
                energies = a["roots"]["J2"] or a["roots"]["J1"]
            else:
                v = p["matrix"]
                i = v["columns"].index("T")
                j = v["columns"].index("DT")
                mu = [Q(v["G"][i][i]),Q(v["G"][j][i]),Q(v["G"][j][j]),
                      Q(v["H"][j][j])-u*Q(v["G"][j][j])]
                energies = p["levels"]["stress2"]["roots"]
            v,w,t,r = mu
            if k=="J":
                kept = 0 if t==0 else (2 if (10**9+1)**2*w*w<(10**9-1)**2*v*t else 1)
                assert kept==a["ranks"]["J2"] and len(a["roots"]["J2"])==(2 if kept==2 else 0)
            else:
                kept = 2 if v*t>w*w else 1
            obj = row["states"][k]
            assert obj["retained"]==kept and obj["rank"]==max(1,kept)
            state = "ZERO_IMAGE" if t==0 else ("DEPENDENT" if v*t==w*w else
                    "FULL" if kept==2 else "CUTOFF")
            assert obj["rank_status"]==state
            assert obj["rank"]==len(energies)==len(obj["roots"]) and obj["vacuum"]==v0
            reconstruction = {s:integrate(n,ell,s,item[k]) for s,item in row["matrices"].items()}
            mats = {s:v[0] for s,v in reconstruction.items()}
            assert set(mats)==({"0","1","explicit"} if n<=7 else {"0","1"})
            for index,line in enumerate(obj["roots"]):
                assert line["E"]==energies[index]
                e = Q(energies[index])-u
                if len(energies)==1:
                    c = [Q(1),Q(0)]
                else:
                    # The other root is removed by the spectral polynomial
                    # (D-e_other) on the initial seed of this two-row pencil.
                    c = [u-Q(energies[1-index]),Q(1)]
                def entry(d):
                    return sum(c[i]*c[j]*mu[d+i+j] for i in (0,1) for j in (0,1))
                norm = entry(0)
                shift = abs(entry(1)/norm-e)
                assert norm>0 and shift<Q(1,10**36)
                values = {s:Q(0) for s in mats}
                terms = dict(values)
                bound = Q(0)
                for i in (0,1):
                    for j in (0,1):
                        for d,factor in enumerate((e*e,-2*e,Q(1))):
                            coef = factor*c[i]*c[j]/norm
                            component = {s:coef*mat[d][i][j] for s,mat in mats.items()}
                            for s,x in component.items():
                                values[s]+=x
                                terms[s]+=abs(x)
                            bound+=abs(component["0"]-component["1"])
                            for s in ("0","1"):
                                bound+=abs(coef)*reconstruction[s][1][d][i][j]
                                if d<2:
                                    bound+=abs(component[s]-coef*mu[i+j+d])
                                if n<=7:
                                    bound+=abs(component[s]-component["explicit"])
                scale = max(1,*terms.values())
                bound += scale*(Q(1,2**45)+Q(1,10**36)+2*shift)
                base = values["0"]
                assert abs(base-values["1"])<=Q("5e-9")*max(1,abs(base))
                if n<=7:
                    assert max(abs(values[k0]-values["explicit"]) for k0 in ("0","1"))<=Q("1e-7")*max(1,abs(values["explicit"]))
                assert bound<=Q("5e-9")*scale and all(x>=-bound and abs(x-base)<=bound for x in values.values())
                same(line["absolute_terms"],scale)
                same(line["sensitivity"],bound)
                for key,s in (("r2","0"),("r2_alternate","1"),("r2_explicit","explicit")):
                    same(line[key],values.get(s))
                gap = Q(line["E"])-Q(v0) if len(energies)==2 else None
                same(line["gap"],gap)
                resolved = base>bound
                assert line["status"]==("RESOLVED" if resolved else "ROUNDOFF")
                width = math.sqrt(float(base)) if resolved else None
                same(line["r"],width)
                same(line["relative"],width/float(gap) if resolved and gap and gap>0 else None)
