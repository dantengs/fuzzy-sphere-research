"""Synthetic display inputs only. No files, RNG or physics."""
import math
from itertools import combinations

JOBS = ("af04a", "af04b", "af02a", "af02b")
RUNS = ("dmain", "drep")
ORDER = ("vac2", "J2", "phi2", "S2", "T1", "vac1", "J1", "phi1")
CAPTION = "仅测试布局，数值全部为人为设置，不能用作物理证据。"

def cutoff():
    # Integrate cos(theta)**62 using its finite cosine series.
    lo, hi = 0., math.pi / 2
    for _ in range(54):
        a = (lo + hi) / 2
        area = a + math.fsum(math.comb(62, 31-k) * math.sin(2*k*a) / k
                             for k in range(1, 32)) / math.comb(62, 31)
        if 2 * area < math.pi * (1 - .05/8):
            lo = a
        else:
            hi = a
    return math.sqrt(63) * math.tan((lo + hi) / 2)

def spread(x, h=0.):
    return [x-h, x+h] * 32

def stats(v):
    x, *drops = v
    assert len(drops) == 64
    m = math.fsum(drops) / 64
    se = math.sqrt(63/64 * math.fsum((y-m)**2 for y in drops))
    return dict(value=x, se=se, jack_bias=63*(m-x))

def endpoint(row):
    def means(xs):
        total = math.fsum(xs)
        return [total/64] + [(total-x)/63 for x in xs]
    weights = list(map(abs, row))
    a, m = means([x.real for x in row]), means(weights)
    amp = stats(a)
    sign = stats([x/y for x, y in zip(a, m)]) if min(m) else None
    im = max(abs(x.imag)/abs(x) for x in row) if min(weights) else None
    total = math.fsum(weights)
    ess = total**2 / math.fsum(x*x for x in weights) if total else None
    share = max(weights)/total if total else None
    f = []
    if min(a) <= 0: f.append("NONPOSITIVE")
    if im is None: f.append("ZERO_MODULUS")
    elif im > 1e-8: f.append("IMAGINARY")
    if total and (ess < 32 or share > .1): f.append("CONCENTRATION")
    if any(s is None or s["value"] < 5*s["se"] for s in (amp, sign)): f.append("LOW_SIGNAL")
    return dict(amplitude=amp, sign=sign, max_relative_imag=im, max_share=share,
                effective_groups=ess, negative_fraction=sum(x.real < 0 for x in row)/64,
                max_modulus=max(weights), flags=f), a

def windows(j, t, omit):
    out, left, prev = [], 0., {}
    old = dict.fromkeys(("vac", "J", "phi"), [1.] * 65)
    x, y = (96+j)/128, (127, 129, 96, 144)[j]/128
    for i, right in enumerate((.08, .16, .24, .32)):
        rows = dict(vac=spread(1.), J=spread(x, .125), phi=spread(y, .125 if j != 3 else 0.))
        if omit and i == j == 0: rows["vac"] = spread(0.)
        if i == 1:
            # Shared variation cancels at first order, exposing jackknife bias.
            rows.update(vac=spread(1., .125), J=spread(x, .125*(1+x)))
        if i == 2:
            rows["phi"] = (spread(0.), [12.] + [1.]*63, [1+1j]*64, spread(-.25))[j]
        points, cur, slopes = {}, {}, {}
        for c, row in rows.items():
            points[c], cur[c] = endpoint(row)
        for c in ("J", "phi"):
            f = sorted({q for p in (prev, points) for k in ("vac", c) if k in p
                        for q in p[k]["flags"]})
            item = slopes[c] = dict(estimate=None, flags=f)
            if f: continue
            cols = zip(old[c], old["vac"], cur[c], cur["vac"])
            s = stats([(math.log(a/b)-math.log(u/v))/(right-left) for a,b,u,v in cols])
            item["estimate"] = s
            v, e = s["value"], s["se"]
            if not e: f.append("ZERO_SE")
            if abs(s["jack_bias"]) > .5*e: f.append("LARGE_JACK_BIAS")
            if i == 0:
                item["interval"] = [v-t*e, v+t*e]
                if abs(v) <= t*e: f.append("INCLUDES_ZERO")
        out.append(dict(primary=i == 0, left=left, right=right, points=points,
                        slopes=slopes, min_families=48, max_metric_error=0.))
        left, prev, old = right, points, cur
    return dict(critical_t=t, windows=out)

def decision(runs, c):
    rows = {k: runs[k]["windows"][0]["slopes"][c] for k in JOBS}
    f = {q for row in rows.values() for q in row["flags"]}
    pairs, status = [], "unreportable"
    if all(p["estimate"] is not None for p in rows.values()):
        for a, b in combinations(JOBS, 2):
            x, y = rows[a]["estimate"], rows[b]["estimate"]
            d, e = x["value"]-y["value"], math.hypot(x["se"], y["se"])
            pairs.append(dict(a=a, b=b, difference=d, se=e))
            if abs(d) > 3*e: f.add("PAIR_DISAGREEMENT")
            if x["value"]*y["value"] <= 0: f.add("NO_COMMON_SIGN")
        status = "not_resolved" if f else "replicated_nonzero_short_time_slope"
    return dict(pairs=pairs, flags=sorted(f), status=status)

def diagnostics(b):
    tables, roots, screens = {}, {}, {}
    extra = {k: [] for k in ORDER}
    for k in ORDER:
        if k == "S2": continue
        n, lost = int(k[-1]), b and k == "J2"
        tables[k] = dict(depth=n, full_rank=n, minimum_rank=n-int(lost), available=not lost,
                         missing_groups=[4] if lost else [], invalid_groups=[],
                         flags=["RANK_LOSS"] if lost else [])
        roots[k] = []
        for r in range(0 if lost else n):
            bad = k == "J2" and r == 0
            sq = [-1/64]+[-.125]*8+[0.]*56 if bad else [.25]*65
            roots[k].append(dict(index=r, residual2=stats(sq), negative_full=bad,
                negative_groups=[i for i, x in enumerate(sq[1:]) if x < 0],
                minimum_deleted_residual2=min(sq[1:]), minimum_deleted_residual2_group=0,
                residual=None if bad else stats([.5]*65),
                flags=["NEGATIVE_RESIDUAL2"] if bad else []))
    constant = [] if b else ["T/00", "T/01"]
    for c in ("vac", "J", "phi", "T"):
        for ij in (("00","01","11") if c == "T" else ("11","12","22")):
            name = c+"/"+ij
            layer = screens[name] = {}
            outer = ij == ("11" if c == "T" else "22")
            sparse = b and name == "J/22"
            for tag in ("1", "2", "all"):
                if tag == "2" and not outer:
                    rec = dict(status="STRUCTURAL_ZERO", flags=[])
                elif sparse and tag == "2":
                    rec = dict(status="NO_OBSERVED_MASS", flags=["NO_SAMPLED_MASS"])
                else:
                    # Group masses alternate 1 and 3 except in flat or sparse cases.
                    eff, peak = (64., 1/64) if name in constant else (51.2, 3/128)
                    if sparse: eff, peak = 1., 1.
                    n = 8 if outer and tag == "all" and not sparse else 4
                    rec = dict(status="OBSERVED", effective_groups=eff, max_group_share=peak,
                               max_draw_share=peak/n, sign=1., flags=[])
                    if sparse:
                        rec["flags"] = ["SAMPLED_CONCENTRATION", "SAMPLED_MASS_LOST_ON_DELETION"]
                layer[tag] = rec
                extra[c+"2" if c != "T" else "T1"].extend(name+"/"+tag+"/"+q for q in rec["flags"])
    extra["T1"].extend(key+"/IDENTICAL_SIGNED_DELETIONS" for key in constant)
    return dict(tables=tables, roots=roots, sampled_portion=screens, constant_signed_deletions=constant,
                constant_sign_deletions=sorted(screens), flags_by_estimate=extra)

def point(k, x, d):
    sampled = k in ORDER[:5]
    source, root = ("vac2", 1) if k == "S2" else (k, 0)
    base = None if k.startswith("vac") else "vac"+k[-1]
    kind = "ordered_scalar_ritz_separation" if root else "trial_gap" if base else "energy"
    extra = d["flags_by_estimate"][k]
    p = dict(sampled=sampled, primary=sampled, source=source, root=root, vacuum=base,
             kind=kind, replication_checked=False, supplemental_flags=extra)
    f = []
    table = d["tables"][source]
    prefix = f"{source}[{root}]/"
    assert (x is None) == (not table["available"])
    if x is None:
        f.extend(prefix+q for q in table["flags"]+["MISSING"])
    else:
        f.extend(prefix+q for q in d["roots"][source][root]["flags"])
        flat = k == "T1" and "T/01" in d["constant_signed_deletions"]
        drops = spread(x, 1/128 if sampled and not flat else 0.)
        if k == "J2": drops = [x+1/16]+[x]*63
        p.update(stats([x]+drops))
        shifts = [abs(y-x) for y in drops]
        p.update(group=shifts.index(max(shifts)), max_delete=max(shifts))
        e = p["se"]
        limit = .5*e + 1e-10*max(1., abs(x))
        if abs(p["jack_bias"]) > limit: f.append("estimate/BIAS")
        if max(shifts) > limit: f.append("estimate/INFLUENCE")
        if sampled and not e:
            f.append("NO_STOCHASTIC_VARIATION")
            extra.append(k+"/NO_EMPIRICAL_DELETE_SPREAD")
        if base and x <= 0: f.append("NONPOSITIVE_GAP")
        if base and x <= 5*e: f.append("GAP_SNR")
    p["original_status"] = "MISSING" if x is None else "UNRESOLVED" if f else "TRIAL_ONLY"
    extra.sort()
    for q in extra:
        tag = ("CONCENTRATION" if q.endswith("CONCENTRATION") else
               "NO_MASS" if "MASS" in q else "NO_STOCHASTIC_VARIATION")
        f.append("supplemental/"+q+"/"+tag)
    return dict(p, flags=sorted(f), status="MISSING" if x is None else "UNRESOLVED" if f else "TRIAL_ONLY")

def comparison(k, values, diag):
    pts = {r: point(k, x, diag[r]) for r, x in zip(RUNS, values)}
    a, b = pts.values()
    sampled, missing = a["sampled"], None in values
    item = dict(pts, primary=sampled, sampled=sampled, kind=a["kind"], replication_checked=not missing)
    f = {r+"/"+q for r, p in pts.items() for q in p["flags"]}
    f.update(r+"/UNRESOLVED" for r, p in pts.items() if p["status"] == "UNRESOLVED")
    evidence = False
    if missing:
        f.add("MISSING")
    else:
        x, y = values
        diff, se = x-y, math.hypot(a["se"], b["se"])
        tol = 1e-10 * max(1., abs(x), abs(y))
        limit = tol + (4*se if sampled else 0.)
        item.update(difference=diff, combined_se=se, roundoff=tol, limit=limit,
                    discrepancy_se=abs(diff)/se if se else None)
        evidence = sampled and min(a["se"], b["se"]) > 0
        if sampled and not evidence: f.add("NO_STOCHASTIC_VARIATION")
        if abs(diff) > limit: f.add("REPLICA_DISCREPANCY" if sampled else "CORE_DISCREPANCY")
    status = "MISSING" if missing else "UNRESOLVED" if f else "TRIAL_ONLY"
    initial = {q for q in f if "/supplemental/" not in q and not q.endswith("/UNRESOLVED")}
    roots = [[a["source"], a["root"]]]
    if a["vacuum"] is not None:
        roots.append([a["vacuum"],0])
    item.update(original_status="MISSING" if missing else "UNRESOLVED" if initial else "TRIAL_ONLY",
                required_roots=roots,
                supplemental_flags=sorted(r+"/"+q for r,p in pts.items() for q in p["supplemental_flags"]))
    return dict(item, flags=sorted(f), status=status, stochastic_replication=evidence,
                evidence=dict(comparison_performed=not missing,
                              nonconstant_independent_spread=evidence,
                              within_replica_limit=None if missing else abs(diff)<=limit,
                              supplemental_pass=not any(p["supplemental_flags"] for p in pts.values()),
                              screened_stochastic_replication=evidence and not f,
                              certifies_physical_spectrum=False))

def build(*, omit=False):
    t = cutoff()
    runs = {k: windows(j, t, omit) for j, k in enumerate(JOBS)}
    af = dict(runs=runs, decisions={c: decision(runs, c) for c in ("J", "phi")})
    diag = {r: diagnostics(r == "drep") for r in RUNS}
    # Intentional sampled and deterministic disagreements in ORDER.
    values = ((-2., -2.0625), (-.125, None), (.5, 1.5), (.75, .8125),
              (1., 1.0625), (-1., -1.), (1., 1.125), (-.5, -.5))
    if omit:
        values = tuple(tuple(None if x is None else x*2 for x in row) for row in values)
    # Required seed labels only. Repeated hex digits are synthetic placeholders.
    direct = dict(schema="so3-direct/1", scope="independent_stream_comparison", pooled=False,
        interpretation="fixed_trial_subspaces_only", primary=list(ORDER[:5]), diagnostics=diag,
        seeds=dict(dmain=4122127301, drep=4122127302), raw_sha256=dict(dmain="a"*64, drep="b"*64),
        sources={"direct.py":"c"*64, "direct.json":"d"*64, "states.py":"e"*64},
        estimates={k: comparison(k, v, diag) for k, v in zip(ORDER, values, strict=True)})
    for d in diag.values():
        d["supplemental_flags"] = sorted(sum(d["flags_by_estimate"].values(), []))
    return dict(synthetic=True, af=af, direct=direct)
