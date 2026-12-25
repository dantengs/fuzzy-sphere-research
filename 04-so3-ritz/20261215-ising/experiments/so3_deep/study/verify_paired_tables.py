"""Independent paired-table verifier. Run after verify_extra.py passes.

python -I -B -S experiments/so3_deep/study/verify_paired_tables.py paired1 <authenticated-archive-sha256>
"""
import csv
import hashlib
import io
import json
import math
import stat
import sys
import warnings
import zipfile
from decimal import Decimal, getcontext
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path.cwd()
HOME = "experiments/so3_deep/paired/"
OUT = "scratch/so3_paired/paired1/"
TITLE = "Paired-results.zip"
CUTS = (1e-8, 1e-7, 1e-9)
GRID = [(d, c) for c in CUTS for d in range(1, 9)]
PRIMARY = (8, CUTS[0], "joint", "pooled")
SPECS = [(d, c, m, "pooled") for m in ("joint", "fixed")
         for d, c in GRID]
SPECS += [(*PRIMARY[:3], b) for b in ("first", "second")]
GROUPS = (("qc_check3", [3, 4]), ("qd_check1", [5, 6]),
          ("qe_check1", [7, 8]), ("qf_check1", [9, 10, 11, 12]))
IDS = [f"seed{s}.g{i:03d}" for s in (492017263, 859133679)
       for i in range(64)]
BATCH = {"pooled": IDS, "first": IDS[:64], "second": IDS[64:]}
FIELDS = "E0 ES EJ s j DeltaS_J".split()
EXTRA = "gap_correlation delta_se separate_sector_se no_covariance_se".split()
COV = [(0, 0, "00"), (0, 1, "0S"), (0, 2, "0J"),
       (1, 2, "SJ"), (3, 4, "sj")]
HEADER = ("N depth cut mode batch main resolved flags batch_status "
          "accepted reported reported_se replica_z rank_S rank_J "
          "blocks failed_blocks").split()
HEADER += [p + k for k in FIELDS for p in ("", "se_", "bias_")]
HEADER += ["cov_" + k for _, _, k in COV] + EXTRA
HEADER += ["fieller", "limit1", "limit2"]
HEADER += ["pop_" + k for k in FIELDS]
HEADER += "pop_rank_S pop_rank_J pop_flags delta_minus_pop offset_sigma".split()
DHEADER = "N group rank_S rank_J flags".split() + FIELDS
Z = 1.959963984540054
RT = Q(1, 1 << 43)
EPS = Q(1, 1 << 63)
FP = 512 * EPS
# The raw extended-precision decisions have already been independently
# replayed on the cluster. Track any last-bit ambiguity in the independent
# rational check without silently overriding those decisions.
ROUNDING=[]
CONTEXT=()


def ambiguous(tag, inside):
    assert inside
    ROUNDING.append((*CONTEXT, tag))


def sha(b):
    return hashlib.sha256(b).hexdigest()


def canon(obj):
    return json.dumps(obj, allow_nan=False, sort_keys=True,
                      separators=(",", ":")).encode("ascii")


def parse(b):
    def unique(pairs):
        obj = dict(pairs)
        assert len(obj) == len(pairs)
        return obj
    obj = json.loads(b.decode("utf-8"), object_pairs_hook=unique)
    canon(obj)
    return obj


def local(name):
    p = ROOT
    for component in name.split("/"):
        assert component not in ("", ".", "..")
        p = p / component
        s = p.lstat()
        assert not stat.S_ISLNK(s.st_mode)
        assert not getattr(s, "st_file_attributes", 0) & 1024
    assert stat.S_ISREG(s.st_mode)
    return p.read_bytes()


def number(x):
    assert type(x) is float and math.isfinite(x)
    return Q(x)


def near(x, y, pad=0):
    assert abs(number(x) - y) <= RT * abs(y) + pad


def root(x):
    assert x >= 0
    return Q((Decimal(x.numerator) / Decimal(x.denominator)).sqrt())


def check_se(x, variance, scale=0):
    v = number(x)
    assert v >= 0 and variance >= 0
    assert abs(v*v - variance) <= 2*RT*variance + FP*scale


def extended(x):
    """Round an exact rational to 64 binary significant bits."""
    if not x:
        return Q(0)
    e = abs(x.numerator).bit_length() - x.denominator.bit_length()
    unit = Q(2)**e
    unit /= 1 << (63 if abs(x) >= unit else 64)
    return round(x / unit) * unit


def suffix(y):
    e0, es, ej = map(number, y[:3])
    s, j = extended(es-e0), extended(ej-e0)
    r = float(extended(2*s/j)) if s > 0 and j > 0 else None
    return [float(s), float(j), r]


def solver_flags(k, rank, energy, flags, edge=None):
    if not rank:
        return [k + "_ZERO_METRIC"]
    if edge is None:
        edge = k + "_METRIC_EDGE" in flags
    negative = (energy < -1e-7 if energy is not None
                else k + "_NEGATIVE_ENERGY" in flags)
    return ([k + "_METRIC_EDGE"] if edge else []) + (
        [k + "_NEGATIVE_ENERGY"] if negative else [])


def point(p, widths, base=None, known=None, fixed=False):
    assert set(p) == ({"values", "ranks", "flags"} |
                      ({"id"} if base is not None else set()))
    ranks, y, flags = p["ranks"], p["values"], p["flags"]
    assert len(ranks) == 2
    assert all(type(r) is int and 0 <= r <= w
               for r, w in zip(ranks, widths))
    assert type(flags) is list and len(flags) == len(set(flags))
    missing = ranks[0] < 2 or ranks[1] < 1
    assert (y is None) == missing
    if y is not None:
        assert len(y) == 6 and canon(y[3:]) == canon(suffix(y))
    if fixed and base is not None:
        assert ranks == base["ranks"]
    expected = []
    for i, k in enumerate("SJ"):
        en = None if missing else y[2*i]
        edge = None
        if fixed and base is not None:
            edge = k + "_METRIC_EDGE" in base["flags"]
        expected += solver_flags(k, ranks[i], en, flags, edge)
    if known is not None:
        assert expected == known
    if missing:
        expected.append("MISSING")
    else:
        for i, k in enumerate("SJ", 3):
            if y[i] <= 0:
                expected.append(k + "_NONPOSITIVE")
    if base is not None and ranks != base["ranks"]:
        expected.append("RANK_CHANGED")
    assert flags == expected
    return y


def diagnostics(row, widths, full):
    d = row["diagnostics"]
    assert set(d) == {"flags", "available", "channels"}
    assert set(d["channels"]) == {"S", "J"}
    assert d["available"] is (full["values"] is not None)
    flags, spectral, energies = set(), [], []
    for i, k in enumerate("SJ"):
        t = d["channels"][k]
        a, e, rank = t["metric"], t["energy"], t["rank"]
        assert len(a) == widths[i] and a == sorted(a)
        assert all(type(v) is float for v in a + e)
        assert type(rank) is int and rank == full["ranks"][i]
        assert len(e) == min(rank, 3-i)
        bound = row["cut"] * a[-1]
        keep = sum(v > bound for v in a) if a[-1] > 0 else 0
        assert rank == keep
        edge = rank > 0 and any(abs(v-bound) <= .01*bound for v in a)
        spectral += solver_flags(k, rank, e[0] if e else None, [], edge)
        energies.extend(e[:2-i])
        assert number(t["asymmetry_z"]) >= 0
        if t["asymmetry_z"] > 8:
            flags.add(k + "_ASYMMETRY")
        if not rank:
            assert "threshold" not in t and "influence" not in t
            continue
        b = len(a)-rank
        near_indices = list(range(max(0, b-1), b+1))
        assert [v["index"] for v in t["threshold"]] == near_indices
        for v in t["threshold"]:
            delta = a[v["index"]] - bound
            assert v["delta"] == delta and number(v["se"]) >= 0
            if row["mode"] == "fixed":
                assert v["se"] == 0
            if abs(delta) <= 3*v["se"]:
                flags.add(k + "_RANK_MARGIN")
        influence = t["influence"]
        assert len(influence) == len(e)
        errors = [number(v["se"]) for v in influence]
        assert all(v >= 0 for v in errors)
        # Marginal errors bound the unknown error of a difference.
        forced = possible = False
        for h in range(1, len(e)):
            gap = Q(e[h]-e[h-1]) - Q(1e-9)
            x, y = errors[h-1:h+1]
            pad = RT*(abs(gap)+x+y+Q(1e-9))
            forced |= gap <= 0 or gap < 3*abs(x-y)-pad
            possible |= gap <= 3*(x+y)+pad
        tag = k + "_SEPARATION"
        present = tag in d["flags"]
        assert (not forced or present) and (not present or possible)
        if present:
            flags.add(tag)
    if d["available"]:
        assert canon(energies) == canon(full["values"][:3])
    assert d["flags"] == sorted(flags)
    return spectral, flags


def fieller(f, s, j, vs, vj, cross):
    assert set(f) == {"z", "quadratic", "kind", "limits"}
    assert f["z"] == Z
    q = Q(Z**2)
    a = j*j - q*vj
    b = 4*(q*cross - s*j)
    c = 4*(s*s - q*vs)
    ap = j*j + q*vj
    bp = 4*(abs(s*j) + q*root(vs*vj))
    cp = 4*(s*s + q*vs)
    assert len(f["quadratic"]) == 3
    for x, y, scale in zip(f["quadratic"], (a, b, c), (ap, bp, cp)):
        near(x, y, FP*scale)
    disc = b*b - 4*a*c
    dscale = 32*q*(j*j*vs + s*s*vj + q*vs*vj)
    qa,qb,qc=map(number,f["quadratic"])
    for label,raw,ideal,maxsize in zip("ABC",(qa,qb,qc),(a,b,c),(ap,bp,cp)):
        if (raw > 0)-(raw < 0) != (ideal > 0)-(ideal < 0):
            ambiguous("Fieller "+label,abs(ideal)<=FP*maxsize)
    if not qa:
        if not qb:
            kind = "EMPTY" if qc > 0 else "ALL"
        else:
            kind = "LEFT" if qb > 0 else "RIGHT"
    elif qa < 0:
        kind="ALL" if disc <= 0 else "DISJOINT"
        if kind != f["kind"]:
            ambiguous("Fieller D",abs(disc)<=FP*dscale)
            assert f["kind"] in ("ALL","DISJOINT")
            kind=f["kind"]
    else:
        if disc<0:
            ambiguous("Fieller near double root", abs(disc)<=FP*dscale)
        kind="BOUNDED"
    assert f["kind"] == kind
    limits = f["limits"]
    if kind in ("ALL", "EMPTY"):
        assert limits is None
        return kind
    assert len(limits) == (1 if not qa else 2)
    r = list(map(number, limits))
    # A small endpoint can be a subtraction of nearly equal terms.
    # |center| + radius = max(|lo|,|hi|). Propagate an absolute rounding
    # envelope through p(x+dx) rather than scaling by |x| alone. This
    # does not relax the simultaneous sum and width checks below.
    dx = 64*EPS*max(map(abs, r)) if qa else Q(0)
    for x in r:
        # Backward error of the original inequality at its boundary.
        scale = ap*x*x + bp*abs(x) + cp
        assert abs((a*x+b)*x+c) <= RT*scale + dx*(abs(2*a*x+b)+abs(a)*dx)
    if qa:
        lo, hi = r
        assert lo <= hi
        assert abs(a*(lo+hi)+b) <= RT*(ap*(abs(lo)+abs(hi))+bp)
        # Check both endpoints, including very narrow intervals.
        width = hi-lo
        span = abs(a)*width
        rounding = sum(Q(math.ulp(x)) for x in limits)
        pad = abs(a)*rounding + FP*ap*width
        assert abs(span*span-disc) <= FP*dscale + pad*(2*span+pad)
    return kind


def statistics(y, deleted, u, flags, archived):
    m = len(deleted)
    width = 6 if all(v[5] is not None for v in [y]+deleted) else 5
    assert u["fields"] == FIELDS[:width]
    expected_keys = {"fields", "se", "covariance", "bias", "streams",
                     "gap_correlation", "fieller"}
    if width == 6:
        expected_keys.update(EXTRA[1:])
    assert set(u) == expected_keys
    w = Q(m-1, m)
    center = list(map(number, y[:width]))
    cols = [list(map(number, col))
            for col in zip(*(v[:width] for v in deleted))]
    avg = [sum(col)/m for col in cols]
    dev = [[x-a for x in col] for col, a in zip(cols, avg)]
    bias = [(m-1)*(a-x) for a, x in zip(avg, center)]

    def inner(x, z):
        return w*sum(a*b for a, b in zip(x, z))

    v = [[inner(x, z) for z in dev] for x in dev]
    sd = [root(v[i][i]) for i in range(width)]
    assert len(u["se"]) == len(u["bias"]) == len(u["covariance"]) == width
    for i in range(width):
        check_se(u["se"][i], v[i][i])
        col = cols[i]
        den = max(x.denominator for x in col)
        exact_sum = sum(map(abs, col))*den < (1 << 64)
        pad = 0 if exact_sum else 4*EPS*m*(m-1)*max(map(abs, col))
        near(u["bias"][i], bias[i], pad)
        assert len(u["covariance"][i]) == width
        for h in range(width):
            near(u["covariance"][i][h], v[i][h], FP*sd[i]*sd[h])
    assert canon(u["streams"]) == canon({
        "patterns": {"n": m, "cov": u["covariance"], "bias": u["bias"]}})

    # Check the shared-vacuum identity separately. Account only for
    # actual rounding in the archived gap coordinates.
    err = {}
    for i in (1, 2):
        residual = [g-e+z for g, e, z in
                    zip(dev[i+2], dev[i], dev[0])]
        err[i] = root(inner(residual, residual))
    for i, h in ((1, 1), (1, 2), (2, 2)):
        projected = v[i][h] - v[i][0] - v[0][h] + v[0][0]
        pad = err[i]*sd[h+2]+err[h]*sd[i+2]+err[i]*err[h]
        assert abs(v[i+2][h+2]-projected) <= 2*pad

    s, j = center[3:5]
    vs, vj, cross = v[3][3], v[4][4], v[3][4]
    assert cross*cross <= vs*vj
    if vs and vj:
        near(u["gap_correlation"], cross/(sd[3]*sd[4]), FP)
    else:
        assert u["gap_correlation"] is None
    kind = fieller(u["fieller"], s, j, vs, vj, cross)
    if kind != "BOUNDED":
        flags.add("FIELLER_EMPTY" if kind == "EMPTY" else "FIELLER_UNBOUNDED")
    for pos,(x, var, k) in enumerate(((s, vs, "S"), (j, vj, "J")),3):
        tag=k+"_LOW_SIGNAL"
        weak=tag in archived
        err=number(u["se"][pos])
        if weak != (x <= 5*err):
            ambiguous(tag+" rounded",abs(x-5*err)<=5*Q(math.ulp(float(err))))
        if weak != (x <= 0 or x*x <= 25*var):
            ambiguous(tag+" rational",x>=0 and abs(x*x-25*var)<=RT*(x*x+25*var))
        if weak:
            flags.add(tag)
    if width == 5:
        return None

    assert s > 0 and j > 0
    a, b = 2/j, -2*s/(j*j)
    paired = [a*x+b*z for x, z in zip(dev[3], dev[4])]
    scalar = [a*x-(a+b)*z for x, z in zip(dev[1], dev[0])]
    independent = a*a*vs + b*b*vj
    separate = inner(scalar, scalar) + b*b*v[2][2]
    scale = (abs(a)+abs(b))**2*v[0][0] + a*a*v[1][1] + b*b*v[2][2]
    check_se(u["delta_se"], inner(paired, paired), independent)
    check_se(u["separate_sector_se"], separate, scale)
    check_se(u["no_covariance_se"], independent)
    if v[5][5] == 0:
        flags.add("NO_RATIO_SCATTER")
    excess = abs(bias[5])-Q(1e-12*max(1., abs(y[5])))
    flagged="RATIO_BIAS" in archived
    measured=abs(number(u["bias"][5]))-number(u["se"][5])/2-Q(1e-12*max(1.,abs(y[5])))
    if flagged != (measured>0):
        allowance=sum(Q(math.ulp(x)) for x in (u["bias"][5],u["se"][5]))
        ambiguous("ratio bias rounded",abs(measured)<=allowance)
    if flagged != (excess>0 and 4*excess*excess>v[5][5]):
        allowance=4*EPS*m*(m-1)*max(map(abs,cols[5]))+RT*(abs(bias[5])+sd[5])
        ambiguous("ratio bias rational",abs(excess-sd[5]/2)<=allowance)
    if flagged:
        flags.add("RATIO_BIAS")
    return {"value": y[5], "se": u["se"][5]} if not flags else None


def trial(n, spec, row):
    d, cut, mode, batch = spec
    assert type(row["n"]) is int and row["n"] == n
    assert type(row["depth"]) is int and type(row["cut"]) is float
    assert tuple(row[k] for k in ("depth", "cut", "mode", "batch")) == spec
    widths = (d*((n-1)//2), d)
    t = row["statistics"]
    assert set(t) == {"fields", "full", "deletions", "failures",
                      "estimate", "uncertainty", "accepted", "flags"}
    assert t["fields"] == FIELDS and set(t["deletions"]) == {"patterns"}
    full = t["full"]
    spectral, warnings_ = diagnostics(row, widths, full)
    y = point(full, widths, known=spectral)
    drops = t["deletions"]["patterns"]
    assert [r["id"] for r in drops] == BATCH[batch]
    flags = set(full["flags"])
    failed, values = [], []
    for r in drops:
        values.append(point(r, widths, full, fixed=mode == "fixed"))
        if r["flags"]:
            failed.append(["patterns", r["id"], r["flags"]])
            flags.update(r["flags"])
    assert t["failures"] == failed
    est = None
    if y is None or any(v is None for v in values):
        assert t["uncertainty"] is None
    else:
        est = statistics(y, values, t["uncertainty"], flags, t["flags"])
    assert t["flags"] == sorted(flags)
    assert t["accepted"] is (est is not None)
    assert canon(t["estimate"]) == canon(est)
    reasons = sorted(flags | warnings_)
    if est is not None and est["se"] <= 1e-10*max(1., abs(est["value"])):
        reasons.append("NUMERICAL_FLOOR")
    assert row["flags"] == reasons
    assert row["resolved"] is (not reasons and est is not None)
    return [r for p in [full]+drops for r in p["ranks"]]


def eligibility(rep, main, copies):
    reasons = main["flags"].copy()
    z = None
    if not all(r["resolved"] for r in copies):
        reasons.append("REPLICA_UNRESOLVED")
        assert rep["replicate_z"] is None
    else:
        a, b = [r["statistics"]["estimate"] for r in copies]
        diff = abs(number(a["value"])-number(b["value"]))
        variance = number(a["se"])**2 + number(b["se"])**2
        assert variance > 0
        near(rep["replicate_z"], diff/root(variance))
        z = rep["replicate_z"]
        replay=abs(a["value"]-b["value"])/math.hypot(a["se"], b["se"])
        if z!=replay:
            # Python versions may differ on the last hypot bit.
            ambiguous("replica hypot", abs(z-replay)<=2*math.ulp(replay))
        if (z > 4) != (diff*diff > 16*variance):
            ambiguous("replica comparison",abs(diff*diff-16*variance)<=
                      Q(1,1<<47)*(diff*diff+16*variance))
        if z > 4:
            reasons.append("REPLICA_DISAGREEMENT")
    accepted = main["resolved"] and not reasons
    report = main["statistics"]["estimate"] if accepted else None
    assert rep["reasons"] == reasons and rep["accepted"] is accepted
    assert canon(rep["report"]) == canon(report)
    return ["|".join(reasons), int(accepted),
            report["value"] if accepted else None,
            report["se"] if accepted else None, z]


def at(x, i):
    return x[i] if x is not None and i < len(x) else None


def partial(energy):
    e0, es, ej = energy
    if None not in energy:
        return energy + suffix(energy)
    result = energy.copy()
    for value in (es, ej):
        result.append(None if value is None or e0 is None
                      else float(extended(number(value)-number(e0))))
    return result+[None]


def population(n, spec, item):
    depth, cut = spec
    assert (item["depth"], item["cut"]) == spec
    assert set(item["channels"]) == {"S", "J"}
    ranks, flags, energy = [], [], []
    for i, k in enumerate("SJ"):
        ch = item["channels"][k]
        assert set(ch) == {"rank", "flags", "energy"}
        r, e = ch["rank"], ch["energy"]
        assert type(r) is int and 0 <= r <= depth*((n-1)//2 if not i else 1)
        assert len(e) == min(r, 3-i)
        assert all(type(x) is float and math.isfinite(x) for x in e)
        f = solver_flags(k, r, at(e, 0), ch["flags"])
        assert ch["flags"] == f
        ranks.append(r)
        flags.extend(f)
        energy.extend(at(e, h) for h in range(2-i))
    e0, es, ej = energy
    s, j, ratio = partial(energy)[3:]
    return energy + [s, j, ratio] + ranks + ["|".join(flags)]


def export(n, spec, r, result, pop):
    t = r["statistics"]
    full = t["full"]
    y = full["values"]
    if y is None:
        a, b = (r["diagnostics"]["channels"][k]["energy"] for k in "SJ")
        y = partial([at(a, 0), at(a, 1), at(b, 0)])
    u = t["uncertainty"] or {}
    primary = spec == PRIMARY
    row = [n, *spec, int(primary), int(r["resolved"]), "|".join(r["flags"])]
    row += result if primary else [None]*5
    drops = t["deletions"]["patterns"]
    row += full["ranks"] + [len(drops), len(t["failures"])]
    for i in range(6):
        row += [at(y, i), at(u.get("se"), i), at(u.get("bias"), i)]
    row += [u["covariance"][i][j] if u else None for i, j, _ in COV]
    row += [u.get(k) for k in EXTRA]
    f = u.get("fieller", {})
    row += [f.get("kind"), at(f.get("limits"), 0), at(f.get("limits"), 1)]
    x, ref, se = at(y, 5), pop[5], at(u.get("se"), 5)
    diff = x-ref if None not in (x, ref) else None
    offset = diff/se if diff is not None and se is not None and se > 0 else None
    if not r['resolved'] or (primary and result[1] == 0):
        offset = None
    return row + pop + [diff, offset]


def verify_size(n, rep, audit, tables):
    assert audit["n"] == rep["n"] == n
    assert sha(canon(rep)) == audit["report_sha256"]
    assert rep["checked_solves"] == {"S": 12644, "J": 12644}
    assert len(rep["rows"]) == 48 and len(rep["replicates"]) == 2
    rows = rep["rows"] + rep["replicates"]
    ranks = {}
    global CONTEXT
    for spec, row in zip(SPECS, rows):
        CONTEXT=(n,*spec)
        ranks[spec] = trial(n, spec, row)
    CONTEXT=(n,*PRIMARY)
    assert sum(len(v)//2-1 for v in ranks.values()) == 6272
    main = rows[SPECS.index(PRIMARY)]
    result = eligibility(rep, main, rep["replicates"])

    # Trial eligibility has already been decided without the control.
    assert len(audit["population"]) == len(GRID)
    controls = {spec: population(n, spec, item)
                for spec, item in zip(GRID, audit["population"])}
    for depth in range(1, 9):
        for mode in ("fixed", "joint", "control"):
            series = [controls[depth, c][6:8] if mode == "control"
                      else ranks[depth, c, mode, "pooled"]
                      for c in sorted(CUTS)]
            assert all(a >= b >= c for a, b, c in zip(*series))
    for spec, row in zip(SPECS, rows):
        rec = export(n, spec, row, result, controls[spec[:2]])
        tables["all.csv"].append(rec)
        if spec == PRIMARY:
            tables["main.csv"].append(rec)
            for p in row["statistics"]["deletions"]["patterns"]:
                tables["deletions.csv"].append(
                    [n, p["id"], *p["ranks"], "|".join(p["flags"])] +
                    [at(p["values"], i) for i in range(6)])


def check_csv(header, rows, count, archived, local_copy):
    assert len(rows) == count
    assert len(header) == len(set(header))
    assert all(len(r) == len(header) for r in rows)
    assert all(math.isfinite(x) for r in rows for x in r if type(x) is float)
    stream = io.StringIO(newline="")
    csv.writer(stream, lineterminator="\n").writerows([header]+rows)
    assert stream.getvalue().encode("utf-8-sig") == archived == local_copy


def verify():
    assert len(sys.argv)==3 and sys.argv[1]=="paired1"
    receipt_bytes = local(HOME + "paired1.json")
    receipt = parse(receipt_bytes)
    data = local(OUT + TITLE)
    assert receipt["schema"] == "so3-summary-receipt/1"
    assert receipt["study"] == "paired" and receipt["ticket"] == "paired1"
    assert receipt["archive"] == TITLE and receipt["sha256"] == sha(data)==sys.argv[2]
    tables = {"all.csv": [], "main.csv": [], "deletions.csv": []}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        names = z.namelist()
        assert len(names) == len(set(names)) == receipt["count"]
        raw_index = z.read("sources.json")
        assert sha(raw_index) == receipt["sources"]
        index = parse(raw_index)
        assert index["schema"] == "so3-summary-tables/1"
        assert index["family"] == "paired"
        assert names == sorted(set(index["files"]) | {"sources.json"})

        def read(name):
            b = z.read(name)
            assert sha(b) == index["files"][name]
            return b

        stages = parse(read("plan.json"))["stages"]
        assert len(index["groups"]) == 4
        seen, raw_names = set(), set()
        for (tag, sizes), group in zip(GROUPS, index["groups"]):
            assert group["stage"] == tag and group["sizes"] == sizes
            key, = stages[tag]["jobs"]
            assert group["raw"] == key
            jobs = stages[stages[tag]["source"]]["jobs"]
            proof = parse(read("evidence/proofs/"+tag+".json"))
            assert proof["verified"] is True and proof["stage"] == tag
            assert set(proof["jobs"]) == set(jobs) | {key}

            def raw(label):
                name = "raw/"+label+".json"
                assert name not in raw_names
                raw_names.add(name)
                b = read(name)
                assert sha(b) == proof["jobs"][label]["sha256"]
                return parse(b), sha(b)

            review, _ = raw(key)
            assert review["schema"] == "so3-paired-audit/1"
            assert review["verified"] is True and review["sizes"] == sizes
            members = review["assessments"]
            assert [r["n"] for r in members] == sizes
            assert (sha(canon(members)) == review["calibration"]
                    == proof["calibration"] == group["calibration"])
            assert set(review["inputs"]) == set(jobs)
            assert set(review["measurements"]) == set(jobs)
            reports = {}
            for label, job in jobs.items():
                doc, digest = raw(label)
                cfg = job["cases"]
                assert review["inputs"][label] == digest
                assert review["measurements"][label] == doc["measurements"]
                assert doc["label"] == label and doc["case"] == cfg
                assert doc["schema"] == "so3-paired/1"
                expected = cfg["sizes"] if cfg["kind"] == "sample" else []
                assert [r["n"] for r in doc["rows"]] == expected
                for rep in doc["rows"]:
                    n = rep["n"]
                    assert type(n) is int and n not in reports and n not in seen
                    reports[n] = rep
            assert sorted(reports) == sizes
            for n, member in zip(sizes, members):
                verify_size(n, reports[n], member, tables)
                seen.add(n)
        assert seen == set(range(3, 13))
        assert raw_names == {k for k in names if k.startswith("raw/")}
        for name, header, count in (("all.csv", HEADER, 500),
                                    ("main.csv", HEADER, 10),
                                    ("deletions.csv", DHEADER, 1280)):
            check_csv(header, tables[name], count, read(name), local(OUT+name))
    assert local(HOME+"paired1.json") == receipt_bytes
    assert sha(local(OUT+TITLE)) == receipt["sha256"]
    print("PASS paired1 sizes 10 rows 500 main 10 deletions 1280 "
          "synchronized_deletions 62720", "rounding_cases", len(ROUNDING),sha(canon(ROUNDING)))


if __name__ == "__main__":
    try:
        warnings.filterwarnings("ignore")
        if not (__debug__ and sys.flags.isolated and sys.flags.no_site
                and sys.dont_write_bytecode):
            raise RuntimeError()
        getcontext().prec = 90
        verify()
    except BaseException as exc:
        tb = exc.__traceback__
        lines = []
        while tb:
            if tb.tb_frame.f_code.co_filename == __file__:
                lines.append(tb.tb_lineno)
            tb = tb.tb_next
        print("BLOCKED", type(exc).__name__, *lines)
        sys.exit(1)
