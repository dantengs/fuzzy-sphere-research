"""terminal_guard.py — independent, read-only direct_join1 verification."""

import hashlib
import json
import math
import re
from functools import reduce
from operator import add

SEED = dict(dmain=4122127301, drep=4122127302)
CFG = dict(
    schema="so3-direct/1", problem="N12-contact-g1-projected-shell",
    n=12, g=1, streams=SEED, groups=64, draws_per_stratum=1536,
    uniform_fraction=.02, rank_cut=1e-9,
    depth=dict(vac=2, J=2, phi=2, T=1),
    min_snr=5., min_group_fraction=.5, max_group_share=.1,
    max_draw_share=.02, max_delete_se=.5, max_bias_se=.5,
    max_check_se=5., max_replica_se=4., roundoff=1e-10,
)
PRIMARY = "vac2 J2 phi2 S2 T1".split()
BASE = dict(vac1=None, J1="vac1", phi1="vac1", vac2=None,
            J2="vac2", phi2="vac2", S2="vac2", T1="vac1")
POINT = {p: [k for k in PRIMARY if k == p or BASE[k] == p]
         for p in PRIMARY}
CHANNEL = {p[:-1]: POINT[p] for p in PRIMARY if p != "S2"}
DISPLAY = dict(
    SAMPLED_CONCENTRATION="CONCENTRATION",
    NO_SAMPLED_MASS="NO_MASS",
    SAMPLED_MASS_LOST_ON_DELETION="NO_MASS",
    IDENTICAL_SIGNED_DELETIONS="NO_STOCHASTIC_VARIATION",
    NO_EMPIRICAL_DELETE_SPREAD="NO_STOCHASTIC_VARIATION",
)
LIMITS = "effective_groups max_group_share max_draw_share"
PROOF = ("moment_reduction all_group_deletions analytic_ritz signed_residuals "
         "rank_and_order bounded_weight_diagnostics reported_flags selection")
JOIN = ("proof_binding complete_seed_coverage distinct_seed_tuples "
        "raw_archives_and_arrays moments_and_screens "
        "rank_and_residual_presentation original_comparison "
        "supplemental_propagation final_integrity")


def need(condition):
    if not condition:
        raise ValueError


def wire(x):
    return json.dumps(x, allow_nan=False, sort_keys=True,
                      separators=(",", ":")).encode("utf8")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def same(x, y):
    need(wire(x) == wire(y))


def pick(x, names):
    return {k: x[k] for k in names.split()}


def hashes(x):
    need(all(type(h) is str and re.fullmatch("[0-9a-f]{64}", h)
             for h in x.values()))


def trim(x):
    if type(x) is dict:
        return {k: trim(v) for k, v in x.items()
                if k not in ("delete", "full_and_delete")}
    return [trim(v) for v in x] if type(x) is list else x


def prefix(k, flags):
    return [k + "/" + f for f in flags]


def vector(x):
    return [x["value"]] + x["delete"]


def flat(x):
    return len(set(x["delete"])) == 1


def mean64(z):
    # Eight accumulation lanes followed by a balanced reduction.
    t = [reduce(add, z[i::8]) for i in range(8)]
    u = [a + b for a, b in zip(t[::2], t[1::2])]
    return ((u[0] + u[1]) + (u[2] + u[3])) / 64


def stat(v, sampled):
    need(len(v) == 65 and all(type(y) is float and math.isfinite(y)
                              for y in v))
    f, d = v[0], v[1:]
    distances = [abs(y - f) for y in d]
    shift = max(distances)
    need(sampled or shift == 0.)
    center = d[0] if min(d) == max(d) else mean64(d)
    se = math.sqrt(63 * mean64([(y-center)*(y-center) for y in d]))
    bias = 63 * (center-f)
    bound = .5 * se + 1e-10 * max(1., abs(f))
    flags = [k for k, z in (("INFLUENCE", shift), ("BIAS", abs(bias)))
             if z > bound]
    return dict(value=f, se=se, jack_bias=bias, max_delete=shift,
                group=distances.index(shift), delete=d, flags=flags)


def concentrated(x):
    e, g, d = pick(x, LIMITS).values()
    need(all(type(t) is float for t in (e, g, d)))
    need(1-1e-10 <= e <= 64+1e-10 and 0 < g <= 1 and 0 <= d <= g+1e-12)
    return e < 32 or g > .10 or d > .02


def moment(x, sampled):
    r = stat(vector(x), sampled)
    r["abs_peers"] = mass = x["abs_peers"]
    need(type(mass) is float and mass >= 0)
    if not sampled:
        r.update(effective_groups=64., max_group_share=1/64,
                 max_draw_share=0.)
    if "sign" not in x:
        need(mass == 0 or sampled)
        r["flags"].append("NO_MASS")
        r["sampled"] = sampled
        return r
    need(mass > 0)
    z = r["sign"] = stat(vector(x["sign"]), sampled)
    need(z["value"] == r["value"]/mass)
    need(all(abs(t) <= 1+2e-10 for t in vector(z)))
    if sampled:
        r.update(pick(x, LIMITS))
        if concentrated(r):
            r["flags"].append("CONCENTRATION")
    if z["flags"] or any(abs(t["value"]) <= 5*t["se"] for t in (r, z)):
        r["flags"].append("SIGN_OR_SNR")
    neg = [(1-t)/2 for t in vector(z)]
    r.update(negative_mass_fraction=neg[0], sampled=sampled,
             negative_mass=stat(neg, sampled))
    return r


def screens(block, name, shared):
    c, code = name.split("/")
    col = int(code[0]) + (3 if c == "T" else 0)
    one, two = block["1"], block["2"]
    need(set(block) == {"1", "2", "all"})
    flags = []
    for level, s in block.items():
        live, a, v = (s[k] for k in ("left_support", "absolute", "signed"))
        need(type(live) is bool and type(a) is type(v) is float and a >= 0)
        if level == "all":
            need(live == (one["left_support"] or two["left_support"]))
            for k in ("signed", "absolute"):
                need(abs(s[k]-one[k]-two[k]) <= 8*math.ulp(a))
        else:
            key = (c == "J", col, level)
            need(shared.setdefault(key, live) == live)
            need(not (level == "2" and col in (1, 3) and live))
        codes = []
        if s["status"] == "OBSERVED":
            fields = ("left_support signed absolute flags status sign "
                      "negative_mass_fraction max_draw max_group " + LIMITS)
            need(live and set(s) == set(fields.split()))
            l, g, d = s["max_draw"]
            need(all(type(i) is int for i in (l, g, d, s["max_group"])))
            need(0 <= s["max_group"] < 64 and 0 <= g < 64 and 0 <= d < 1536)
            need(l in (1, 2) and level in (str(l), "all"))
            same(s["max_draw"], block[str(l)]["max_draw"])
            z = s["sign"]
            need(type(z) is float and abs(z) <= 1+1e-10)
            need(abs(v-z*a) <= 4*math.ulp(a))
            same(s["negative_mass_fraction"], (1-z)/2)
            if concentrated(s):
                codes.append("SAMPLED_CONCENTRATION")
            # The authenticated proof retains the long-double decision.
            if "SAMPLED_MASS_LOST_ON_DELETION" in s["flags"]:
                need(s["max_group_share"] == 1.)
                codes.append("SAMPLED_MASS_LOST_ON_DELETION")
        else:
            need(a == v == 0 and len(s) == 5)
            same(s["status"], "NO_OBSERVED_MASS" if live else "STRUCTURAL_ZERO")
            if live:
                codes.append("NO_SAMPLED_MASS")
        same(s["flags"], codes)
        flags.extend(prefix(name+"/"+level, codes))
    need((block["all"]["status"] == "OBSERVED") ==
         any(t["status"] == "OBSERVED" for t in (one, two)))
    return flags


def table(label, m, metric, roots):
    c, n = label[:-1], int(label[-1])
    sampled = label in PRIMARY
    order = ("00 01 11".split() if c == "T"
             else "00 01 02 12 22".split()[:2*n+1])
    rows = [list(row) for row in zip(*(vector(m[k]) for k in order))]
    invalid = [min(row[:2*n:2]) <= 0 for row in rows]
    need(len(metric) == 65)
    for bad, eig in zip(invalid, metric):
        need(len(eig) == (0 if bad else n) and eig == sorted(eig))
        need(all(type(x) is float and math.isfinite(x) for x in eig))
    ranks = [sum(v > 1e-9*e[-1] for v in e) for e in metric]
    ok = min(ranks) == n
    keys = list(m) if n == 2 else order
    why = [k+"/"+f for k in keys for f in m[k]["flags"]]
    if not ok:
        why.append("RANK_LOSS")
    if any(invalid):
        why.append("NONPOSITIVE_METRIC_DIAGONAL")
    t = dict(depth=n, channel=c, sampled=sampled, order=order,
             ranks=ranks, metric=metric, invalid_diagonal=invalid,
             available=ok, flags=sorted(why), full_and_delete=rows)
    view = pick(t, "channel depth sampled order available flags")
    view.update(full_rank=ranks[0], minimum_rank=min(ranks),
                full_metric=metric[0], invalid_full=invalid[0],
                missing_groups=[i for i, r in enumerate(ranks[1:]) if r != n],
                invalid_groups=[i for i, v in enumerate(invalid[1:]) if v])
    need(len(roots) == (n if ok else 0))
    full, shown = [], []
    for i, root in enumerate(roots):
        e, q = (stat(vector(root[k]), sampled)
                for k in ("energy", "residual2"))
        if i:
            need(all(a <= b for a, b in
                     zip(vector(full[0]["energy"]), vector(e))))
        vals = vector(q)
        ids = [j for j, x in enumerate(vals[1:]) if x < 0]
        norm = None if min(vals) < 0 else stat(list(map(math.sqrt, vals)), sampled)
        f = why + prefix("energy", e["flags"]) + prefix("residual2", q["flags"])
        f += (["NEGATIVE_RESIDUAL2"] if norm is None
              else prefix("residual", norm["flags"]))
        full.append(dict(index=i, energy=e, residual2=q, residual=norm,
                         negative_full=vals[0] < 0, negative_groups=ids,
                         flags=sorted(f)))
        low = min(vals[1:])
        shown.append(dict(trim(full[-1]), minimum_deleted_residual2=low,
                          minimum_deleted_residual2_group=vals[1:].index(low),
                          norm_available=norm is not None))
    return t, full, view, shown


def required(k):
    source = ["vac2", 1] if k == "S2" else [k, 0]
    return [source] + ([[BASE[k], 0]] if BASE[k] else [])


def point(k, tables, roots):
    req = required(k)
    sampled = k in PRIMARY
    kind = ("ordered_scalar_ritz_separation" if k == "S2"
            else "trial_gap" if BASE[k] else "energy")
    r = dict(primary=sampled, source=req[0][0], root=req[0][1],
             vacuum=BASE[k], sampled=sampled, kind=kind,
             replication_checked=False)
    energies, reasons = [], []
    for key, i in req:
        tag = f"{key}[{i}]"
        if roots[key]:
            root = roots[key][i]
            energies.append(vector(root["energy"]))
            reasons.extend(prefix(tag, root["flags"]))
        else:
            reasons.extend(prefix(tag, tables[key]["flags"]+["MISSING"]))
    if len(energies) != len(req):
        return dict(r, status="MISSING", flags=sorted(reasons))
    values = [x-y for x, y in zip(*energies)] if BASE[k] else energies[0]
    r.update(stat(values, sampled))
    reasons.extend(prefix("estimate", r["flags"]))
    if BASE[k] and values[0] <= 0:
        reasons.append("NONPOSITIVE_GAP")
    if BASE[k] and values[0] <= 5*r["se"]:
        reasons.append("GAP_SNR")
    if sampled and not r["se"]:
        reasons.append("NO_STOCHASTIC_VARIATION")
    r.update(flags=sorted(reasons),
             status="UNRESOLVED" if reasons else "TRIAL_ONLY")
    return r


def analysis(x, proof, shared):
    m, tables, roots, tv, rv = {}, {}, {}, {}, {}
    portion = proof["sampled_portion"]
    extra, signed, ratios = [], [], []
    for c in ("vac", "phi", "T", "J"):
        mm = m[c] = {}
        for key in ("00 01 11" if c == "T" else "00 01 02 11 12 22").split():
            sampled = c == "T" or key[0] != "0"
            item = mm[key] = moment(x["moments"][c][key], sampled)
            if sampled:
                name = c+"/"+key
                extra.extend(screens(portion[name], name, shared))
                if flat(item):
                    signed.append(name)
                    if "sign" in item:
                        extra.append(name+"/IDENTICAL_SIGNED_DELETIONS")
                if "sign" in item and flat(item["sign"]):
                    ratios.append(name)
        if c != "T":
            a, b = vector(mm["11"]), vector(mm["02"])
            test = mm["11_minus_02"] = stat([v-w for v, w in zip(a, b)], True)
            tol = 1e-10*max(1., abs(a[0]), abs(b[0]))
            test.update(tolerance=tol, limit=5*test["se"]+tol)
            if abs(test["value"]) > test["limit"]:
                test["flags"].append("INSERTION_IDENTITY")
        for i in range(1, CFG["depth"][c]+1):
            k = c+str(i)
            tables[k], roots[k], tv[k], rv[k] = table(
                k, mm, x["tables"][k]["metric"], x["roots"][k])
    need(len(portion) == 12 and shared[True, 1, "1"] and shared[True, 2, "2"])
    need((shared[False, 1, "1"] or shared[False, 3, "1"]) and
         (shared[False, 2, "2"] or shared[False, 4, "2"]))
    points = {k: point(k, tables, roots) for k in BASE}
    extra.extend(k+"/NO_EMPIRICAL_DELETE_SPREAD" for k in PRIMARY
                 if "delete" in points[k] and flat(points[k]))
    same(proof["supplemental_flags"], sorted(extra))
    same(proof["constant_sign_deletions"], sorted(ratios))
    mapped = {k: [] for k in BASE}
    for f in sorted(extra):
        origin = f.split("/")[0]
        for k in (POINT if origin in PRIMARY else CHANNEL)[origin]:
            mapped[k].append(f)
    result = dict(schema=CFG["schema"], scope="single_stream", groups=64,
                  unit=23, primary=PRIMARY, moments=m, tables=tables,
                  roots=roots, estimates=points)
    diag = pick(proof, "sampled_portion supplemental_flags "
                "constant_sign_deletions rounding checks replayed core_replayed")
    diag.update(groups=64, draws_per_stratum=1536, unit=23,
                moments=trim(m), tables=tv, roots=rv,
                flags_by_estimate=mapped,
                constant_signed_deletions=sorted(signed))
    return result, diag


def stream(job, rec, src, shared):
    s, p, seed = rec["source_summary"], rec["audit_record"], SEED[job]
    same(rec, dict(pick(rec, "source_summary audit_record raw summary proof"),
                   seed=seed, groups=64))
    same(sha(wire(p)+b"\n"), rec["proof"])
    seeds = {f+str(i): [[seed, 12, n, i, g] for g in range(64)]
             for n, f in enumerate("fj") for i in (1, 2)}
    expected = dict(
        schema="so3-direct-independent-audit/1", status="PASS",
        phase="COMPLETE", label=job, scope="single_stream_raw_and_statistics",
        seeds=seeds, replayed=dict.fromkeys(seeds, 64),
        core_replayed=dict(f=1, j=24),
        producer_node_binding="dispatcher_receipt_required",
        certifies_physical_spectrum=False, summary_sha256=rec["summary"],
        raw_sha256=rec["raw"], sources=src["producer"],
        validator_sha256=src["validator"], configuration_sha256=sha(wire(CFG)),
        checks=dict.fromkeys(PROOF.split(), True), verification_only=True,
    )
    same(p, dict(expected, **pick(
        p, "node slurm_node slurm_job_id array_sha256 sampled_portion "
           "supplemental_flags constant_sign_deletions rounding")))
    for k in ("node", "slurm_node", "slurm_job_id"):
        need(p[k] is None or (type(p[k]) is str and bool(p[k])))
    bounds = dict(rank_boundary=195, root_cluster=195,
                  residual_near_zero=650, false_positive_se=0)
    need(p["rounding"].keys() == bounds.keys())
    need(all(type(x) is int and 0 <= x <= bounds[k]
             for k, x in p["rounding"].items()))
    threads = pick(s["threads"], "OMP_NUM_THREADS OPENBLAS_NUM_THREADS "
                   "MKL_NUM_THREADS NUMBA_NUM_THREADS SLURM_CPUS_PER_TASK")
    need(list(threads.values())[:4] == ["1"]*4)
    need(threads["SLURM_CPUS_PER_TASK"] in (None, "1"))

    # Rebuild original producer insertion order, lost in the sorted join.
    m = dict(schema=CFG["schema"], label=job, seed=seed, config=CFG,
             status="COMPLETE", versions=["3.9.25", "2.0.2", "1.13.1", "0.60.0"],
             threads=threads, sources=pick(src["producer"],
                                           "direct.py direct.json states.py"),
             rng=dict(generator="PCG64DXSM",
                      key="seed n current level group".split()))
    shapes = {}
    for f, core, w in (("f", 1, 15), ("j", 24, 6)):
        sizes = s[f]["sizes"]
        need(len(sizes) == 3 and sizes[0] == core)
        need(all(type(i) is int and i > 0 for i in sizes))
        m[f] = dict(sizes=sizes, completed=[64, 64], replayed=True)
        for i in range(3):
            key = f+str(i)
            axis = [64, 1536] if i else [core]
            shapes[key+"keys"] = [axis, "<i8"]
            if i:
                shapes[key+"p"] = [axis, "<f8"]
            shapes[key] = [axis+[2, w], "<f8"]
    need(p["array_sha256"].keys() == shapes.keys())
    hashes(p["array_sha256"])
    m["raw"] = dict(file="raw.npz", sha256=rec["raw"], arrays=shapes)
    m["analysis"], diag = analysis(s["analysis"], p, shared)
    diag["partition"] = pick(m, "f j")
    same(m, s)
    same(sha((json.dumps(m, allow_nan=False)+"\n").encode("utf8")),
         rec["summary"])
    return m["analysis"]["estimates"], diag


def compare(k, pts, diag):
    x, y = pts["dmain"], pts["drep"]
    sampled = k in PRIMARY
    flags = {j+"/"+f for j, t in pts.items() for f in t["flags"]}
    checked = all(t["status"] != "MISSING" for t in pts.values())
    varied = checked and sampled and all(
        t["se"] > 0 and not flat(t) for t in pts.values())
    row = dict(pts, primary=sampled, sampled=sampled, kind=x["kind"],
               replication_checked=checked, stochastic_replication=varied)
    within = None
    if checked:
        flags.update(j+"/UNRESOLVED" for j, t in pts.items()
                     if t["status"] == "UNRESOLVED")
        diff = x["value"]-y["value"]
        se = math.hypot(x["se"], y["se"])
        floor = 1e-10*max(1., abs(x["value"]), abs(y["value"]))
        need(sampled or se == 0.)
        limit = 4*se+floor if sampled else floor
        within = abs(diff) <= limit
        if sampled and not varied:
            flags.add("NO_STOCHASTIC_VARIATION")
        if not within:
            flags.add("REPLICA_DISCREPANCY" if sampled else "CORE_DISCREPANCY")
        row.update(difference=diff, combined_se=se, roundoff=floor,
                   limit=limit, discrepancy_se=abs(diff)/se if se else None)
    else:
        flags.add("MISSING")
    row.update(flags=sorted(flags), status=(
        "MISSING" if not checked else "UNRESOLVED" if flags else "TRIAL_ONLY"))
    final = dict(row, required_roots=required(k), original_status=row["status"])
    additions = []
    for j, t in pts.items():
        new = diag[j]["flags_by_estimate"][k]
        additions.extend(prefix(j, new))
        tags = ["supplemental/"+f+"/"+DISPLAY[f.split("/")[-1]] for f in new]
        flags.update(prefix(j, tags))
        state = ("MISSING" if t["status"] == "MISSING"
                 else "UNRESOLVED" if t["flags"] or new else "TRIAL_ONLY")
        if state == "UNRESOLVED":
            flags.add(j+"/UNRESOLVED")
        final[j] = dict(t, flags=sorted(t["flags"]+tags),
                        original_status=t["status"], status=state,
                        supplemental_flags=new)
    final.update(flags=sorted(flags), supplemental_flags=sorted(additions),
                 status=("MISSING" if not checked
                         else "UNRESOLVED" if flags else "TRIAL_ONLY"))
    final["evidence"] = dict(
        comparison_performed=checked, nonconstant_independent_spread=varied,
        within_replica_limit=within, supplemental_pass=not additions,
        screened_stochastic_replication=varied and not flags,
        certifies_physical_spectrum=False,
    )
    return row, final


def verify(a, b):
    need(type(a) is dict and type(b) is dict)
    streams, src = a["streams"], a["source_sha256"]
    need(streams.keys() == SEED.keys())
    need(set(src) == {"producer", "validator", "configuration", "join"})
    hashes(pick(src, "validator configuration join"))
    hashes(src["producer"])
    same(src["configuration"], sha(wire(CFG)))
    need(len(src["producer"]) == 3)
    inputs, points, diag, shared = {}, {}, {}, {}
    original, final = {}, {}
    for j in SEED:
        r = streams[j]
        hashes(pick(r, "summary proof raw"))
        inputs[j] = {"raw.npz": r["raw"], "summary.json": r["summary"]}
        inputs["proof_"+j] = {"audit.json": r["proof"]}
        points[j], diag[j] = stream(j, r, src, shared)
    same(diag["dmain"]["partition"], diag["drep"]["partition"])
    for field in ("summary", "raw", "proof"):
        need(streams["dmain"][field] != streams["drep"][field])
    for k in BASE:
        original[k], final[k] = compare(
            k, {j: points[j][k] for j in SEED}, diag)
    before = dict(
        schema=CFG["schema"], scope="independent_stream_comparison",
        primary=PRIMARY, sources=src["producer"],
        raw_sha256={j: streams[j]["raw"] for j in SEED},
        seeds=SEED, pooled=False, estimates=original,
        interpretation="fixed_trial_subspaces_only",
    )
    rules = dict(
        schema="so3-direct-supplement/1", channel_dependencies=CHANNEL,
        estimate_dependencies=POINT, display_categories=DISPLAY,
        constant_sign_is_diagnostic_only=True,
        demotion="TRIAL_ONLY_to_UNRESOLVED_only",
        thresholds=pick(CFG, "min_group_fraction max_group_share max_draw_share"),
    )
    same(b, dict(before, estimates=final, original_comparison=trim(before),
                 diagnostics=diag, supplemental_rules=rules))
    same(a, dict(
        schema="so3-direct-join-audit/1", verified=True, streams=streams,
        certifies_physical_spectrum=False, scheduler_binding="dispatcher_receipts",
        input_sha256=inputs, source_sha256=src,
        original_comparison=before,
        original_comparison_sha256=sha(wire(before)),
        checks=dict.fromkeys(JOIN.split(), True),
        sha256=sha(wire(b)+b"\n"), phase="COMPLETE",
    ))


def check(a, b):
    try:
        verify(a, b)
        return True
    except Exception:
        pass
    raise ValueError
