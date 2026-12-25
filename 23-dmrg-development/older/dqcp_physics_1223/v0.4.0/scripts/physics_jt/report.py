"""Offline audit and paired timing for J/T trials. No support for optimization."""
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

from labels import impurities


def load(path):
    return json.loads(path.read_text())


def check(flag, msg):
    if not flag:
        raise ValueError(msg)


def write(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def check_design(point, rep, role, variant, ident, records):
    """Audit the predeclared parameters independently of the solver's parser."""
    cfg = ident["config"]
    n = cfg["N"]
    start = {6:1260702, 7:2867000, 8:2868000, 10:1300702}[n]
    seed = start + {"J":101, "T":102}[role] + 1000*int(rep)
    penalty = 0. if role == "J" else (1. if variant in ("soft","both","angular") else 8.)
    eta = {"J":1./4, "T":1./6}[role] if variant == "angular" else 0.
    dims = {6:[256,1200], 7:[384,864,1944,2916], 8:[512,1536,3456,5184], 10:[1000]}[n]
    if point == "cap7":
        dims = dims[:-1]
    ns = 12 if n == 10 else (4 if variant in ("short","both","angular") else 8)
    check(cfg["seed"] == seed and cfg["dims"] == dims and cfg["sweeps"] == ns
          and cfg["threads"] == {6:2, 7:4, 8:8, 10:8}[n]
          and ident["per_block"] == (2 if n in (7, 8) else 1)
          and ident["C2_penalty"] == penalty and ident.get("L2_penalty", 0.) == eta,
          "schedule, seed, thread count or penalty changed")
    for i, row in enumerate(records):
        final = i == len(dims)
        noise = [1.e-5,1.e-6] if i == 0 else [1.e-7,0.]
        check(row["final"] == final and row["M"] == dims[min(i, len(dims)-1)]
              and row["noises"] == ([0.,0.] if final else noise + [0.]*(ns-2))
              and row["gram_error"] < 1.e-8, "stage or normalization mismatch")


def timings(log, records, n):
    """Adapt profile_scan and tests/local_eigs_report.open_profile for variable N/M.

    A J/T run has a STAGE record at every checkpoint, but no phase_marks or full.rss.
    Tdav has only 0.01 s resolution. Compare it with the finer sweep Teig timer.
    """
    segments = re.split(r"(?m)^STAGE ", log)
    check(len(segments) == 1+len(records), "incomplete timing stages")
    result = []
    for text, row in zip(segments, records):
        sweeps = len(row["noises"])
        bonds = [(int(b),int(d),float(t)) for b,d,t in re.findall(
            r"Site\s*=\s*(\d+)-.*?Ndav\s*=\s*(\d+).*?Tdav\s*=\s*([\d.]+)", text)]
        width = 2*n - 1
        check(len(bonds) == width*sweeps
              and all(b == (i%width if i//width%2 == 0 else width-1-i%width)
                      for i,(b,_,_) in enumerate(bonds)), "incomplete or unordered bonds")
        central = [(b,d,t) for b,d,t in bonds if abs(b-n+1) <= 1]

        def timer(label, count=sweeps):
            times = re.findall(label+r"\s*=\s*([\d.]+)", text)
            check(len(times) == count, "incorrect timer count "+label)
            return round(sum(map(float, times)), 3)

        tdav = round(sum(t for _,_,t in bonds), 2)
        teig = timer("Teig")
        check(abs(tdav-teig) <= .005*len(bonds)+.001*sweeps, "inconsistent Davidson timers")
        result.append(dict(sweeps=sweeps, ndav=sum(d for _,d,_ in bonds),
                           max_ndav=max(d for _,d,_ in bonds), tdav_s=tdav,
                           central_ndav=sum(d for _,d,_ in central),
                           central_tdav_s=round(sum(t for _,_,t in central), 2),
                           init_s=timer("Time init sweep", 1), logged_s=timer("Time sweep"),
                           teff_s=timer("Teff"), teig_s=teig))
    return result


def audit(root, name, refs):
    folder = root/name
    point, rep, role, variant = name.split("-")
    data = load(folder/"result.json")
    records = data["records"]
    ident = data["identity"]
    stats = load(folder/"checked.json")
    cfg, target = ident["config"], ident["target"]
    n, g = cfg["N"], cfg["g"]
    timing = [load(root/(name+"."+mode+".time.json")) for mode in ("solve", "verify")]
    source = hashlib.sha256((root/"inputs.sha256").read_bytes()).hexdigest()
    expected_sector = {"J": [2,0,2], "T": [0,0,4]}[role]
    check(stats["identity"] == load(folder/"input.json") == ident and ident["run"] == name
          and ident["source"] == source and ident["sector"] == expected_sector
          and target == {"J": "current", "T": "stress"}[role], "wrong run/sector")
    check(all(x["job"] == stats["job"] and x["code"] == 0 for x in timing)
          and all(x["job"] == stats["job"] for x in records), "partial run")
    check(records[-1]["final"] and len(records) == 1+len(cfg["dims"]), "incomplete input")
    check_design(point, rep, role, variant, ident, records)
    expected = refs[n, g, role]
    m = stats["measured"]
    err = abs(m["H"] - expected)
    check(abs(m["H"]-records[-1]["energies"][0]) < 1e-8, name+" energy")
    strict = (max(m[k+"_residual"] for k in ("H","C2","L2")) < 1e-6
              and abs(m["L2"]-m["target_L2"]) < 1e-7
              and abs(m["C2"]-m["target_C2"]) < 1e-7)
    if n == 10:
        check(role == "T" and cfg["dims"] == [1000] and
              load(folder/"truncation.json")["strict_state_pass"] == strict, "incorrect pilot")
    else:
        check(err < 1e-8 and strict, name+" target or ED mismatch")
    if n == 6:
        fock = load(folder/"small.json")
        check(fock["abs_overlap"] > 1.-1e-8, name+" wrong state")
        for k in ("H","C2","L2"):
            check(max(abs(m[k]-fock[k]["mean"]), abs(m[k]-fock[k]["ed"]),
                      abs(m[k+"_residual"]-fock[k]["residual"])) < 1e-8, name+" Fock/QR")
    log = (root/"logs"/(name+".solve.out")).read_text()
    profiles = timings(log, records, n)
    totals = {k:(max if k == "max_ndav" else sum)(p[k] for p in profiles)
              for k in profiles[0]}
    solve, verify = timing
    tags = dict(batch=root.name, run=name, job=stats["job"], point=point, N=n, g=g,
                seed=cfg["seed"], rep=rep, role=role, variant=variant, lam=ident["C2_penalty"],
                eta=ident.get("L2_penalty", 0.), strict_state=strict, strict_energy=err < 1e-8)
    prefix = []
    accumulated = 0.
    for i, r in enumerate(records):
        accumulated += r["dmrg_s"] + r["measure_s"]
        l2, c2, energy = r["L2"][0], r["C2"][0], r["energies"][0]
        # QR certifies only the last checkpoint. Do not label a truncated prefix with its result.
        stage_tags = tags if r["final"] else dict(tags, strict_state=None, strict_energy=None)
        prefix.append(dict(**stage_tags, index=i, M=r["M"], used=r["used"], final=r["final"],
                           H=energy, diff=energy-expected, L2=l2, C2=c2,
                           dmrg_s=r["dmrg_s"], measure_s=r["measure_s"],
                           cumulative_s=accumulated, rss_kib=r["rss_kib"], **profiles[i],
                           **impurities(target, l2, c2)))
    prob = impurities(target, m["L2"], m["C2"], m["H_residual"])
    return dict(**tags, ED=expected, H=m["H"], H_err=err,
                drift=abs(m["H"]-records[-2]["energies"][0]),
                C2=m["C2"], L2=m["L2"], h_res=m["H_residual"],
                c_res=m["C2_residual"], l_res=m["L2_residual"],
                **totals,
                dmrg_s=sum(r["dmrg_s"] for r in records),
                solve_s=solve["elapsed_s"], verify_s=verify["elapsed_s"],
                total_s=sum(r["elapsed_s"] for r in timing),
                solve_kib=solve["peak_kib"], peak_kib=max(r["peak_kib"] for r in timing),
                **prob), prefix


def combinations(stages, scales):
    """Freeze E0 and ES at ED to isolate the effect of each paired JT truncation."""
    groups = {}
    for r in stages:
        key = tuple(r[k] for k in ("batch","point","N","g","rep","index","M","final"))
        values = groups.setdefault(key,{})
        check((r["role"],r["variant"]) not in values, "duplicate stage")
        values[r["role"],r["variant"]] = r
    rows = []
    for (batch,point,n,g,rep,idx,width,final), values in groups.items():
        mix = [("base","base","base"), ("soft","base","soft"),
               ("short","short","short"), ("both","short","both"),
               ("angular","angular","angular"), ("J_only","angular","both"),
               ("T_only","short","angular")]
        for variant, jkey, tkey in mix:
            t, j = values.get(("T",tkey)), values.get(("J",jkey))
            if j and t:
                e0, ej, et, es = scales[n,g]
                delta_s = 2*(es-e0)/(ej-e0)
                delta_t = 2*(et-e0)/(ej-e0)
                jt = 2*t["diff"]-3*j["diff"]
                ds = -delta_s*j["diff"]/(j["H"]-e0)
                dt = (jt-(delta_t-3)*j["diff"])/(j["H"]-e0)
                check(abs(ds+delta_s-2*(es-e0)/(j["H"]-e0)) < 1e-12
                      and abs(dt+delta_t-2*(t["H"]-e0)/(j["H"]-e0)) < 1e-12,
                      "gap convention")
                rows.append(dict(batch=batch, point=point, N=n, g=g, rep=rep, index=idx,
                                 M=width, final=final, variant=variant, J=j["run"], T=t["run"],
                                 J_err=j["diff"], T_err=t["diff"], JT_contribution=jt,
                                 J_L2=j["L2"], T_L2=t["L2"], J_C2=j["C2"], T_C2=t["C2"],
                                 cumulative_s=j["cumulative_s"] + t["cumulative_s"],
                                 rss_kib=max(j["rss_kib"], t["rss_kib"]),
                                 Delta_S_ED=delta_s, Delta_T_ED=delta_t, J_only_DS=ds, JT_DT=dt))
    return rows


def summary(observations):
    groups = {}
    for row in observations:
        key = tuple(row[k] for k in ("batch","point","N","g","role","variant"))
        groups.setdefault(key,[]).append(row)
    means = ("ndav","central_ndav","tdav_s","central_tdav_s","teig_s","teff_s",
             "init_s","logged_s","dmrg_s","solve_s","verify_s","total_s")
    maxima = ("H_err","drift","h_res","c_res","l_res","peak_kib","solve_kib")
    return [dict(batch=b, point=p, N=n, g=g, role=r, variant=v, count=len(rs),
                 **{"avg_"+k:sum(s[k] for s in rs)/len(rs) for k in means},
                 **{"max_"+k:max(s[k] for s in rs) for k in maxima})
            for (b,p,n,g,r,v),rs in groups.items()]


def main(workdir, references, batches, out):
    refs, scales = {}, {}
    with references.open() as f:
        for line in csv.DictReader(f):
            scales[int(line["N"]),float(line["g"])] = [
                float(line[k]) for k in ("E0","E_J","E_stress","E_S")]
            for k, key in (("J","E_J"), ("T","E_stress")):
                refs[int(line["N"]),float(line["g"]),k] = float(line[key])
    public = references.parent.parent/"n10_jt"/"levels.csv"
    if public.is_file():
        with public.open() as f:
            row, = [r for r in csv.DictReader(f) if r["N"] == "10"
                    and r["state"] == "T_munu" and float(r["g"]) == .9437]
        refs[10,.9437,"T"] = float(row["E_ed"])
    control = load(workdir/"floor03"/"floor-original.json")
    refs[6,control["g"],"T"] = control["8"]["H"]
    observations, stages = [], []
    for batch in batches:
        root = workdir/batch
        complete = set(p.parent.name for p in root.glob("*/checked.json"))
        expected = set(p.parent.name for p in root.glob("*/input.json"))
        check(complete and complete == expected, batch+" missing checks")
        for name in sorted(complete):
            final, history = audit(root, name, refs)
            observations.append(final)
            stages.extend(history)
    out.mkdir(exist_ok=False)
    write(out/"observations.csv", observations)
    write(out/"stages.csv", stages)
    write(out/"summary.csv", summary(observations))
    pairs = combinations(stages, scales)
    if pairs:
        write(out/"jt_errors.csv", pairs)
    print("AUDITED", len(observations), len(stages), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[4:], Path(sys.argv[3]))
