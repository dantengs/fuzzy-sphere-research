"""Offline audit of short-search costs and accuracy, including the reused vacuum/S anchor."""
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"calibration"))
from budget import contributions, digest, need, read
from compare import check_ref
from fsdmrg.summarize import current_dimension
from resources import load, summarize, write_csv


def dump(file, data):
    with file.open("x",encoding="utf-8",newline="\n") as fd:
        json.dump(data,fd,indent=2,allow_nan=False)
        fd.write("\n")


def compare_caps(n,raw,batch):
    """Pair at the same g, compare short and original J/T schedules at matching nominal M."""
    pair,meta = read(raw/f"n{n}/a/report.json")["rows"][0], {}
    ref = (read(raw/"n6/ed.json")[0]["exact"] if n==6 else
           next(x for x in read(batch/"comparison.json")["ED_points"] if x["g"]==pair["g"]))
    rows = []
    for role in ("current","stress"):
        short = read(raw/f"n{n}/a"/role/"result.json")["rows"]
        long = read(batch/"lo"/f"N{n}-{role}"/"result.json")
        need(long["identity"]["config"]["g"]==pair["g"] and
             all(x["g"]==pair["g"] for x in short), "different anchors")
        for r in short:
            m = r["M"]
            old, = [x for x in long["records"] if x["M"]==m and not x["final"]]
            # Store the last observation of each block of two, four, or six sweeps.
            meta[m,role,"short"] = (r["sweeps"], r["energy"][0], r["L2"][0], r["C2"][0],
                                    sum(x["dmrg_s"] for x in short if x["M"]==m))
            meta[m,role,"long"] = (len(old["aux_sweeps"]), old["energies"][0],
                                   old["L2"][0],old["C2"][0],old["dmrg_s"])
    for m in sorted({key[0] for key in meta}):
        for name in ("short","long"):
            j,t = [meta[m,k,name] for k in ("current","stress")]
            e = dict(vacuum=pair["energy"][0],S=pair["energy"][1],current=j[1],stress=t[1])
            r = current_dimension(e,"stress")-3
            s = current_dimension(e)
            rows.append(dict(N=n,g=pair["g"],cap=m,schedule=name,sweeps_J=j[0],sweeps_T=t[0],
                             dmrg_s_sum=j[-1]+t[-1],J=j[1],T=t[1],L2_J=j[2],C2_J=j[3],
                             L2_T=t[2],C2_T=t[3],R=r,R_ED=ref["R"],dR=r-ref["R"],
                             Delta_S=s,dDelta_S=s-ref["Delta_S"]))
    return rows


def warm_prefixes(n, raw, root):
    """Change only the J and T stopping point, at the same g, M and vacuum/S."""
    from match import summary
    if n==6:
        refs = {row["phase"]:row["exact"] for row in read(raw/"n6/ed.json") if row["phase"]!="a"}
    else:
        path, = (root/"reference").glob("same-*/reference.toml")
        meta,values = check_ref(path,n,"same")
        refs = {"b":values[meta["g"]]}
    output = []
    for phase,ref in refs.items():
        folder = raw/f"n{n}"/phase
        report = read(folder/"report.json")
        pair = report["rows"][0]
        j,t = [read(folder/role/"result.json")["rows"] for role in ("current","stress")]
        need(pair["g"]==ref["g"] and all(r["g"]==ref["g"] for r in j+t),"mixed g")
        # Keep only common, actually measured prefixes. No reconstructed timings.
        for index,(a,b) in enumerate(zip(j,t)):
            need(a["sweeps"]==b["sweeps"]==2*(index+1) and a["M"]==b["M"], "unpaired prefix")
            obs = summary(ref["g"],*[[pair[k][0],a[k][0],b[k][0],pair[k][1]] for k in ("energy","slope")])
            need(obs["dF"]<0,"flat or reversed tangent")
            output.append(dict(N=n,phase=phase,g=ref["g"],M=a["M"],sweeps_per_role=a["sweeps"],
                               R=obs["R"],R_ED=ref["R"],Delta_S=obs["Delta_S"],Delta_S_ED=ref["Delta_S"],
                               forecast=obs["g"]-obs["F"]/obs["dF"],drift_J=a["drift"],drift_T=b["drift"],
                               cumulative_J_s=sum(r["dmrg_s"] for r in j[:index+1]),
                               cumulative_T_s=sum(r["dmrg_s"] for r in t[:index+1]),
                               budget_ok=a["stable"] and b["stable"]))
        if len(j)==len(t):
            need(obs==report["point"],"inconsistent final measurement")
    return output


def audit(n, base, root, fast, out):
    raw = root/"raw"
    batch = base/f"calibration_n{n}"/("raw" if n==6 else "dmrg")
    baseline = load(batch)
    prefix = "gs6" if n==6 else "g10"
    original = [x for x in baseline if x[0]["name"] in
                {f"{prefix}-{p}-{r}" for p in ("lo","hi","confirm") for r in ("pair","current","stress")}]
    anchor, = [x for x in original if x[0]["name"]==prefix+"-lo-pair"]
    need(len(original)==9,"incomplete reference schedule")
    jobs = [x for x in fast if x[0]["name"].startswith(f"fg{n}-") and x[0]["name"]!="fg6-c-check6"]
    by_job = {r[0]["job"]:r for r in jobs}
    prefix_solve = [x for x in jobs if x[0]["name"].endswith(("-pair","-current","-stress"))]
    summary = {"cold_three":summarize(original), "fast_new_jobs":summarize(jobs),
               "fast_new_solves":summarize(prefix_solve), "reused_anchor":summarize([anchor]),
               "fast_charged":summarize([anchor,*jobs]), "fast_charged_solves":summarize([anchor,*prefix_solve])}
    points,stages = [],[]
    prev = None
    spent,baseline_sweeps = [],[]
    for phase in ("a","b","c"):
        folder = raw/f"n{n}"/phase
        if not folder.exists():
            break
        report = read(folder/"report.json")
        obs = report["point"]
        need(str(report["job"]) in by_job and report["N"]==n and report["phase"]==phase and
             (not prev or prev["next_g"]==obs["g"]), "mismatched decision")
        for name,sha in report["inputs"].items():
            p = Path(name)
            if p.parts[0]=="..":
                need(phase=="a" and p.name=="pair.json", "invalid anchor")
                p = batch/Path(*p.parts[2:])
            else:
                p = raw/p
            need(digest(p)==sha, f"changed input {name}")
        initial = [anchor] if phase=="a" else []
        for role,final in zip(("pair","current","stress"),report["rows"]):
            if phase=="a" and role=="pair":
                continue
            result = read(folder/role/"result.json")
            meta = result["identity"]
            job = by_job[meta["job"]]
            need(meta["source"]==digest(raw/"inputs.sha256") and result["rows"][-1]==final and
                 job[0]["name"]==f"fg{n}-{phase}-{role}" and meta["g"]==obs["g"],"phase mismatch")
            if prev:
                need(meta["plan"]==digest(raw/f"n{n}"/prev["phase"]/"report.json")
                     and max(result["transfer"][k] for k in ("energy_error","slope_error"))<1e-8,
                     "unverified warm import")
            initial.append(job)
            for state in result["rows"]:
                stages.append(dict(N=n,phase=phase,g=obs["g"],role=role,job=meta["job"],cap=state["M"],
                                   sweeps_in_batch=2,sweeps_at_cap=state["sweeps"],
                                   energy=state["energy"][0],scalar=state["energy"][-1] if role=="pair" else None,
                                   L2=state["L2"][0],C2=state["C2"][0],slope=state["slope"][0],
                                   dmrg_s=state["dmrg_s"],measure_s=state["measure_s"],
                                   drift=state["drift"],threshold=state.get("budget"),stable=state["stable"],
                                   discarded=max(state["discarded"]) if "discarded" in state else None))
        need(len(initial)==3,"missing role")
        spent.append(max(x[0]["elapsed_s"] for x in initial)+by_job[report["job"]][0]["elapsed_s"])
        points.append(dict(N=n,phase=phase,**{k:obs[k] for k in ("g","R","Delta_S","F","dF","dR")},
                           accepted=report["accepted"],next_g=report["next_g"],forecast=report["forecast"],
                           root_change=report.get("root_change"),absolute_change=report.get("absolute_change"),
                           labels=report["labels"],stable=report["stable"]))
        prev = report
    need(len(jobs)==4*len(points)-1 and prev["next_g"] is None, "missing or stray job")
    for p in ("lo","hi","confirm"):
        for role in ("current","stress"):
            baseline_sweeps.extend(read(batch/p/f"N{n}-{role}"/"result.json")["records"])
    # Replaying independently timed job maxima models simultaneous start. Keep it separate from actuals.
    summary.update(ideal_parallel_phase_s=spent, ideal_parallel_sum_s=sum(spent),
                   jt_cold_sweeps=sum(len(x["aux_sweeps"]) for x in baseline_sweeps),
                   jt_cold_dmrg_s=sum(x["dmrg_s"] for x in baseline_sweeps),
                   jt_fast_sweeps=sum(x["sweeps_in_batch"] for x in stages if x["role"]!="pair"),
                   jt_fast_dmrg_s=sum(x["dmrg_s"] for x in stages if x["role"]!="pair"))
    if n==6:
        check = read(raw/"n6"/"ed.json")[-1]
        need(check["sha"]==digest(raw/"n6"/prev["phase"]/"report.json"), "wrong N6 score")
        exact = check["exact"]
        star_g = read(batch/"reference-root.json")["ED_root"]
        star_delta = None  # the independent N6 root file covers only vacuum, J, T
    else:
        ed_file, = (root/"reference").glob("same-*/reference.toml")
        ed_meta, data = check_ref(ed_file,10,"same")
        exact = data[ed_meta["g"]]
        star = read(batch/"comparison.json")["ED_star"]
        star_g,star_delta = star["g"],star["Delta_S"]
    final = prev["point"]
    terms = contributions(prev["phase"],final,exact)
    summary.update(accepted=prev["accepted"],final=final,ed_at_final=exact,g_ed=star_g,
                   delta_s_ed_star=star_delta,dg=final["g"]-star_g,
                   delta_same=final["Delta_S"]-exact["Delta_S"],
                   delta_total=None if star_delta is None else final["Delta_S"]-star_delta)
    write_csv(out/f"n{n}_caps.csv",compare_caps(n,raw,batch))
    write_csv(out/f"n{n}_rounds.csv",warm_prefixes(n,raw,root))
    write_csv(out/f"n{n}_stages.csv",stages)
    write_csv(out/f"n{n}_decisions.csv",points)
    write_csv(out/f"n{n}_contributions.csv",terms)
    dump(out/f"n{n}_summary.json",summary)
    print(n,final["g"],summary["dg"],final["Delta_S"],summary["delta_same"])


def main(root, base, out):
    out.mkdir(exist_ok=True,parents=True)
    fast = load(root/"raw")
    refs = load(root/"reference")
    need(len(refs)==1,"unexpected ED runs")
    write_csv(out/"jobs.csv",[x[0] for x in fast+refs])
    for n in (6,10):
        audit(n,base,root,fast,out)


if __name__=="__main__":
    root = Path(sys.argv[1])
    main(root,Path(sys.argv[2]) if len(sys.argv)>2 else root.parent,
         Path(sys.argv[3]) if len(sys.argv)>3 else root)
