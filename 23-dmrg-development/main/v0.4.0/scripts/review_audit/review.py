"""Audit the review against existing DMRG receipts. No solver and no external levels."""
from collections import defaultdict
import csv
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"scripts"/"calibration"))
sys.modules["fsdmrg.ed"] = None
from budget import LABELS, contributions, digest, need, read, summary, write_csv


A = ROOT/"results_cluster"/"calibration_n10"/"dmrg"
B = ROOT/"results_cluster"/"calibration_n12"
AB = {"current":(2,3),"stress":(6,0)}
OUT = ROOT/"results_cluster"/"review_audit"


def valid(role,l,c):
    L,C = AB.get(role,(0,0))
    return abs(l-L)<.01 and abs(c-C)<.01


def csv_rows(path):
    with path.open(encoding="utf8",newline="") as src:
        return list(csv.DictReader(src))


def costs(rows,production):
    """Charge one solve per job/round, including both components of the doublet."""
    by_round = defaultdict(list)
    for r in rows:
        if r["N"]=="12":
            by_round[r["job"],r["sweep"]].append(r)
    totals, groups = defaultdict(float),defaultdict(list)
    for (job,_),both in by_round.items():
        charged = [r for r in both if r["solve_s"]]
        need(len(charged)==1,"zero or double charged round")
        r = charged[0]
        role,m = r["role"],int(r["M"])
        need(sorted(a["state"] for a in both)==(["S","vacuum"] if role=="pair" else [role])
             and all((a["M"],a["g"],a["role"])==(r["M"],r["g"],role) for a in both),
             "wrong state set")
        ok = all(valid(role,float(a["L2"]),float(a["C2"])) for a in both)
        for scope in ["all"]+(["production"] if job in production else ["tests"]):
            totals[scope,role] += float(r["solve_s"])
            groups[scope,role,m].append((r,ok))
    for (scope,role,m),rs in sorted(groups.items()):
        times = sum(float(r["solve_s"]) for r,_ in rs)
        actual = [int(r["actual"]) for r,_ in rs if r["actual"]]
        yield dict(scope=scope,role=role,M=m,min_actual=min(actual,default=None),
                   max_actual=max(actual,default=None),rounds=len(rs),valid=sum(ok for _,ok in rs),
                   solve_s=times,mean_round_s=times/len(rs),role_fraction=times/totals[scope,role],
                   jobs=" ".join(sorted({r["job"] for r,_ in rs})))


def context12():
    rows = csv_rows(B/"rounds.csv")
    production = set(map(str,read(B/"cost.json")["production"]["jobs"]))
    need({r["job"] for r in rows if r["job"] in production}==production,"incomplete production list")
    for r in rows:
        if r["N"]!="12":
            continue
        folder = B/"dmrg"/r["phase"]/r["role"]
        src = read(folder/"result.json")
        m = src["identity"]
        x = src["rows"][int(r["sweep"])//2-1]
        idx = int(r["state"]=="S")
        need(m["job"]==r["job"] and m["role"]==r["role"] and m["plan"]==digest(folder.parent/"plan.json")
             and x["M"]==int(r["M"]) and x["g"]==float(r["g"]) and
             x.get("actual")== (int(r["actual"]) if r["actual"] else None) and
             all(x[key][idx]==float(r[col]) for key,col in (("L2","L2"),("C2","C2"),("energy","H")))
             and (not r["solve_s"] or x["dmrg_s"]==float(r["solve_s"])),"changed round")
    return list(costs(rows,production)),production


def eigen(production):
    out = []
    for row in csv_rows(B/"jobs.csv"):
        if row["job"] not in production or row["role"] not in AB:
            continue
        log, = (B/"dmrg"/"logs").glob("g12-*-"+row["job"]+".out")
        msg = log.read_text(encoding="utf8",errors="replace")
        segments = re.split(r"Time sweep =\s*([\d.]+)",msg)
        hist = read(B/"dmrg"/row["phase"]/row["role"]/"result.json")["rows"]
        need(len(segments)==4*len(hist)+1,"incomplete sweep timing")
        for i,rec in enumerate(hist):
            for j in range(2):
                k = 4*i+2*j
                t = float(segments[k+1])
                d = {key:float(re.search(key+r" =\s*([\d.]+)",segments[k+2])[1])
                     for key in ("Tread","Twrite","Teig")}
                central = [int(n) for pos,n in re.findall(
                    r"Site =\s*(\d+)-\s*\d+ .*?Ndav =\s*(\d+)",segments[k]) if 10<=int(pos)<=12]
                need(t>0 and d["Teig"]<=t and len(central)==3,"unexpected central sites")
                out.append(dict(role=row["role"],phase=row["phase"],job=row["job"],cores=row["ncores"],
                                M=rec["M"],actual=rec["actual"],sweep=2*i+j+1,sweep_s=t,eig_s=d["Teig"],
                                eig_fraction=d["Teig"]/t,io_s=d["Tread"]+d["Twrite"],
                                central_min=min(central),central_max=max(central)))
    return out


def dw_line(ea,da,eb,db,d=0.):
    need(da>db>d>=0.,"DW must decrease")
    return eb+(eb-ea)*(db-d)/(da-db)


def fit10():
    """Stress test at three fixed g. Only J/T vary. Retain failed label checks."""
    fits,errors = [],[]
    for name in ("lo","hi","confirm"):
        root = A/name
        pair = read(root/"pair.json")
        g = pair["g"]
        need(pair["N"]==10 and pair["passed"] and pair["point"]==name,"wrong common states")
        levels = defaultdict(list)
        labels = base_ok = True
        for role in AB:
            data = read(root/("N10-"+role)/"result.json")
            cfg = data["identity"]
            need(cfg["config"]["g"]==g and cfg["target"]==role,"unmatched warm start")
            by_m = {r["M"]:r for r in data["records"]}
            low,base,held = (by_m[m] for m in (2000,4000,6000))
            ok = all(valid(role,r["L2"][0],r["C2"][0]) for r in (low,base))
            labels &= ok
            base_ok &= valid(role,base["L2"][0],base["C2"][0])
            need(valid(role,held["L2"][0],held["C2"][0]),"bad target label")
            a,b,c = (r["energies"][0] for r in (low,base,held))
            x,y,z = (max(r["discarded"]) for r in (low,base,held))
            inf = dw_line(a,x,b,y)
            cross = dw_line(a,x,b,y,z)
            levels["base"].append(b)
            levels["zero_DW"].append(inf)
            levels["target_DW"].append(cross)
            levels["held"].append(c)
            fits.append(dict(tag=name,g=g,role=role,job=held["job"],labels=ok,L2_2000=low["L2"][0],
                             DW_2000=x,DW_4000=y,DW_6000=z,E2000=a,E4000=b,E6000=c,zero_DW=inf,
                             target_DW=cross,zero_error=inf-c,target_error=cross-c))
        v,s = pair["energy"]
        def point(key):
            return summary(g,[v,*levels[key],s],[0.]*4)
        ref = point("held")
        for key in ("base","zero_DW","target_DW"):
            for r in contributions(name,point(key),ref):
                errors.append(dict(method=key,uses_held_DW=key=="target_DW",
                                   labels=labels if key!="base" else base_ok,**r))
    return fits,errors


def point12(name):
    doc = read(B/"dmrg/reports"/(name+".json"))
    p = doc["point"]
    for key,h in doc["inputs"].items():
        need(digest(B/"dmrg"/key)==h,"source digest mismatch")
    need(doc["quality"]["stable"] and doc["quality"]["labels"] and
         p==summary(p["g"],*[ [p[field][k] for k in LABELS] for field in ("energy","slope") ]),
         "not a measured physical point")
    return doc


def shift12():
    base,raised = [point12(t) for t in ("final","wider")]
    terms = contributions("raised_minus_standard",raised["point"],base["point"])
    rows = []
    for role,a,b in zip(AB,base["rows"][1:],raised["rows"][1:]):
        x,y = [max(r["discarded"]) for r in (a,b)]
        e,f = a["energy"][0],b["energy"][0]
        rows.append(dict(role=role,g=a["g"],DW_8000=x,DW_12000=y,E8000=e,E12000=f,
                         drift_8000=a["drift"],delta=f-e,ratio=abs(f-e)/a["drift"],
                         two_point_correction=dw_line(e,x,f,y)-f))
    return rows,terms


def tangent12():
    points = {name:point12(name)["point"] for name in ("high1","high2","high3","final","wider")}
    records = []
    for name,a in points.items():
        b = points["final"]
        h = b["g"]-a["g"]
        gF,gR = a["g"]-a["F"]/a["dF"],a["g"]-a["R"]/a["dR"]
        y = summary(b["g"],[a["energy"][k]+a["slope"][k]*h for k in LABELS],[0.]*4)
        records.append(dict(tag=name,g=a["g"],gF=gF,gR=gR,dgF=gF-b["g"],dgR=gR-b["g"],
                            R=a["R"],Delta_S=a["Delta_S"],dR=a["dR"],dDelta_S=a["dDelta_S"],
                            at_final_dR=y["R"]-b["R"],at_final_dDelta_S=y["Delta_S"]-b["Delta_S"],
                            linear_at_final_dDelta_S=a["Delta_S"]+h*a["dDelta_S"]-b["Delta_S"]))
    return records


def omitted(production):
    """Account for the specific jobs that could be removed. This is not a timed new path."""
    alljobs = [r for r in csv_rows(B/"jobs.csv") if r["job"] in production]
    selected = [r for r in alljobs if r["phase"] in ("scan1","ref1","ab1","finalj","finalt",
                                                     "finalp","widerj","widert","widerp","stablep")]
    kept = {r["phase"] for r in selected}
    need(all(read(B/"dmrg"/r["phase"]/"plan.json")["parent"] in (kept|{None}) for r in selected),
         "a retained state has lost its parent")
    for name,roles in (("JT",set(AB)),("pair",{"pair"}),("all",set(AB)|{"pair"})):
        rows = [r for r in alljobs if r["role"] in roles]
        time = sum(float(r["physical_core_s"]) for r in rows)
        for tag,drop in (("only_three_cold",{"scan0","scan2","scan3"}),
                         ("also_two_refinements",{"scan0","scan2","scan3","ab2","ab3","ref2","ref3"})):
            jobs = [r for r in rows if r["phase"] in drop]
            delta = sum(float(r["physical_core_s"]) for r in jobs)
            yield dict(channel=name,omit=tag,original_h=time/3600,omitted_h=delta/3600,
                       fraction=delta/time,jobs=" ".join(sorted(r["job"] for r in jobs)))


def results():
    cost,prod = context12()
    fit,errors = fit10()
    drift,terms = shift12()
    return dict(cost=cost,solver=eigen(prod),dw10=fit,errors10=errors,
                drift12=drift,terms12=terms,tangent12=tangent12(),omitted12=list(omitted(prod)))


def report():
    tables = results()
    OUT.mkdir(exist_ok=True)
    for name,rows in tables.items():
        file = OUT/(name+".csv")
        if not file.exists():
            write_csv(file,rows)
        expected = [{k:str(v) if v is not None else "" for k,v in r.items()} for r in rows]
        need(csv_rows(file)==expected,"report differs: "+name)
        print(name,len(rows))


if __name__=="__main__":
    report()
