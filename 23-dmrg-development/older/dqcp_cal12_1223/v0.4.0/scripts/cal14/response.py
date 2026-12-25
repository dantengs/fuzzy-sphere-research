"""Read measured four-level spectra, score held-out points, and retain the individual trials."""
from pathlib import Path
import sys

from scalar import assess, same_pair, tangent, validate_point
from budget import digest, need, read, replay
from compare import check_ref, tomllib
from fit import predict
from match import summary
from resources import load, write_csv

SOURCES = [(6,"calibration_n14/low","narrow"),(8,"calibration_n14/low","narrow"),
           (10,"calibration_n10/reference","tune")]
LABELS = ("vacuum","current","stress","S")


def rows_to_point(rows):
    need(len(rows)==3 and all(len(r["energy"])==len(r["slope"])==len(r["C2"])==len(r["L2"])==n
                               for r,n in zip(rows,(2,1,1))),"missing measured level or quantum number")
    need(len({r["g"] for r in rows})==1,"mixed g")
    values = [[rows[k][name][j] for k,j in ((0,0),(1,0),(2,0),(0,1))] for name in ("energy","slope")]
    return summary(rows[0]["g"],*values)


def catalog(n,method,phase,point,path,*,rows=None,caps=None,stable=None):
    obs = validate_point(point)
    flags = [True]*3
    if rows:
        actual = rows_to_point(rows)
        need(actual["g"]==obs["g"] and all(abs(actual[col][k]-obs[col][k])<1e-10
             for col in ("energy","slope") for k in LABELS),"point not derived from recorded levels")
        flags = [all(abs(ell-x)<.01 and abs(c-y)<.01 for ell,c in zip(r["L2"],r["C2"]))
                 for r,x,y in zip(rows,(0,2,6),(0,3,0))]
        caps = [r["M"] for r in rows]
        if stable is None:
            stable = all(r["stable"] for r in rows)
    return dict(N=n,source=method,phase=phase,point=obs,labels=all(flags),S_labels=all(flags[:2]),
                stable=stable,M_pair=(caps or [None]*3)[0],M_J=(caps or [None]*3)[1],
                M_T=(caps or [None]*3)[2],path=path.as_posix(),sha=digest(path))


def flatten(r):
    out = {k:v for k,v in r.items() if k!="point"}
    p = r["point"]
    out.update({k:v for k,v in p.items() if k not in ("slope","energy")})
    out.update({"E_"+k:v for k,v in p["energy"].items()})
    out.update({"dE_"+k:v for k,v in p["slope"].items()})
    return out


def heldout(n,method,band,a,b,h):
    need(all(r["N"]==n and r["source"]==method for r in (a,b,h)), "mixed sources")
    need(h["labels"] and h["stable"],"unconfirmed reference")
    safe = same_pair(a,b)
    need(all(a[k]==h[k] for k in ("M_pair","M_J","M_T")),"mixed reference resolution")
    result = assess(a["point"],b["point"],h["point"])
    need(all(safe[k]==result[k] for k in safe),"held point changed prediction")
    return dict(N=n,source=method,band=band,left=a["phase"],right=b["phase"],target=h["phase"],**result)


def build(root,with_band):
    records,checks,refs,forecast = [],[],{},[]
    for d in ["calibration_n14/low","calibration_n10/reference","fastg/raw","fastg/step",
              "fastg/reference","fastg/step_reference","fastg/caps"]:
        load(root/d)

    for n,loc,mode in SOURCES+[(6,"calibration_n10/reference","pilot"),
                                (10,"calibration_n10/reference","same"),
                                (10,"fastg/reference","same"),(10,"fastg/step_reference","same")]:
        paths = list((root/loc).glob(mode+"-*/reference.toml"))
        need(paths,"missing ED spectrum")
        for path in paths:
            if mode=="narrow" and tomllib.loads(path.read_text())["n"]!=n:
                continue
            meta,points = check_ref(path,n,mode)
            trial = {}
            for j,(g,obs) in enumerate(points.items()):
                item = catalog(n,"ED",f'{meta["job"]}_{j+1}',obs,path,stable=True)
                trial[g] = item
                records.append(item)
            if mode in ("narrow","tune"):
                need(n not in refs and abs(points[meta["g"]]["R"])<1e-10,"unverified ED match")
                ref = refs[n] = trial[meta["g"]]
                a,b = trial[min(trial)],trial[max(trial)]
                checks.append(heldout(n,"ED","narrow",a,b,ref))
    need(set(refs)=={6,8,10},"missing small-size scan")

    for n,folder,cap0,cap in ((6,"raw",256,1200),(10,"dmrg",3000,6000)):
        raw = root/f"calibration_n{n}"/folder
        p,c = replay(raw)
        triplet = []
        for name,row in zip(("lo","hi","confirm"),[*p["final"]["rows"],c["final"]]):
            path = raw/("confirmation.json" if name=="confirm" else "proposal.json")
            triplet.append(catalog(n,"cold",name,row,path,caps=(cap0,cap,cap),stable=True))
        checks.append(heldout(n,"cold","narrow",*triplet))
        records.extend(triplet)
        if n==10:
            records.append(catalog(n,"wider","confirm",c["wider"],raw/"confirmation.json",
                                   caps=(4000,cap,cap),stable=True))
        for phase in ("a","b","c"):
            rel = f"raw/n{n}/{phase}/report.json" if (n,phase)!=(10,"c") else "step/n10/score.json"
            path = root/"fastg"/rel
            data = read(path)
            item = catalog(n,"short",phase,data["point"],path,rows=data["rows"],
                           stable=data.get("stable",False))
            need(item["labels"]==data["labels"],"inconsistent quantum numbers")
            records.append(item)

    fast = root/"fastg"
    for data in read(fast/"raw/n6/ed.json"):
        records.append(catalog(6,"ED_Fock",data["phase"],data["exact"],fast/"raw/n6/ed.json",stable=True))
    for test in read(fast/"caps/score.json"):
        if test["method"]=="full":
            continue
        rows = [read(fast/"raw/n6/b/report.json")["rows"][0]]
        for role,m in zip(("current","stress"),test["M"]):
            options = read(fast/"caps"/role/"result.json")["rows"]
            rows.append(next(x for x in reversed(options) if x["M"]==m))
        point = rows_to_point(rows)
        need(abs(point["Delta_S"]-test["delta_s"])<1e-11,"cap mismatch")
        records.append(catalog(6,"caps",test["method"],point,fast/"caps/score.json",rows=rows))

    if with_band:
        folder = root/"scalar_response"/"band"
        batch = load(folder)
        centres = {int(r["N"]):float(r["g"]) for r in predict()["public"] if int(r["N"])<12}
        for n in (6,8,10):
            job, = [j[0]["job"] for j in batch if j[0]["name"]==f"bd-n{n}-ed"]
            path = folder/f"band-{job}"/"reference.toml"
            info,points = check_ref(path,n,"band")
            centre = centres[n]
            need(info["job"]==job and info["published"]==centre and not info["solved_root"],
                 "misidentified ED band")
            rows = {g:catalog(n,"ED",f"{job}_{j+1}",p,path,stable=True)
                    for j,(g,p) in enumerate(points.items())}
            records.extend(rows.values())
            windows = {"w010":(-.005,.005),"w020":(-.010,.010),
                       "w040":(-.020,.020),"asymmetric":(-.030,.010)}
            pairs = {k:(centre+x,centre+y) for k,(x,y) in windows.items()}
            if n==6:
                pairs["legacy"] = (.84,.88)
            if n==10:
                pred = 2*centres[8]-centres[6]
                grid = [rows[pred+.015*i] for i in range(4)]
                for i,row in enumerate(grid):
                    p,h = row["point"],refs[n]["point"]
                    forecast.append(dict(i=i,g=p["g"],R=p["R"],Y=p["Delta_S"],ED_g=h["g"],
                                         ED_Y=h["Delta_S"],err_g=p["g"]-h["g"],
                                         err_Y=p["Delta_S"]-h["Delta_S"],
                                         tangent=tangent(p),err_tangent=tangent(p)-h["Delta_S"]))
                bracket, = [(x["point"]["g"],y["point"]["g"]) for x,y in zip(grid,grid[1:])
                            if x["point"]["R"]*y["point"]["R"]<0]
                pairs["forward"] = bracket
            for name,(x,y) in pairs.items():
                checks.append(heldout(n,"ED",name,rows[x],rows[y],refs[n]))
            expected = {g for a,b in pairs.values() for g in (a,b)}
            if n==10:
                expected.update(r["point"]["g"] for r in grid)
            need(set(rows)==expected,"unaccounted ED samples")
    return records,checks,forecast


def write(root,out,with_band):
    records,checks,forecast = build(root,with_band)
    table = []
    for row in sorted(records,key=lambda t:(t["N"],t["point"]["g"],t["source"],t["phase"])):
        item = flatten(row)
        item["path"] = Path(item["path"]).relative_to(root).as_posix()
        table.append(item)
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/"levels.csv",table)
    write_csv(out/"holdout.csv",checks)
    if forecast:
        write_csv(out/"forecast10.csv",forecast)
    print("MEASURED",len(table),"HOLDOUTS",len(checks))
    for row in checks:
        print(row["N"],row["source"],row["band"],*(f"{row[k]:.4g}" for k in
              ("err_R_linear","err_R_cubic","err_g_linear","err_g_cubic","err_lo_tangent")))


if __name__=="__main__":
    need(len(sys.argv) in (3,4) and (len(sys.argv)==3 or sys.argv[3]=="--narrow"), "arguments")
    write(Path(sys.argv[1]),Path(sys.argv[2]),len(sys.argv)==3)
