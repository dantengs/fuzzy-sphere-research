"""Historical size forecasts and a new direct N=10 test using the original ED measurement code."""
from pathlib import Path
import sys

from forecast import archive, forecast, last_three
from scalar import tangent
from budget import digest, need, read
from compare import check_ref
from resources import load, write_csv
from response import BAND_STOP, closed_points


def one_point(p,ref):
    """Forecast first, then score against the held-out independently tuned spectrum."""
    need(p["dF"]<0 and p["dR"]<0,"wrong slope")
    new = p["g"]-p["F"]/p["dF"]
    y = tangent(p)
    return dict(g=p["g"],R=p["R"],Y=p["Delta_S"],dY=p["dDelta_S"],dR=p["dR"],
                matches=abs(p["R"])<=1e-4,Newton_g=new,tangent_Y=y,
                ED_g=ref["g"],ED_Y=ref["Delta_S"],err_g=p["g"]-ref["g"],
                err_Y=p["Delta_S"]-ref["Delta_S"],err_Newton=new-ref["g"],
                err_tangent=y-ref["Delta_S"])


def score(root):
    dest = root/"finite_g"
    prior = dest/"priors"
    raw = dest/"direct"
    runs = load(raw)
    need(digest(prior/"N10.json")==digest(raw/"priors/N10.json"),"forecast changed in transit")
    small = root/"calibration_n14/low"
    cold = root/"calibration_n10/reference"
    band = root/"scalar_response/band"
    check6, = [s[0]["job"] for s in load(small) if s[0]["name"]=="low14-n6"]
    load(cold)
    sweep10, = [s[0]["job"] for s in load(band,exceptions=BAND_STOP) if s[0]["name"]=="bd-n10-ed"]
    g,_ = archive()
    obs = []
    for n,mode in [(6,"pilot"),(10,"same")]:
        job, = [item[0] for item in runs if item[0]["name"]==f"pred-n{n}-ed"]
        path = raw/f'{mode}-{job["job"]}'/"reference.toml"
        info,rows = check_ref(path,n,mode)
        p, = rows.values()
        need(p["g"]==info["g"] and info["job"]==job["job"],"unidentified point")
        if n==6:
            ref = check_ref(small/f"narrow-{check6}/reference.toml",6,"narrow")[1][g[6]]
            need(p["g"]==ref["g"] and all(abs(p[label][k]-ref[label][k])<1e-9
                 for label in ("energy","slope") for k in ref[label]),"N6 pilot mismatch")
            continue
        tuned, = cold.glob("tune-*/reference.toml")
        meta,solutions = check_ref(tuned,n,"tune")
        ref = solutions[meta["g"]]
        need(abs(ref["R"])<=1e-10 and meta["job"]!=info["job"],"missing independent ED root")
        need(p["g"]==read(prior/"N10.json")["centre"]==forecast(10)["centre"],"wrong seed")
        files,measured = closed_points(band)
        key = 2*g[8]-g[6]
        grid = files[list(measured).index(key)]
        for kind,point,j,src in [("affine_6_8",measured[key],sweep10,grid),
                                ("three_terms_6_to_9",p,info["job"],path)]:
            obs.append(dict(N=n,method=kind,job=j,reference_job=meta["job"],
                       **one_point(point,ref),**{"E_"+k:v for k,v in point["energy"].items()},
                       **{"dE_"+k:v for k,v in point["slope"].items()},receipt=digest(src)))
    checks = []
    for n in (10,11,12,13,14,16,18,20):
        methods = [("three_terms",forecast(n))]
        if n in (12,14):
            methods.append(("even",last_three(g,n)))
        archived = read(prior/f"N{n}.json")
        for name,r in methods:
            primary = name==("even" if n==12 else "three_terms")
            need(not primary or abs(r["centre"]-archived["centre"])<1e-13,"different prior")
            checks.append(dict(N=n,method=name,used=primary,trained_on=" ".join(str(d["N"]) for d in r["train"]),
                    g=r["centre"],amplification=r["amplification"],half_width=r.get("search_half_width"),
                    stored_ED=g.get(n),err=r["centre"]-g[n] if n in g else None))
    write_csv(dest/"backtest.csv",checks)
    write_csv(dest/"response10.csv",obs)
    for r in obs:
        print(r["method"],*(r[k] for k in ("g","R","Y","err_g","err_Y","err_Newton","err_tangent")))


if __name__=="__main__":
    score(Path(sys.argv[1]))
