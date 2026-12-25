"""Check completed measurements; seal a scalar prediction before solving the candidate."""
from pathlib import Path
import sys

from policy import digest, need, read, save
from scalar import assess, estimate, tangent, validate_point
from stitch import collect, predict


def quality(data):
    pair,j,t = data["rows"]
    def valid(row,l,c):
        return all(abs(x-l)<.01 and abs(y-c)<.01 for x,y in zip(row["L2"],row["C2"]))
    scalar = valid(pair,0,0) and valid(j,2,3)
    need((scalar and valid(t,6,0))==data["labels"],"inconsistent target identities")
    out = dict(S_labels=scalar,S_stable=pair["stable"] and j["stable"],
               labels=data["labels"],stable=data["stable"],spectral=data["spectral"],
               bond=[row["M"] for row in data["rows"]])
    obs = validate_point(data["point"])
    for label in ("same","previous"):
        if label not in data:
            continue
        change = data[label]
        old = validate_point(change["point"])
        d = change["dE"]
        ds = old["Delta_S"]
        dr = old["R"]
        b_s = (2*abs(d["S"])+abs(ds)*abs(d["current"])+abs(ds-2)*abs(d["vacuum"]))/obs["gap_J"]
        b_r = (2*abs(d["stress"])+abs(3+dr)*abs(d["current"])+abs(1+dr)*abs(d["vacuum"]))/obs["gap_J"]
        need(abs(change["dDelta_S"])<=b_s+1e-11 and abs(change["dR"])<=b_r+1e-11,
             "inconsistent drift bounds")
        out[label] = dict(B_R=b_r,B_S=b_s,dS=change["dDelta_S"],dR=change["dR"],
                          sign_unchanged=change["sign_consistent"],margin=abs(obs["R"])-b_r)
    out.update(measured=True,matching_screen=out["labels"] and out["stable"] and out["spectral"],
               scalar_screen=scalar and out["S_stable"])
    return out


def measured(*roles):
    need(len(roles) in (2,3),"need singlet and current folders, with optional separate T")
    r = collect(*roles)
    r.update(quality=quality(r),folders=roles)
    return r


def check_point(path):
    data = read(path)
    need(data["source"]==digest("inputs.sha256") and all(digest(k)==v for k,v in data["inputs"].items()),
         "unverified measurements")
    need(data["quality"]==quality(data),"changed score")
    return data


def proposal(*paths):
    need(len(paths)==2,"two measured endpoints required")
    ends = sorted((check_point(p) for p in paths),key=lambda r:r["point"]["g"])
    need(ends[0]["quality"]["bond"]==ends[1]["quality"]["bond"],"mixed precision across g")
    q = predict(paths)
    p = estimate(*(r["point"] for r in ends))
    need(abs(q["fit"]["root"]-p["g_F"])<1e-14,"different g candidates")
    ready = all(r["labels"] and r["stable"] and
                r["quality"].get("same",{}).get("margin",-1)>0 for r in ends)
    q.update(endpoints=[r["quality"] for r in ends],expected=p,screened_endpoints=ready,
             source=digest("inputs.sha256"),measured_at_candidate=False)
    return q


def score(predicted,checked):
    prop = read(predicted)
    files = list(prop["inputs"])
    need(proposal(*files)==prop,"changed prediction or endpoints")
    check = check_point(checked)
    ends = sorted((check_point(p) for p in files),key=lambda r:r["point"]["g"])
    need(check["N"]==prop["N"] and check["point"]["g"]==prop["fit"]["root"]
         and check["source"]==prop["source"], "wrong candidate")
    outcome = assess(ends[0]["point"],ends[1]["point"],check["point"])
    return dict(N=check["N"],prediction=prop["expected"],observed=check["point"],
                difference=outcome,quality=check["quality"],screened_endpoints=prop["screened_endpoints"],
                same_precision=check["quality"]["bond"]==prop["endpoints"][0]["bond"],
                measured_at_candidate=True,inputs={p:digest(p) for p in (predicted,checked)})


def single(path):
    """Local proposal when only one endpoint was refined. Never a bracket certificate."""
    data = check_point(path)
    p = data["point"]
    need(p["dF"]<0 and p["dR"]<0,"wrong local slope")
    return dict(N=data["N"],point=p,quality=data["quality"],g_F=p["g"]-p["F"]/p["dF"],
                g_R=p["g"]-p["R"]/p["dR"],S_at_R0=tangent(p),measured_at_candidate=False,
                source=data["source"],inputs={path:digest(path)})


if __name__=="__main__":
    act,out,*args = sys.argv[1:]
    result = {"measure":measured,"propose":proposal,"score":score,"single":single}[act](*args)
    save(out,result)
    print("RESULT",act,result.get("point",result.get("expected",result.get("observed"))),
          result.get("quality",result.get("endpoints")))
