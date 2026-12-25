"""Measure a single point or lock the next one. Only the small pilot can invoke ED."""
from pathlib import Path
import sys

from plans import create, initial, validate
from policy import ROLES, combined, digest, need, read, save, state_ok


def collect(point):
    folder = Path(point)
    p = validate(read(folder/"plan.json"))
    rows,inputs,stages = [],{},{}
    for role in ROLES:
        path = folder/role/"result.json"
        result = read(path)
        fact = result["identity"]
        need(fact["plan"]==digest(folder/"plan.json") and fact["source"]==p["source"]==digest("inputs.sha256")
             and fact["role"]==role and fact["N"]==p["N"] and fact["g"]==p["g"]
             and fact["M"]==p["caps"][role] and result["rows"][-1]["M"]==fact["M"][-1],
             "point identity")
        stages[role] = result["rows"]
        rows.append(result["rows"][-1])
        inputs[str(path)] = digest(path)
    return p,rows,inputs,stages


def report(point):
    p,rows,inputs,stages = collect(point)
    n,g = p["N"],p["g"]
    obs = combined(g,rows)
    labels = state_ok(rows)
    stable = all(x["stable"] for x in rows)
    decision = dict(N=n,point=obs,inputs=inputs,rows=rows,labels=labels,stable=stable,
                    spectral=abs(obs["R"])<=1e-4)
    if all(len(p["caps"][r])>1 for r in ROLES):
        early = [next(x for x in reversed(stages[r]) if x["M"]<p["caps"][r][-1]) for r in ROLES]
        prev = combined(g,early)
        d = {k:v-prev["energy"][k] for k,v in obs["energy"].items()}
        drift = abs(d["vacuum"])+3*abs(d["current"])+2*abs(d["stress"])
        decision.update(early=prev,changes=d,absolute_drift=drift,net_drift=obs["F"]-prev["F"],
                        sign_consistent=prev["F"]*obs["F"]>0)
    if n==6:
        from check6 import evaluate
        exact = evaluate(g)
        errors = {k:e-exact[k]["E"] for k,e in obs["energy"].items()}
        slopes = {k:e-exact[k]["dE"] for k,e in obs["slope"].items()}
        decision.update(ed=exact,dE=errors,dSlope=slopes)
        print("PILOT",g,errors,slopes,flush=True)
    print("RESULT",g,obs["R"],obs["Delta_S"],labels,stable,flush=True)
    save(Path(point)/"report.json",decision)
    if n==6:
        need(labels and max(map(abs,errors.values()))<1e-8 and max(map(abs,slopes.values()))<1e-6,
             "small N comparison")


if __name__=="__main__":
    action,tag = sys.argv[1:]
    if action=="plan":
        create(tag,*initial(tag),parent="small" if tag=="warm" else None)
    elif action=="score":
        report(tag)
    else:
        raise ValueError("unknown action")
