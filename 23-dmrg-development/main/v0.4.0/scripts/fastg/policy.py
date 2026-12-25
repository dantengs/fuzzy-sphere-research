"""Finite-budget coupling search, independent of the ED and full cold confirmations."""
import json
import os
from pathlib import Path
import sys
import numpy as np

from match import digest, need, summary
from support import exchange

ANCHOR = {6: .860, 10: .9431}
STEP = {6: .004, 10: .001}
FIRST = {6: [256], 10: [1000,2000,4000]}
FINE = {6: 1200, 10: 6000}
ROLES = ("pair","current","stress")


def read(p):
    return json.loads(Path(p).read_text())


def save(p, obj):
    body = json.dumps(obj,allow_nan=False,indent=1)+"\n"
    with Path(p).open("x") as f:
        f.write(body)


def budget(n, m):
    return 5e-5*(FINE[n]/m)**2


def anchor(n):
    src = Path(f"../calibration-n{n}-01")
    base = src/"lo"/"pilot" if n==6 else src/"lo"
    manifest = (src/"lo" if n==6 else src)/"inputs.sha256"
    cfg, ob = read(base/"schedule.json"), read(base/"pair.json")
    folder = base/"pair"
    old = read(folder/"result.json")
    gen = folder/"checkpoints"/f"generation_{ob['generation']:08d}"/"manifest.json"
    need(cfg["N"]==n and cfg["g"]==ANCHOR[n] and old["identity"]==read(folder/"input.json")
         and ob["source"] == digest(manifest) == old["identity"]["source"]
         and ob["g"]==cfg["g"] and ob["passed"] and ob["role"]=="pair"
         and ob["fingerprint"]==digest(gen) and len(old["records"])==ob["generation"], "anchor identity")
    row = dict(g=cfg["g"],energy=ob["energy"],slope=ob["slope"],L2=ob["angular"],C2=[0.,0.],
               drift=None,stable=False,aux=sum(old["records"][-1]["aux"]),M=old["identity"]["cap"])
    return cfg, folder, old, row, ob["job"]


def next_g(n, obs, ok):
    if not ok or obs["dF"] >= -1e-6:
        return obs["g"]
    step = max(-STEP[n],min(STEP[n],-obs["F"]/obs["dF"]))
    g = obs["g"]+step
    need(abs(g-ANCHOR[n])<=2*STEP[n]+1e-12, "out of local search region")
    return g


def combined(g, rows):
    e,s = [[rows[i][key][j] for i,j in ((0,0),(1,0),(2,0),(0,1))]
           for key in ("energy","slope")]
    need(all(r["g"]==g for r in rows), "inconsistent g")
    return summary(g,e,s)


def state_ok(rows):
    return all(abs(l-x)<.01 and abs(c-y)<.01 for row,x,y in zip(rows,(0,2,6),(0,3,0))
               for l,c in zip(row["L2"],row["C2"]))


def screens(rows):
    """One pair readout may suggest a trial g, but cannot demonstrate fixed-M stability."""
    need(len(rows)==3,"need pair, J and T")
    def checked(row):
        drift = row.get("drift")
        return (drift is not None and 0.<=drift<=row["budget"] and row["stable"]
                and row["sweeps"]>=4)
    ab = all(checked(r) for r in rows[1:])
    steady = ab and checked(rows[0])
    return steady, steady or (ab and rows[0]["drift"] is None)


def report(n, phase):
    base = Path(f"n{n}")
    root = base/phase
    old = read(base/chr(ord(phase)-1)/"report.json") if phase!="a" else None
    g = old["next_g"] if old else ANCHOR[n]
    inputs, selected = {}, []
    for role in ROLES:
        if role=="pair" and not old:
            _,origin,_,sample,_ = anchor(n)
            path = origin.parent/"pair.json"
        else:
            path = root/role/"result.json"
            trial = read(path)
            ident = trial["identity"]
            need(ident["source"]==digest("inputs.sha256") and ident["role"]==role and
                 ident["N"]==n and ident["g"]==g and ident["phase"]==phase, "mixed run")
            sample = trial["rows"][-1]
        inputs[str(path)] = digest(path)
        selected.append(sample)
    obs = combined(g,selected)
    labels = state_ok(selected)
    stable,ready = screens(selected)
    forecast = next_g(n,obs,labels and ready)
    stats = dict(N=n,phase=phase,inputs=inputs,rows=selected,point=obs,labels=labels,stable=stable,
                 forecast=forecast,job=os.environ["SLURM_JOB_ID"],accepted=False,next_g=forecast,
                 search_ready=ready,candidate=False)
    if old:
        change = {}
        for k in obs["energy"]:
            before = old["point"]
            change[k] = obs["energy"][k]-before["energy"][k]-(g-before["g"])*before["slope"][k]
        terms = [change["vacuum"],-3*change["current"],2*change["stress"]]
        delta = abs(forecast-old["forecast"])
        margins = {k:exchange(x["g"],y["g"],x["aux"],y["aux"],sum(x["slope"]),sum(y["slope"]))
                   for k,x,y in zip(ROLES,old["rows"],selected)}
        candidate = labels and ready and obs["dF"] < -1e-6 and abs(obs["R"])<=1e-4 and delta<=.0005
        stats.update(candidate=candidate,accepted=candidate and stable,root_change=delta,
                     exchange=margins,corrected_energy_change=change,
                     terms=terms,net_change=sum(terms),absolute_change=sum(map(abs,terms)),
                     next_g=None if candidate or phase=="c" else forecast)
    save(root/"report.json",stats)
    print("REPORT",n,phase,obs["g"],obs["R"],obs["Delta_S"],labels,stable,stats["next_g"])


if __name__=="__main__":
    n, phase = int(sys.argv[1]),sys.argv[2]
    need(n in ANCHOR and phase in ("a","b","c"), "unexpected run")
    report(n,phase)
