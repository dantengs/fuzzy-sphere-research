"""Compare only completed and locked DMRG observations to separately computed ED points."""
import csv
import json
from pathlib import Path
import sys
try:
    import tomllib
except ImportError:
    import tomli as tomllib

import numpy as np

from match import digest, need, summary

LABELS = ("vacuum", "current", "stress", "S")


def check_ref(path, size, mode):
    meta = tomllib.loads(path.read_text())
    need(meta["n"] == size and meta["mode"] == mode and meta["version"] == "0.2.7",
         "reference provenance")
    out = read_completed(meta["points"])
    need(meta["g"] in out, "missing ED solution")
    return meta, out


def read_completed(points):
    """Read only explicitly recorded four-level points, without constructing a missing run summary."""
    out = {}
    for entry in points:
        data = entry["states"]
        g = entry["g"]
        for label, ell, c in zip(LABELS,(0,1,2,0),(0,3,0,0)):
            row = data[label]
            need(row["L"] == ell and abs(row["C2"]-c) < 1e-5 and
                 max(row["rc"],row["orth"],row["rh"]) < 1e-7, "ED identities")
            eligible = [i for i,x in enumerate(row["window_C2"]) if abs(x-c)<1e-5]
            i = eligible[1 if label=="S" else 0]
            need(row["index"] == i+1 and row["E"] == row["window_E"][i], "ED window")
        d = summary(g,*[[data[k][col] for k in LABELS] for col in ("E","dE")])
        need(abs(d["R"]-entry["R"]) < 1e-12 and abs(d["Delta_S"]-entry["Delta_S"]) < 1e-12,
             "ED historical normalization")
        need(g not in out, "duplicate ED point")
        out[g] = d
    return out


def locked(file):
    row = json.loads(file.read_text())
    need(all(digest(p) == h for p,h in row["files"].items()), f"corrupt inputs for {file}")
    return row


def check_observables(point, data, wide=False):
    dirs = ["wider" if wide else point,point,point,"wider" if wide else point]
    inputs = [Path(d)/sub/"checked.json" for d,sub in zip(dirs,["pair","N10-current","N10-stress","pair"])]
    states = []
    for i,(k,path) in enumerate(zip(LABELS,inputs)):
        result = json.loads(path.read_text())
        spec = result["identity"]
        if k in ("vacuum","S"):
            r = result["checks"][int(k=="S")]
            e, cfg = r["energy"], spec
            need(r["parity"]>.99 and abs(r["norm"]-1.)<1e-8, "pair parity or norm")
            need(spec["cap"] == (4000 if wide else 3000), "pair cap")
            cap = spec["cap"]
        else:
            r, cfg = result["measured"], spec["config"]
            e, cap = r["H"], cfg["dims"][-1]
            need(cfg["dims"] == [1000,2000,4000,6000] and cfg["sweeps"]==12 and
                 all(abs(r[x+"_norm"]-1.) < 1e-8 for x in ("H","L2","C2")), "AB schedule or norm")
        expected = 1300702+(10000 if point=="confirm" else 0)+(100+i if i in (1,2) else 0)
        need(abs(e-data["energy"][k]) < 1e-8 and cfg["g"] == data["g"] and cfg["seed"] == expected,
             "fresh start and independent energy")
        need(abs(r["L2"]-[0,2,6,0][i])<.01 and abs(r["C2"]-[0,3,0,0][i])<.01,
             "inconsistent labels")
        states.append(dict(point="wider" if wide else point,g=cfg["g"],state=k,
                           job=result["job"],seed=cfg["seed"],nominal_cap=cap,
                           H=e,L2=r["L2"],C2=r["C2"],parity=r.get("parity"),
                           H_residual=r["H_residual"],L2_residual=r["L2_residual"],
                           C2_residual=r["C2_residual"],parity_residual=r.get("parity_residual")))
    return states


def write_table(path,rows):
    with Path(path).open("x",newline="") as fd:
        table = csv.DictWriter(fd, fieldnames=list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def main(n, reference, *extra):
    confirm, pred = locked(Path("confirmation.json")), locked(Path("proposal.json"))
    final = confirm["final"]
    g = pred["root"]
    need(confirm["N"] == pred["N"] == n and g == final["g"] and
         abs(pred["final"]["independent"]-g)<2e-13, "wrong cold run")
    same, exact = check_ref(reference, n, "pilot" if n == 6 else "same")
    need(same["g"] == g, "DMRG vs ED coupling differs")
    combined = {"size":n, "cold":final, "exact_same":exact[g],
                "dDelta_S_same":final["Delta_S"]-exact[g]["Delta_S"]}
    if n==6:
        need(abs(combined["dDelta_S_same"]) < 1e-9, "small Fock or Tcc mismatch")
        print("N6_INDEPENDENT",combined["dDelta_S_same"])
        return
    other, historic = map(Path,extra)
    tune, ed = check_ref(other, n, "tune")
    need(not set(exact).intersection(ed), "distinct solves required")
    ed.update(exact)
    with historic.open() as inp:
        base = {r["state"]:float(r["E_ed"]) for r in csv.DictReader(inp)}
    regression = max(abs(ed[.9437]["energy"][name]-base[old])
                     for name,old in zip(LABELS,("vacuum","J_mu","T_munu","S")))
    need(regression < 1e-8, "legacy ED rerun mismatch")
    star = ed[tune["g"]]
    need(abs(star["R"]) < 1.01e-10 and np.prod([ed[x]["R"] for x in tune["bracket"]]) < 0,
         "independent ED root mismatch")
    points = dict(zip(("lo","hi"),pred["final"]["rows"]))
    points.update(confirm=final,wider=confirm["wider"])
    rows, labels, differences, budget = [], [], [], []
    for pt, value in points.items():
        old = ed[value["g"]]
        labels += check_observables("confirm" if pt=="wider" else pt,value,pt=="wider")
        differences.append(dict(point=pt,g=value["g"],**{"d"+k:value[k]-old[k] for k in
                           ("gap_J","gap_T","gap_S","F","dF","R","dR","Delta_S","dDelta_S")}))
        for role in LABELS:
            a,b = (r["energy"][role] for r in (value,old))
            x,y = (r["slope"][role] for r in (value,old))
            rows.append(dict(point=pt,g=value["g"],state=role,E=a,E_ED=b,dE=a-b,
                             slope=x,slope_ED=y,slope_error=x-y))
    for name in ("lo","hi","confirm"):
        target = points[name]
        for level in ("early","pretail"):
            trial = (confirm[level] if name=="confirm" else pred[level]["rows"][int(name=="hi")])
            d = {k:target["energy"][k]-trial["energy"][k] for k in LABELS}
            components = [d["vacuum"],-3*d["current"],2*d["stress"]]
            need(abs(sum(components)-target["F"]+trial["F"]) < 1e-12, "combination difference")
            budget.append(dict(point=name,from_level=level,g=target["g"],
                               F=trial["F"],R=trial["R"],Delta_S=trial["Delta_S"],
                               dE0=components[0],minus3dEJ=components[1],twodET=components[2],
                               sum_abs=sum(map(abs,components)),dF=sum(components),
                               dR=target["R"]-trial["R"],dDelta_S=target["Delta_S"]-trial["Delta_S"]))
    overlap = {}
    for role in ("pair","current","stress"):
        obj = json.loads(Path(f"overlap-all-{role}.json").read_text())
        need(obj["role"]==role and obj["N"]==10 and
             all(digest(r["file"])==r["sha"] for r in obj["sources"]), "overlap provenance")
        overlap[role] = min(min(r["diagonal"]+r["singular"]) for r in obj["overlaps"])
        need(overlap[role]>.95, "root tracking failure")
    combined.update(ED_star=star, d_g=g-star["g"], archive_ED_error=regression, min_overlap=overlap,
                    ED_points=[ed[k] for k in sorted(ed)],DELTAS_calibration=exact[g]["Delta_S"]-star["Delta_S"],
                    DELTAS_total=final["Delta_S"]-star["Delta_S"], wider=confirm["wider"],
                    same_seed_wider_change=confirm["wider"]["Delta_S"]-final["Delta_S"],
                    proposal_sign_stability=pred["sign_stability"], cold_spectral_pass=confirm["spectral_match"],
                    cold_root_tangent=g-final["F"]/final["dF"], hashes={str(p):digest(p) for p in
                    (reference,other,historic,Path("confirmation.json"),Path("proposal.json"))})
    need(abs(combined["dDelta_S_same"]+combined["DELTAS_calibration"]-combined["DELTAS_total"])<1e-12,
         "Delta budget")
    write_table("energy.csv",rows)
    write_table("physical.csv",labels)
    write_table("differences.csv",differences)
    write_table("drift.csv",budget)
    with Path("comparison.json").open("x") as out:
        json.dump(combined,out,allow_nan=False,indent=1)
    print("SCORE",combined["d_g"], combined["dDelta_S_same"], combined["DELTAS_total"])


if __name__ == "__main__":
    main(int(sys.argv[1]), Path(sys.argv[2]), *sys.argv[3:])
