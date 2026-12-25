"""Frozen finite-size diagnostics. No feedback to any spectrum solver."""
from math import isfinite


LABELS = dict(S=(0,0,1),J=(2,3,-1),T=(6,0,1),L1=(2,0,-1))
TOL = 1.e-7
STABLE = 1.e-8


def accepted_modes(modes,key):
    labels = LABELS[key]
    return [i for i,q in enumerate(modes)
            if not q["cut"] and max(q["errors"].values())<TOL and
            max(abs(q["labels"][name]-target) for name,target in
                zip(("L2","C2","PH"),labels))<TOL]


def at_depth(paths,i):
    values = paths["S"][i]["roots"]
    a = values[0]
    s = values[1]-a if len(values)>=2 else None
    j = paths["J"][i]["roots"][0]-a
    t = paths["T"][i]["roots"][0]-a
    return dict(depth=paths["S"][i]["depth"],vacuum=a,s=s,j=j,t=t,
                actual={k:paths[k][i]["actual"] for k in ("S","J","T")},
                DS_J=2*s/j if s is not None and j>0 else None,
                DS_T=3*s/t if s is not None and t>0 else None,
                ratio=2*t/(3*j) if min(j,t)>0 else None)


def assess(trial,ref,replica):
    if trial["n"]!=ref["n"] or trial["dim"]!=ref["dim"]:
        raise ValueError("control mismatch")
    paths = trial["paths"]
    steps = [at_depth(paths,i) for i in range(len(paths["S"]))]
    modes = ref["modes"]
    final = steps[-1]
    flags = []
    diagnostics = {}
    for key in ("S","J","T"):
        need = 2 if key=="S" else 1
        last = paths[key][-1]
        hits = accepted_modes(modes,key)
        if len(last["roots"])<need:
            flags.append(key+"_MISSING")
            continue
        target = last["roots"][:need]
        # Compare the final two genuinely enlarged symmetry subspaces,
        # even when early deflation repeats later scheduled records.
        distinct = []
        for step in paths[key]:
            if len(step["roots"])>=need and (not distinct or
                  (step["actual"]>distinct[-1]["actual"] and
                   step["label_rank"]>distinct[-1]["label_rank"])):
                distinct.append(step)
        delta = ([abs(a-b) for a,b in zip(distinct[-1]["roots"][:need],
                                          distinct[-2]["roots"][:need])]
                 if len(distinct)>=2 else [])
        run = trial["termination"][key]
        closed = run["closure_residual"]<STABLE
        if not closed and (not delta or max(delta)>=STABLE):
            flags.append(key+"_DRIFT")
        if max(last["H"][:need])>=STABLE:
            flags.append(key+"_RESIDUAL")
        if any(max(last[x][:need])>=STABLE for x in ("L2","C2","PH")):
            flags.append(key+"_SYMMETRY")
        matches = [abs(modes[i]["E"]-v) for i,v in zip(hits[:need],target)]
        if len(matches)<need:
            flags.append(key+"_UNCOVERED")
        elif max(matches)>=TOL:
            flags.append(key+"_MISMATCH")
        if len(hits)>=need:
            cid = modes[hits[need-1]]["cluster"]
            count = sum(modes[k]["cluster"]==cid for k in hits)
            if count!=(2 if key=="J" else 1):
                flags.append(key+"_MULTIPLET")
        if any(bool(k["cut"]) or max(k["errors"].values())>=TOL
               for k in modes if k["E"]<=target[-1]+TOL):
            flags.append(key+"_REFERENCE_LABELS")
        weights = trial["connected"][key]["weights"]
        diagnostics[key] = dict(closed=closed,actual=last["actual"],residual=max(last["H"][:need]),drift=max(delta) if delta else None,
                                drift_depths=[p["actual"] for p in distinct[-2:]] if delta else [],
                                discrepancy=max(matches) if matches else None,
                                connected=weights[need-1] if weights else None)
    ceiling = final["vacuum"]+max(final["j"],final["t"],final["s"] or 0.)
    primary = [item["E"] for item in modes if item["E"]<=ceiling+TOL]
    extra = [x for x in replica if x<=ceiling+TOL]
    if (len(primary)!=len(extra) or len(extra)==len(replica) and len(extra)<trial["dim"]
            or any(abs(x-y)>=TOL for x,y in zip(primary,extra))):
        flags.append("REPLICA_COVERAGE")
    if abs(modes[0]["E"]-final["vacuum"])>=TOL:
        flags.append("NONVACUUM")
    if min(final["j"],final["t"])<=0 or final["s"] is None or final["s"]<=0:
        flags.append("GAP")
    if any(not isfinite(v) for row in steps for v in row.values() if v is not None and not isinstance(v,dict)):
        raise ValueError("nonfinite conversion")

    # This optional energy-dipole check never selects or changes any level.
    # It uses only the first complete L=1, internal singlet, raw odd cluster
    # ABOVE the identified scalar. Report absent/ambiguous branches as missing.
    descendant = dict(status="UNCOVERED",dimension=None)
    sidx = accepted_modes(modes,"S")
    z = ref["probes"].get("scalar_dipole")
    y = ref["probes"].get("vacuum_dipole")
    if not flags and len(sidx)>=2 and z and y and z["weights"]:
        a,e = (modes[i]["E"] for i in sidx[:2])
        cid = modes[sidx[1]]["cluster"]
        parents = [i for i in accepted_modes(modes,"L1") if modes[i]["cluster"]>cid]
        if parents:
            first = modes[parents[0]]["cluster"]
            cluster = [i for i in parents if modes[i]["cluster"]==first]
            energy = min(modes[i]["E"] for i in cluster)
            weight = sum(z["weights"][i] for i in cluster)
            leak = y["norm"]/z["norm"]
            clean = not any(k["cut"] or max(k["errors"].values())>=TOL
                            for k in modes if k["E"]<=energy+TOL)
            # The optional branch must also be covered by the second solve.
            edge = max(v["E"] for v in modes if v["cluster"]==first)+TOL
            p1 = [k["E"] for k in modes if k["E"]<=edge]
            p2 = [x for x in replica if x<=edge]
            covered = (len(p1)==len(p2) and all(abs(x-y)<TOL for x,y in zip(p1,p2))
                       and (len(p2)<len(replica) or len(replica)==trial["dim"]))
            test = (clean and covered and energy-e>TOL and weight>.5 and leak<.25)
            descendant = dict(status="DIAGNOSTIC" if test else "INCONCLUSIVE",
                              dimension=(e-a)/(energy-e) if test else None,
                              weight=weight,leakage_ratio=leak,replica_covered=covered)
    return dict(n=trial["n"],basis=trial["dim"],path=steps,
                verified_low_modes=not flags,flags=flags,coverage=[len(primary),len(extra)],
                diagnostics=diagnostics,dipole=descendant)
