"""Independent full-space checks on sealed states and the blinded neutral comparison."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from assess import assess, accepted_modes
from independent import Check
from control_replay import replay
from neutral import Shell
from scipy.sparse.linalg import LinearOperator, eigsh


def need(ok):
    if not ok:
        raise ValueError("small-size control audit")


def json_doc(raw):
    def unique(pairs):
        d = dict(pairs)
        need(len(d)==len(pairs))
        return d
    return json.loads(raw,object_pairs_hook=unique,parse_constant=lambda _:need(False))


def near(a,b,tol=1.e-9):
    x,y = np.asarray(a,float),np.asarray(b,float)
    need(x.shape==y.shape and np.all(np.isfinite(x)) and np.all(np.isfinite(y)))
    need(np.all(abs(x-y)<=tol*np.maximum(1.,abs(y))))


def eligible(probe,measured):
    near(measured,probe["norm"])
    present = probe["weights"] is not None
    need(np.isfinite(probe["norm"]) and probe["norm"]>=0)
    need(present==(probe["norm"]>1.e-12)==(measured>1.e-12))
    return present


def check_states(n,trial,archive):
    c = Check(n)
    need(trial["dim"]==len(c.basis))
    with np.load(archive,allow_pickle=False) as z:
        need({"J","S","T","basis"}.issubset(z.files))
        need(np.array_equal(c.basis,z["basis"]))
        states = {k:z[k] for k in ("S","T","J")}
    vac = states["S"][:,0]
    archival = {}
    for k,label in {"S":(0,0,1),"T":(6,0,1),"J":(2,3,-1)}.items():
        x = states[k]
        need(np.all(np.isfinite(x)) and x.dtype==np.float64 and x.shape[0]==len(c.basis))
        hist = trial["paths"][k]
        need([d["depth"] for d in hist]==[1,2,4,8,12,16,24,32,48,64])
        meta = trial["termination"][k]
        need(1<=meta["completed"]<=64)
        need(meta["termination"] in ("ambient_rank","numerical_deflation","requested"))
        need(np.isfinite(meta["closure_residual"]) and meta["closure_residual"]>=0)
        for i,d in enumerate(hist):
            need(d["actual"]==min(d["depth"],meta["completed"]))
            need(d["reached"]==(d["actual"]==d["depth"]))
            need(1<=d["label_rank"]<=d["raw_rank"]<=meta["rank"])
            need(d["roots"]==sorted(d["roots"]) and d["roots"][0]>=-1.e-9)
            need(0<=d["galerkin"]<1.e-9)
            for key in ("H","L2","C2","PH"):
                need(len(d[key])==len(d["roots"]))
                need(all(np.isfinite(t) and t>=0 for t in d[key]))
            if i:
                old = hist[i-1]
                need(d["label_rank"]>=old["label_rank"] and d["raw_rank"]>=old["raw_rank"])
                need(all(v<=w+1.e-9 for v,w in zip(d["roots"],old["roots"])))
                if d["actual"]==old["actual"]:
                    near(d["roots"],old["roots"])
        final = hist[-1]
        e = np.asarray(final["roots"])
        need(x.shape[1]==len(e))
        near(x.T@x,np.eye(len(e)))
        h = c.h(x)
        near(x.T@h,np.diag(e))
        # Check the archived vectors themselves, separately from replay.
        # Relative agreement must not hide crossings of a strict cutoff.
        residuals = {"H":np.linalg.norm(h-x*e,axis=0).tolist()}
        for act,num,key in zip(c.actions(x),label,("L2","C2","PH")):
            residuals[key] = np.linalg.norm(act-x*num,axis=0).tolist()
        flags = []
        for name,values in residuals.items():
            near(values,final[name])
            for idx,(actual,declared) in enumerate(zip(values,final[name])):
                if (actual<1.e-8)!=(declared<1.e-8):
                    flags.append(k+"_ARCHIVE_"+name+"_"+str(idx)+"_SENSITIVE")
                if idx<(2 if k=="S" else 1) and actual>=1.e-8:
                    flags.append(k+"_ARCHIVE_"+name+"_"+str(idx)+"_RESIDUAL")
        archival[k] = dict(flags=flags,errors=residuals)
        raw = c.probe(vac,k)
        raw -= vac*(vac@raw)/(vac@vac)
        norm = float(np.linalg.norm(raw))
        probe = trial["connected"][k]
        if eligible(probe,norm):
            near((x.T@raw/norm)**2,probe["weights"])
    # Keep the original pairing probe and test the energy quadrupole
    # separately on the improved vacuum. Check the density term directly.
    probe = trial["connected"]["Tpair"]
    def remove_mean(op):
        return op-vac*((vac@op)/(vac@vac))
    pair = remove_mean(c.probe(vac,"Tpair"))
    full = remove_mean(c.probe(vac,"T"))
    density = remove_mean(c.probe(vac,"Tdensity"))
    near(full+pair,density)
    size = np.linalg.norm(pair)
    if eligible(probe,size):
        near((states["T"].T@(pair/size))**2,probe["weights"])
    closure = trial["quadrupoles"]
    near(float(np.linalg.norm(density)),closure["density_norm"])
    near(float(full@pair),closure["dot"])
    need(0<=closure["initial_defect"]<=1.e-10)
    verified = replay(c,n,trial,states,archive)
    for k in archival:
        verified[k]["archived"] = archival[k]
        verified[k]["flags"].extend(archival[k]["flags"])
    return verified



def reference_check(n,raw,archive,seed):
    """Reapply distinct trial-end operators to the entire reference eigenspace."""
    shell = Shell(n)
    d = len(shell.states)
    with np.load(archive,allow_pickle=False) as z:
        need(sorted(z.files)==["basis","modes"])
        need(np.array_equal(z["basis"],shell.states))
        vec = z["modes"]
    modes = raw["modes"]
    need(vec.shape==(d,len(modes)) and vec.dtype==np.float64 and np.all(np.isfinite(vec)))
    near(vec.T@vec,np.eye(len(modes)),1.e-7)
    e = np.array([x["E"] for x in modes])
    # Independent generator actions in the neutral representation. Chunk
    # the columns to avoid retaining several tall dense copies of each.
    reduced = np.empty((len(modes),len(modes)))
    crosses = []
    def consistency(values,subset,key):
        original = [m["errors"][key] for m in subset]
        near(values,original)
        if any((u<1.e-7)!=(v<1.e-7) for u,v in zip(values,original)):
            crosses.append("REFERENCE_"+key+"_SENSITIVE")
    for i in range(0,len(modes),8):
        sl = slice(i,min(i+8,len(modes)))
        x = vec[:,sl]
        hx = shell.h(x)
        reduced[:,sl] = vec.T@hx
        near((x*hx).sum(axis=0),e[sl])
        consistency(np.linalg.norm(hx-x*e[sl],axis=0),modes[sl],"H")
        for k,y in zip(("L2","C2","PH"),
                       (shell.squared(shell.angular,x),shell.squared(shell.spin,x),x[shell.parity])):
            numbers = np.array([m["labels"][k] for m in modes[sl]])
            own = (x*y).sum(axis=0)
            near(own,numbers)
            for target in {"L2":(0,2,6),"C2":(0,3),"PH":(-1,1)}[k]:
                if np.any((np.abs(own-target)<1.e-7)!=(np.abs(numbers-target)<1.e-7)):
                    crosses.append("REFERENCE_"+k+"_LABEL_SENSITIVE")
            consistency(np.linalg.norm(y-x*numbers,axis=0),modes[sl],k)
    ids = [m["cluster"] for m in modes]
    prior = np.asarray(raw["pre_rotation"])
    need(prior.shape==e.shape and np.isfinite(prior).all() and np.all(np.diff(prior)>=0))
    reconstructed = [0]
    for left,right in zip(prior,prior[1:]):
        reconstructed.append(reconstructed[-1]+int(right-left>1.e-8))
    need(ids==reconstructed)
    near(np.linalg.eigvalsh(reduced),prior)
    for cid in set(ids):
        cls = [m for m in modes if m["cluster"]==cid]
        need(all(m["cut"]==(cid==ids[-1] and len(modes)<d) for m in cls))
        indices = np.flatnonzero(np.asarray(ids)==cid)
        near(np.linalg.eigvalsh(reduced[np.ix_(indices,indices)]),prior[indices])
        need(max(v["E"] for v in cls)-min(v["E"] for v in cls)<=len(cls)*1.01e-8)
    # Reconstruct the three connected probes independently, without using
    # reference probes to infer their direction or choose levels.
    s = accepted_modes(modes,"S")
    if s:
        vac = vec[:,s[0]]
        pair,energy = shell.stress(vac),shell.quadrupole(vac)
        other = Check(n)
        need(np.array_equal(other.basis,shell.states))
        near(other.probe(vac,"Tpair"),pair)
        near(other.probe(vac,"T"),energy)
        near(other.probe(vac,"Tdensity"),energy+pair)
        del other
        for name,op in (("S",shell.potential(vac)),("J",vac*shell.current),
                        ("T",energy.copy()),("Tpair",pair.copy()),("Tdensity",energy+pair)):
            op -= vac*(vac@op)
            length = np.linalg.norm(op)
            p = raw["probes"][name]
            if eligible(p,length):
                near((vec.T@op/length)**2,p["weights"])
        for j,key in enumerate(("vacuum_dipole","scalar_dipole")):
            if len(s)<=j:
                need(key not in raw["probes"])
                continue
            v = shell.dipole(vec[:,s[j]])
            length = float(np.linalg.norm(v))
            p = raw["probes"][key]
            if eligible(p,length):
                need(length>0)
                near((vec.T@v/length)**2,p["weights"])
    else:
        need(not raw["probes"])
    # The repeated eigensolve uses no trial roots. A different operator,
    # seed, Krylov window and start vector test the low-level coverage.
    if d<=1024:
        return np.linalg.eigvalsh(shell.h(np.eye(d))).tolist(),sorted(set(crosses))
    start = np.random.Generator(np.random.PCG64(seed)).normal(size=d)
    op = LinearOperator((d,d),matvec=shell.h,dtype=np.float64)
    e2 = eigsh(op,k=48,which="SA",tol=1.e-12,ncv=128,v0=start,
               return_eigenvectors=False,maxiter=3000)
    return sorted(map(float,e2)),sorted(set(crosses))


def check_dipole(r,ref,replica):
    """Rebuild the diagnostic by cluster, before additional veto flags."""
    data = r["dipole"]
    scalar = ref["indices"]["S"]
    z = ref["probes"].get("scalar_dipole",{})
    y = ref["probes"].get("vacuum_dipole",{})
    modes = ref["modes"]
    candidates = {}
    if r["verified_low_modes"] and len(scalar)>=2 and y and z.get("weights"):
        start = modes[scalar[1]]["cluster"]
        for i in ref["indices"]["L1"]:
            c = modes[i]["cluster"]
            if c>start:
                candidates.setdefault(c,[]).append(i)
    if not candidates:
        need(data==dict(status="UNCOVERED",dimension=None))
        return
    cid = min(candidates)
    exc = modes[scalar[1]]["E"]
    ground = modes[scalar[0]]["E"]
    line = min(modes[i]["E"] for i in candidates[cid])
    strength = sum(z["weights"][i] for i in candidates[cid])
    leak = y["norm"]/z["norm"]
    near(data["weight"],strength)
    near(data["leakage_ratio"],leak)
    edge = max(q["E"] for q in modes if q["cluster"]==cid)+1.e-7
    original = [q["E"] for q in modes if q["E"]<=edge]
    second = [v for v in replica if v<=edge]
    covered = (len(original)==len(second)
               and (len(second)<len(replica) or len(replica)==ref["dim"])
               and all(abs(u-v)<1.e-7 for u,v in zip(original,second)))
    need(data["replica_covered"]==covered)
    clean = all(not q["cut"] and max(q["errors"].values())<1.e-7
                for q in modes if q["E"]<=line+1.e-7)
    if covered and clean and strength>.5 and leak<.25 and line-exc>1.e-7:
        need(data["status"]=="DIAGNOSTIC")
        near(data["dimension"],(exc-ground)/(line-exc))
    else:
        need(data["status"]=="INCONCLUSIVE" and data["dimension"] is None)


def validate(trial,reference,repeated,checks):
    replica,reference_flags = repeated
    need(reference["dim"]==trial["dim"])
    modes = reference["modes"]
    need(len(modes)==(trial["dim"] if trial["dim"]<=1024 else 48))
    for key in ("J","T","S","L1"):
        need(reference["indices"][key]==accepted_modes(modes,key))
    for i,m in enumerate(modes):
        need(np.isfinite(m["E"]) and m["E"]>=-1.e-9)
        need(set(m["labels"])=={"L2","C2","PH"} and set(m["errors"])=={"H","L2","C2","PH"})
        need(all(np.isfinite(x) and x>=0 for x in m["errors"].values()))
        need(all(np.isfinite(x) for x in m["labels"].values()))
        if i:
            need(m["E"]>=modes[i-1]["E"]-1.e-7)
            need(m["cut"]>=modes[i-1]["cut"])
    r = assess(trial,reference,replica)
    check_dipole(r,reference,replica)
    need(r["verified_low_modes"]==(not r["flags"]))
    for key,diag in r["diagnostics"].items():
        hist = trial["paths"][key]
        count = 2 if key=="S" else 1
        first_by_rank = {}
        for step in reversed(hist):
            if len(step["roots"])>=count:
                first_by_rank[step["label_rank"]] = step
        recent = [first_by_rank[k] for k in sorted(first_by_rank)[-2:]]
        if len(recent)<2:
            need(diag["drift"] is None and not diag["drift_depths"])
        else:
            need(diag["drift_depths"]==[z["actual"] for z in recent])
            change = max(abs(i-j) for i,j in zip(recent[0]["roots"][:count],recent[1]["roots"][:count]))
            need(change==diag["drift"])
    for item,step in zip(r["path"],trial["paths"]["S"]):
        j = next(v for v in trial["paths"]["J"] if v["depth"]==step["depth"])
        t = next(v for v in trial["paths"]["T"] if v["depth"]==step["depth"])
        e = step["roots"]
        gj,gt = j["roots"][0]-e[0],t["roots"][0]-e[0]
        near([item["vacuum"],item["j"],item["t"]],[e[0],gj,gt])
        if len(e)>1:
            near(item["s"],e[1]-e[0])
        else:
            need(item["s"] is None)
        for ref,g,unit in (("DS_J",gj,2),("DS_T",gt,3)):
            if len(e)>1 and g>0:
                near(item[ref],(e[1]-e[0])/(g/unit))
            else:
                need(item[ref] is None)
        if min(gj,gt)>0:
            near(item["ratio"],(gt/3)/(gj/2))
        else:
            need(item["ratio"] is None)
    r["replay"] = checks
    r["replica"] = replica
    r["pre_rotation"] = reference["pre_rotation"]
    r["reference"] = dict(modes=modes,indices=reference["indices"],probes=reference["probes"])
    r["termination"] = trial["termination"]
    r["connected"] = trial["connected"]
    r["quadrupoles"] = trial["quadrupoles"]
    r["trial_paths"] = trial["paths"]
    r["crosscheck"] = {}
    r["flags"].extend(reference_flags)
    for info in checks.values():
        r["flags"].extend(info["flags"])
    if r["verified_low_modes"]:
        found = {}
        for k,ix in (("S",1),("J",0),("T",0)):
            picks = reference["indices"][k]
            e = modes[picks[ix]]["E"]
            found[k] = e
            cluster = [i for i in picks if modes[i]["cluster"]==modes[picks[ix]]["cluster"]]
            need(len(cluster)==(2 if k=="J" else 1))
            probe = reference["probes"][k]
            if probe["weights"] is not None and trial["connected"][k]["weights"] is not None:
                # A neutral J multiplet has two zero weights. Only its total
                # residue is invariant under a change of Cartan basis.
                u = sum(probe["weights"][i] for i in cluster)
                v = trial["connected"][k]["weights"][ix]
                r["crosscheck"][k] = dict(trial=v,reference=u)
                if abs(v-u)>1.e-5*max(1.,abs(u)):
                    r["flags"].append(k+"_WEIGHT")
            else:
                r["flags"].append(k+"_PROBE_MISSING")
        # Compare both definitions on the very same improved state.
        index = reference["indices"]["T"][0]
        probe = reference["probes"]["Tpair"]
        trial_pair = trial["connected"]["Tpair"]["weights"]
        u = probe["weights"][index] if probe["weights"] is not None else None
        v = trial_pair[0] if trial_pair is not None else None
        r["crosscheck"]["Tpair"] = dict(trial=v,reference=u)
        if u is None or v is None:
            r["flags"].append("Tpair_PROBE_MISSING")
        elif abs(v-u)>1.e-5*max(1.,abs(u)):
            r["flags"].append("Tpair_WEIGHT")
        ground = modes[reference["indices"]["S"][0]]["E"]
        for key,ch,unit in (("DS_J","J",2),("DS_T","T",3)):
            delta = found[ch]-ground
            v = r["path"][-1][key]
            u = unit*(found["S"]-ground)/delta if delta>0 else None
            r["crosscheck"][key] = dict(trial=v,reference=u)
            if u is None or v is None or abs(v-u)>1.e-6*max(1.,abs(u)):
                r["flags"].append(key+"_RATIO")
        jgap = found["J"]-ground
        tgap = found["T"]-ground
        v = r["path"][-1]["ratio"]
        u = (tgap/3)/(jgap/2) if min(tgap,jgap)>0 else None
        r["crosscheck"]["ratio"] = dict(trial=v,reference=u)
        if u is None or v is None or abs(v-u)>1.e-6*max(1.,abs(u)):
            r["flags"].append("SCALE_RATIO")
    r["verified_low_modes"] = not r["flags"]
    if r["flags"]:
        r["dipole"] = dict(status="UNCOVERED",dimension=None)
    return r


def run(label,inputs,out):
    case = json_doc(Path(__file__).with_name("cases.json").read_bytes())
    need(set(inputs)==set(case["inputs"]))
    data,hashes,replicas,replays = {},{},{},{}
    for name,p in inputs.items():
        raw = (p/"result.json").read_bytes()
        hashes[name] = sha256(raw).hexdigest()
        d = json_doc(raw)
        spec = case["inputs"][name]
        need(d["label"]==name and d["case"]==spec and d["schema"]=="so3-control/1")
        n = spec["n"]
        need(d["result"]["n"]==n)
        need(sorted(x.name for x in p.iterdir())==["result.json","states.npz"])
        archive = p/"states.npz"
        need(d["vector_hash"]==sha256(archive.read_bytes()).hexdigest())
        row = data.setdefault(n,{})
        kind = spec["kind"]
        need(kind not in row)
        if kind=="trial":
            replays[n] = check_states(n,d["result"],archive)
        else:
            need(kind=="reference" and d["result"]["seed"]==spec["seed"])
            replicas[n] = reference_check(n,d["result"],archive,case["second_seeds"][str(n)])
        row[kind] = d["result"]
    need(sorted(data)==case["sizes"])
    summaries = [validate(row["trial"],row["reference"],replicas[n],replays[n]) for n,row in sorted(data.items())]
    checks = ["basis","clusters","connected","dipole","full_residual","labels","nested","neutral","quadrupoles","ratio","replay","replica","termination"]
    need(checks==case["checks"])
    conversion = sha256(json.dumps(summaries,allow_nan=False,sort_keys=True,
                                   separators=(",",":")).encode("ascii")).hexdigest()
    result = dict(schema="so3-control-audit/1",verified=True,inputs=hashes,
                  sizes=case["sizes"],checks=checks,calibration=conversion,assessments=summaries)
    with (out/"audit.json").open("x",encoding="ascii") as f:
        f.write(json.dumps(result,sort_keys=True,allow_nan=False,indent=2)+"\n")
