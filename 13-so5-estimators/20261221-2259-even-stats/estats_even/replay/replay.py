"""Read-only diagnostic of a frozen MC archive. Never opens a spectral result.
C22 uses the ordered real connected derivative at offset i=5. S_main uses
only the previously sealed, fixed-v derivative, without re-solving a pencil.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import traceback

import numpy as np
import audit as fixed
from audit import require, error
from frontend import archive
from decisions import log_prob, rotated, rotations, verify

ROOT = Path.cwd().resolve()
BASE = ROOT/"estats_even/replay"
SCALAR = ROOT/"scalar_pairs/job-43258/scalar_pairs"
MC = {5:ROOT/"score/fresh01", 8:ROOT/"evenmc/mc"}
HOST = os.environ["SLURMD_NODENAME"]
LIMIT = 2e-8
HISTORY = ("accepted","collective_accept","slice_steps","collective_step","rng_words","field_sha256")
PAIRS = [[100-i,100+i] for i in range(12)]
MODES = {5:[0,2,4],8:[0,2,4,6]}


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    with path.open("x") as f:
        json.dump(data,f,sort_keys=True,allow_nan=False,default=lambda x:x.tolist(),indent=2)


def peak(series):
    if series is None:
        return None
    require(np.isfinite(series).all(),"nonfinite influence")
    x = abs(series)
    if x.max()==0:
        return None
    # A tie always goes to the first chain, then the earliest measurement.
    return tuple(map(int,np.unravel_index(np.argmax(x), x.shape)))


def select(n, stats, resources, out):
    require(peak(np.array([[-2.,0],[2.,1.]]))==(0,0) and
            peak(None) is None and peak(np.zeros((2,2))) is None,"selection_rule")
    agg = MC[n]/"aggregate"
    receipt = read(stats/"receipt.json")
    require(receipt["n"]==n and receipt["all_trace_rows_checked"] and
            receipt["lock"]==archive.digest(ROOT/"estats_even/v1/LOCK.sha256"), "statistical_source")
    for k in ("trace","combined","meta"):
        path = agg/(k+(".json" if k=="meta" else ".npz"))
        require(archive.digest(path)==receipt["inputs"][k],"archive_identity")
    with np.load(agg/"trace.npz",allow_pickle=False) as tr, \
         np.load(agg/"combined.npz",allow_pickle=False) as mean:
        a, b = mean["late"][0,5,1], mean["one"][0,5,1]
        h = tr["two"][:,:,5,1,1] - mean["two"][0,5,1,1]
        h -= (tr["late"][:,:,5,1]-a)*b
        h -= a*(tr["one"][:,:,5,1]-b)
        c22 = tr["weight"]*h.real
    with np.load(stats/"sealed/influences.npz",allow_pickle=False) as tr:
        s = tr["S_main"] if "S_main" in tr.files else None
    require(c22.shape==(64,288) and (s is None or s.shape==(64,288)),"influence_shape")
    indices = dict(C22_i5=peak(c22), S_main=peak(s), first=(0,0))
    selected, missing = {}, []
    for key, pair in indices.items():
        if pair is None:
            missing.append(key)
            continue
        chain,t = pair
        host = resources[chain]["node"].split(".")[0]
        require(host==f"example-node-384-{chain%5}" and
                resources[chain]["source"]["chain_id"]==chain,"origin")
        selected.setdefault(pair,dict(chain=chain,t=t,node=host,criteria=[]))["criteria"].append(key)
    record = dict(aggregate=archive.digest(agg/"seal"), stats=archive.digest(stats/"seal"),
                  targets=list(selected.values()), missing=missing)
    save(out/"sealed/selection.json",record)
    save(out/"dispatch.json",dict(nodes=sorted({item["node"] for item in selected.values()}),
                                  unique=len(selected), missing=missing))


def source(n, chain, origin, blas):
    src = MC[n]
    folder = src/"chains"/str(chain)
    part = read(src/f"part{chain%5}.json")
    resource = origin[chain]
    rec = resource["source"]
    logs = list((folder/"logs").glob("*.json"))
    require(len(logs)==1,"attempt_count")
    log = read(logs[0])
    cfg = read(folder/"input.json")["config"]
    plan = read(ROOT/"p03/plan.json")["mc"]
    reg = (dict(root_seed=202612211800,task_id="so5_confirm_5g1_d1") if n==5
           else read(ROOT/"even_plan.json")["n8_mc"])
    expected = dict(plan,n=n,relatives=MODES[n],chain_id=chain,trace=2 if chain==0 else 1,
                    root_seed=reg["root_seed"],task_id=reg["task_id"])
    require(cfg==expected and cfg["pairs"]==PAIRS and cfg["bridge_geometry"]=="orbital_rotating"
            and cfg["bridge_weight"]==.25 and cfg["bridge_theta0"]==.9,"effective_configuration")
    require(rec["chain_id"]==chain and log["attempt_id"]==rec["attempt"] and
            log["status"]=="COMPLETE" and log["exit_code"]==log["solver"]["resumed"]==0 and
            log["solver"]["sweeps"]==1600 and log["solver"]["measurements"]==288,"chain_identity")
    require(HOST==f"example-node-384-{chain%5}" and part["node"]==resource["node"]==log["node"]
            and HOST==log["node"].split(".")[0] and log["slurm"]["JOB_ID"]==part["job"]
            and log["slurm"]["JOB_PARTITION"]=="normal" and chain in part["ids"],"original_host")
    receipt,data = archive.generation(folder)
    for k in ("run_id","generation","input_sha256","attempt","binary_sha256","blas_sha256"):
        require(receipt[k]==rec[k],"receipt_"+k)
    require(rec["checkpoint_sha256"]==receipt["sha256"] and receipt["measurements"]==288,
            "checkpoint")
    solver = ROOT/("solver" if n==5 else "pqham/v04/build/combined")
    for idx,key,path in ((0,"binary_sha256",solver),(3,"blas_sha256",blas)):
        require(Path(log["cmd"][idx]).resolve()==path.resolve() and
                log[key]==rec[key]==archive.digest(path),key)
    require(rec["input_sha256"]==archive.digest(folder/"input.bin"),"input_hash")
    require(("layers" in data)==("greens" in data)==(chain==0),"trace_mode")
    return folder, data, rec, part["job"]


def recover(folder, data, times, private):
    wanted = sorted(set(i for t in times for i in range(max(t-1,0),t+1)))
    indices = np.array(wanted,dtype="<i4")
    history = private/"history.bin"
    archive.atomic(history,archive.pack(dict({k:data[k] for k in HISTORY},indices=indices)))
    # audit_fields verifies all 1,600 recorded RNG states and all 288 SHA-256
    # digests. It reconstructs from committed decisions, without a sampler.
    payload = subprocess.check_output([ROOT/"audit_fields",folder/"input.bin",history,
                                       "--stdout","-"],stderr=subprocess.PIPE)
    fields = np.frombuffer(payload,dtype="<f8").reshape(len(indices),200,-1)
    for i,x in zip(wanted,fields):
        require(hashlib.sha256(x.tobytes()).digest()==data["field_sha256"][i].tobytes(),"field_hash")
    return dict(zip(wanted,fields))


def check(n, chain, t, folder, data, fields, u, blas, private):
    old = dict(one=data["singlet_one"][t,11::-1],late=data["singlet_one"][t,11:],
               two=data["singlet_two"][t],j=data["spin"][t,:,3],energy=data["energy"][t],
               weight=data["weight"][t])
    with np.load(MC[n]/"aggregate/trace.npz",allow_pickle=False) as trace:
        for k,x in old.items():
            require(np.array_equal(trace[k][chain,t],x),"trace_"+k)
    x = fields[t]
    require(x.shape==(200,8*n*(2*n-1)),"field_shape")
    sweeps = verify(n,u,data,fields[t-1].copy(),t,x) if t else None
    steps = fixed.layers(n,x)
    target, weight = log_prob(rotated(steps,u))
    m = 1025+2*t
    err = dict(logw=abs(target-data["target"][m]),weight=abs(weight-old["weight"]),
               sweep_weight=abs(weight-data["reweight"][m]),
               bridges=error(archive.read(folder/"input.bin")["bridges"],u[1:]))
    if sweeps:
        err["target_err"] = sweeps["target_err"]
    up,down = fixed.propagators(steps,0), fixed.propagators(steps,1)
    jm = fixed.current(n,up[:,2],down[:,3])
    err.update(jm=error(data["components"][t,:,9:12],jm),j=error(old["j"],jm.mean(1)))
    if chain==0:
        err.update(layers=error(data["layers"][t],steps),greens=error(data["greens"][t],up))
    # First feed the independent dense-QR Green functions to the CG-Wick
    # implementation. Cross-check with its field mode (native Green solver).
    archive.atomic(private/"greens.bin",archive.pack(dict(pairs=np.array(PAIRS,dtype="<i4"),greens=up)))
    archive.atomic(private/"field.bin",archive.pack(dict(fields=x)))
    def contract(args, name):
        path = private/(name+".bin")
        subprocess.run([SCALAR,*args,path],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
        result = archive.read(path)
        labels = [[0,k] for k in MODES[n]]+[[1,k] for k in range(n)]
        require(np.array_equal(result["channels"],labels) and np.array_equal(result["pairs"],PAIRS),
                "cg_order")
        return result
    dense = contract(["greens",private/"greens.bin"],"dense")
    native = contract(["field",folder/"input.bin",private/"field.bin",blas],"native")
    for key in ("one","late","two"):
        err["native_"+key] = error(native[key],dense[key])
    v,num = len(MODES[n]),2*n*(2*n-1)
    a,b,c = (dense[k] for k in ("one","late","two"))
    err.update(one=error(old["one"],a[:,:v]), late=error(old["late"],b[:,:v]),
               two=error(old["two"],c[:,:v,:v]),energy=error(old["energy"],b[0,v]-b[0,0]),
               number_a=error(a[:,v:].sum(1),np.full(12,num)),
               number_b=error(b[:,v:].sum(1),np.full(12,num)),
               sum_row=error(c[:,:,v:].sum(2),num*b),sum_col=error(c[:,v:,:].sum(1),num*a))
    if n==8:
        err.update(v6_row=error(old["two"][:,3],c[:,3,:v]),v6_col=error(old["two"][:,:,3],c[:,:v,3]))
    require(np.isfinite(list(err.values())).all(),"nonfinite_errors")
    return dict(passed=bool(max(err.values())<LIMIT),ordered=12*v*v, errors=err,
                condition=data["condition"][t], two_sweeps=sweeps,
                first_without_prior_measurement=(t==0),field_match=True,stored_green=(chain==0))


def replay(n, targets, origin, blas, out):
    records, by_key = [], {}
    for chain in sorted({x["chain"] for x in targets}):
        chosen = [x for x in targets if x["chain"]==chain]
        require(all(x["node"]==HOST and 0<=x["t"]<288 for x in chosen),"target")
        folder,data,rec,job = source(n,chain,origin,blas)
        with tempfile.TemporaryDirectory(dir=out/"sealed") as tmp:
            fields = recover(folder,data,[x["t"] for x in chosen],Path(tmp))
        u = rotations(n)
        for x in chosen:
            t = x["t"]
            try:
                with tempfile.TemporaryDirectory(dir=out/"sealed") as tmp:
                    report = check(n,chain,t,folder,data,fields,u,blas,Path(tmp))
                issue = None
            except Exception as e:
                report = dict(passed=False,check_error=type(e).__name__)
                issue = dict(trace=traceback.format_exc(),stderr=str(getattr(e,"stderr","")))
            records.append(dict(target=x,source=rec,source_job=job,host=HOST,issue=issue,report=report,
                                field_sha256=data["field_sha256"][t].tobytes().hex()))
            for key in x["criteria"]:
                by_key[key] = report
        del data
    passed = bool(by_key) and all(v["passed"] for v in by_key.values())
    save(out/"sealed/evidence.json",records)
    save(out/"blind.json",dict(passed=passed,checks=by_key,unique=len(records),host=HOST,n=n))
    require(passed,"fixed-field validation failed")


if __name__=="__main__":
    stage, blas = sys.argv[1:3]
    require(os.uname().nodename.split(".")[0]==HOST and fixed.PLAN["cutoff"]==LIMIT,"environment")
    out = BASE/("job-"+os.environ["SLURM_JOB_ID"])
    (out/"sealed").mkdir()
    n = 5 if stage=="test5" else 8
    origin = read(MC[n]/"aggregate/meta.json")["resources"]
    require(len(origin)==64,"chain_count")
    if stage=="test5":
        # Exercise selector logic on the old MC archive, without using its
        # peaks as additional replay targets. Exactly one archived field.
        select(5,ROOT/"estats_even/job-43304",origin,out)
        replay(5,[dict(chain=0,t=1,node="example-node-384-0",criteria=["chain0_t1"])],
               origin,Path(blas),out)
    elif stage=="select8":
        select(8,ROOT/"estats_even"/("job-"+sys.argv[3]),origin,out)
    elif stage=="replay8":
        rec = read(BASE/("job-"+sys.argv[3])/"sealed/selection.json")
        require(rec["aggregate"]==archive.digest(MC[8]/"aggregate/seal"),"selected_archive")
        replay(8,[x for x in rec["targets"] if x["node"]==HOST],origin,Path(blas),out)
    else:
        raise ValueError("stage")
