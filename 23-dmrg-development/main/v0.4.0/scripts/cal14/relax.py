"""Compare preconditioned T sweeps at fixed g. Only a final C2 weight of 8 can enter matching."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from move import single
from plans import identity, validate
from policy import digest, need, read, save


def plan(name,base,lam,caps,*,resume=False,rounds=2,threshold=None,noise=None):
    path = Path(base)
    src = path/"plan.json"
    p = validate(read(src))
    need(path.name==base and p["name"]==base and p["source"]==digest("inputs.sha256")
         and p["settings"]["full_fci"] is False, "wrong initial setup")
    need(p["N"] in (6,12,14) and lam in (.5,1.,2.,4.,8.) and rounds in (1,2,3),"unsupported method")
    for k in ("original","original_hash","readout","readout_sha","proof","proof_sha","parent_penalty"):
        p.pop(k,None)
    p.update(name=name,parent=None,parent_hashes={},caps=dict(p["caps"],stress=caps),
             generator=digest(Path(__file__)),relax=digest("relax.sha256"),rounds=rounds,
             aux_C2=lam,base=base,base_sha=digest(src))
    if threshold is not None:
        need(1e-18<=threshold<=1e-10,"invalid threshold")
        p["settings"]["threshold"] = threshold
    if noise is not None:
        need(0.<=noise<=1e-5,"invalid noise")
        p["settings"]["later_noise"] = noise
    if resume:
        fp = path/"stress"/"result.json"
        r = read(fp)
        prev = r["identity"]
        need(prev["role"]=="stress" and prev["plan"]==digest(src) and prev["g"]==p["g"]
             and r["rows"][-1]["M"]<=caps[0],"different parent or smaller M")
        p.update(parent=base,parent_hashes=dict(stress=digest(fp)),parent_penalty=prev["penalty"])
    validate(p)
    Path(name).mkdir()
    save(Path(name)/"plan.json",p)
    print("PLAN",name,base,p["g"],lam,caps,rounds,digest(Path(name)/"plan.json"))


def run(tag):
    start = perf_counter()
    root = Path(tag)
    p,id_,parent,old,fp = identity(root,"stress",os.environ["SLURM_JOB_ID"],
                                   int(os.environ["SLURM_CPUS_PER_TASK"]))
    need(p["relax"]==digest("relax.sha256") and p["base_sha"]==digest(Path(p["base"])/"plan.json")
         and p["generator"]==digest(Path(__file__)), "modified T preconditioner")
    out = root/"stress"
    out.mkdir()
    save(out/"input.json",p)
    id_.update(relax=p["relax"],preconditioner=p["aux_C2"]!=8.)
    caps = p["caps"]["stress"]

    def decide(row,prior,rows):
        last = row["M"]==caps[-1]
        target = p["rounds"] if last else (2 if row["M"]==1000 else 1)
        stop = row["sweeps"]>=2*target
        if not stop and last and row["stable"] and abs(row["L2"][0]-6)<.01 and abs(row["C2"][0])<.01:
            stop = True
        row["action"] = ("finish" if last else "raise") if stop else "repeat"
        save(out/f"round-{len(rows)+1}.json",row)
        return row["action"]

    with TemporaryDirectory(prefix="dqcpT-") as tmp:
        result = single(out,id_,p["settings"],parent,old,tmp,caps=caps,decide=decide,
                        stress_penalty=p["aux_C2"],parent_penalty=p.get("parent_penalty"))
    if fp:
        need(digest(fp)==id_["parent_digest"],"changed parent")
    mani = sorted((out/"checkpoints").glob("generation_*/manifest.json"))[-1]
    row = result["rows"][-1]
    need(row["action"]=="finish" and row["M"]==caps[-1] and id_["penalty"]==p["aux_C2"], "unfinished")
    save(out/"result.json",dict(result,identity=id_,manifest=digest(mani),elapsed=perf_counter()-start))
    print("FINISHED",tag,row,flush=True)


if __name__=="__main__":
    run(sys.argv[1])
