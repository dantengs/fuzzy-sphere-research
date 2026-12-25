"""Audit the T migration smoke receipt without running code from its archive."""
import argparse
import json
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXPERIMENT = ROOT/"v0.4.0/scripts/spin5_t"
HISTORY = ROOT/"v0.4.0/results_cluster/spin5_t"
sys.path[:0] = [str(ROOT/"qa/n6"), str(EXPERIMENT)]
from audit import NODE, files_of, hashdata, listed, need
from stage import files


SHA = "265a7a95fe7ee9b7b90cedb45de37219d54aa17e"
RECEIPT = "b06033a14dcb9264f720299befa0a2cd479508821429a503c010e20a919ece3e"
JOIN = "8a18ba557227c33f2a013e1c26f148e9d7d8c272d4492dfe5f8d8f2f3c453fb8"
OBS = ("E","L2","C2","slope")


def sources(data,repo):
    need(data["revision"].decode().strip()==SHA,"wrong migration revision")
    index = listed(data["staged.sha256"])
    mapped = {dest:h for h,dest,src in files()}
    need(len(index)==58 and len(mapped)==53 and listed(data["snapshot/source.sha256"])==mapped,
         "source list differs")
    need(all(index[src]==h for h,_,src in files()),"wrong staging map")
    need(all(hashdata((ROOT/k).read_bytes())==v for k,v in index.items()),"local inputs differ")
    native = listed((ROOT/"qa/n6/cache.sha256").read_bytes())
    native["v0.4.0/tools/verify_native/join.so"] = JOIN
    need(listed(data["snapshot/native.sha256"])==native,"native inputs differ")
    if repo:
        archive = subprocess.check_output(["git","-C",str(ROOT),"-c","core.autocrlf=false",
                                           "archive","--format=tar",SHA,"--",*index])
        need(listed(data["deploy.sha256"])=={"source.tar":hashdata(archive)} and
             {k:hashdata(b) for k,b in files_of(archive).items()}==index,"Git inputs differ")
    return mapped


def workers(data,job,mapped):
    meta = dict(x.split("=",1) for x in data[f"logs/{job}.final"].decode().split() if "=" in x)
    lines = data[f"logs/t-smoke-{job}.out"].decode().splitlines()
    need(meta["JobId"]==job and meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0"
         and meta["NodeList"]==NODE and meta["CPUs/Task"]=="8" and meta["MinMemoryNode"]=="12G"
         and meta["ReqB:S:C:T"]=="0:0:*:1" and lines[-1]=="FINISHED "+job,"wrong Slurm status")
    pins = [json.loads(s.split(" ",1)[1]) for s in lines if s.startswith("PHYSICAL_CORES ")]
    need(len(pins)==5 and all(p==pins[0] for p in pins),"changed affinity")
    pin = pins[0]
    need(pin["host"].split(".")[0]==NODE and pin["task"]==len(set(pin["cpus"]))==
         len(set(pin["siblings"]))==8 and set(pin["cpus"])<=set(pin["allowed"]),"wrong cores")
    need(sum(s.startswith("test_") and s.endswith(" ... ok") for s in lines)==5 and "OK" in lines,
         "tensor tests missing")
    timings = {}
    for phase,mode in (("tensors","test"),("trial-03","solve"),("trial-04","solve"),
                       ("check-ab","check"),("check-spin","check")):
        imp = json.loads(data[f"{phase}/imports.json"])
        names = imp["loaded"]
        t = json.loads(data[f"{phase}/logs/{job}-{phase}.json"])
        need(t["job"]==job and t["node"]==NODE and t["stage"]==phase and t["cores"]==8
             and t["returncode"]==0 and t["elapsed"]>0 and 0<t["peak_kib"]<12*1024**2,phase)
        need(imp["root"]==meta["WorkDir"]+"/snapshot" and imp["mode"]==mode and
             t["command"][2:]==[imp["root"],mode,*imp["args"]] and
             set(names.values())<=mapped.keys(),f"imports {phase}")
        need(data[f"{phase}/inputs.sha256"]==data["snapshot/source.sha256"]+
             data["snapshot/native.sha256"],f"inputs {phase}")
        if phase=="trial-03":
            need("fsdmrg.ab" in names and "fsdmrg.run" in names,"AB backend")
        else:
            need(names["spin_dmrg.sweep"]=="v0.4.0/spin_dmrg/sweep.py","T backend")
        if mode=="check":
            need({"spin_dmrg.jt_verify","spin_dmrg.charged_verify","tools.verify_join"}<=names.keys(),
                 "verifier mismatch")
        timings[phase] = dict(wall_s=t["elapsed"],peak_kib=t["peak_kib"])
    return timings


def compare(data,job,phase,old,method):
    base = f"{phase}/trial-{job}"
    solve = json.loads(data[f"{base}/result.json"])
    check = json.loads(data[f"check-{method}/trial-{job}/check.json"])
    prior = json.loads((HISTORY/phase/f"trial-{old}"/"result.json").read_bytes())
    spin = method=="spin"
    identity = solve["identity"]
    need(identity["source"]==hashdata(data[f"{phase}/inputs.sha256"]) and
         identity["N"]==6 and identity["g"]==0.8614354464649371 and
         identity["settings"]["algo"]==method and identity["penalty_C2"]==(0 if spin else 8),
         "wrong model")
    # The older run could request an additional post-timing audit and omit a null option.
    def settings(d):
        cfg = d["identity"]
        return {**cfg,"source":None,"settings":{"center":None,**cfg["settings"],"audit":False}}
    need(settings(solve)==settings(prior),"different solve settings")
    rows = solve["rows"]
    need(len(rows)==len(prior["rows"])==3 and [r["sweeps"] for r in rows]==[2,4,6]
         and [r["M"] for r in rows]==identity["settings"]["caps"],"unexpected schedule")
    delta = [abs(r[k]-s[k]) for r,s in zip(rows,prior["rows"]) for k in OBS]
    need(all(d<=1e-8 for d in delta),"migration changed a DMRG observable")
    if spin:
        sweeps = json.loads(data[f"{base}/sweeps.json"])
        need([s["direction"] for s in sweeps]==["right","left"]*3 and
             all(len(s["records"])==5 and all(r["method"]=="block2-olsen" for r in s["records"])
                 for s in sweeps),"unexpected local solver")
    need(check["input_job"]==check["worker_job"]==job and check["source"]==phase and
         check["generation"]==3 and check["round"]==rows[-1] and check["reflected"]==spin and
         check["target"]==[12,0,0,-4 if spin else 4] and
         check["manifest"]==data[f"{base}/cp/generation_00000003/COMPLETE"].decode().strip(),
         "different checkpoint")
    measured = check["measured"]
    diffs = {k:measured["H" if k=="E" else k]-rows[-1][k] for k in OBS}
    need(diffs==check["difference"] and measured["slope"]==-measured["P"] and
         all(abs(v)<=1e-10 for v in diffs.values()),"endpoint mismatch")
    return dict(history_max=max(delta),endpoint_max=max(map(abs,diffs.values())),
                final={k:rows[-1][k] for k in OBS})


def audit(repo=False):
    raw = (HERE/"receipts/t-44727.tar.gz").read_bytes()
    need(hashdata(raw)==RECEIPT,"wrong archive")
    data = files_of(raw)
    need(listed(data.pop("receipts.sha256"))=={k:hashdata(v) for k,v in data.items()},"receipt digest")
    job = data["job"].decode().strip()
    mapped = sources(data,repo)
    return dict(job=job,sha=SHA,git_archive=repo,workers=workers(data,job,mapped),
                ab=compare(data,job,"trial-03",44651,"ab"),
                spin=compare(data,job,"trial-04",44668,"spin"))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",action="store_true",help="also verify the measured Git archive")
    print(json.dumps(audit(parser.parse_args().repo),indent=2))
