"""Same-seed, single-core A/B test of sampling paths. No permanent trajectories."""
import argparse
import hashlib
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

from frontend import config
from frontend.archive import digest, generation, write_json
from frontend.run import launch


def fingerprints(arrays):
    return {k:[a.dtype.str,list(a.shape),hashlib.sha256(a.tobytes()).hexdigest()]
            for k,a in arrays.items()}


def bench(args):
    cfg=json.loads((Path(config.__file__).resolve().parents[1]/"configs/n8_probe.json").read_text())
    cfg.update(n=args.n,relatives=list(range(0,args.n,2)))
    binaries={name:path.resolve() for name,path in
              (("baseline",args.baseline),("diagonal",args.diagonal),
               ("screen",args.screen),("shadow",args.shadow))}
    if args.previous:
        binaries["previous"]=args.previous.resolve()/"build/dqcp_cpu"
    logs={key:[] for key in binaries}
    report=dict(job=os.getenv("SLURM_JOB_ID"),node=os.uname().nodename,config=cfg,
                executables={k:digest(p) for k,p in binaries.items()},blas=digest(args.blas),
                runs=logs,passed=False)
    args.out.mkdir(parents=True,exist_ok=False)
    summary=args.out/"performance.json"
    write_json(summary,report)
    reference=None

    def run(name):
        nonlocal reference
        with TemporaryDirectory(dir=args.out) as tmp:
            chain=Path(tmp)/"chain"
            if name=="previous":
                src=args.previous.resolve()/"src"
                path=Path(tmp)/"config.json"
                write_json(path,cfg)
                subprocess.run([sys.executable,"-B","-m","frontend.run",path,chain,
                               "--binary",binaries[name],"--blas",args.blas.resolve()],
                               cwd=src,env=dict(os.environ,PYTHONPATH=str(src)),check=True)
            else:
                launch(cfg,chain,binaries[name],args.blas)
            receipt,arrays=generation(chain)
            log=json.loads((chain/"logs"/(receipt["attempt"]+".json")).read_text())
            if (log["status"]!="COMPLETE" or receipt["binary_sha256"]!=report["executables"][name]
                    or receipt["blas_sha256"]!=report["blas"]):
                raise ValueError("benchmark executable or result mismatch")
            actual=fingerprints(arrays)
            if reference is None:
                reference=actual
                report["arrays"]=actual
            expected=reference.copy()
            if name=="previous":
                expected.pop("field_sha256")
            bad=sorted(k for k in set(expected)|set(actual) if actual.get(k)!=expected.get(k))
            result=dict(solver=log["solver"],wall_s=log["wall_s"],max_rss_kib=log["max_rss_kib"],
                        mismatches=bad,checked=len(expected),input_sha256=receipt["input_sha256"])
            logs[name].append(result)
            write_json(summary,report)
            if bad:
                raise ValueError(f"{name} changed {bad}")
            if name!="previous":
                profile=result["solver"]["sampling_profile"]
                modes={"baseline":(0,0),"diagonal":(1,0),"screen":(1,1),"shadow":(1,2)}
                if (profile["r_logdet_mode"],profile["r_screen_mode"])!=modes[name]:
                    raise ValueError("incorrect build mode")
                if name=="shadow" and (not profile["r_shadow_checks"] or profile["r_shadow_mismatches"]):
                    raise ValueError("no verified triangular screens")

    order=["baseline","diagonal","screen"]
    for i in range(args.repeats):
        for name in order[i%3:]+order[:i%3]:
            run(name)
        if i==0:
            run("shadow")
            if args.previous:
                run("previous")
    report["medians"]={name:{key:median(row["solver"][key] for row in rows)
                               for key in ("elapsed_s","sampling_s","green_s","measurement_s","checkpoint_s")}
                       for name,rows in logs.items()}
    report["passed"]=True
    write_json(summary,report)
    print(json.dumps(report["medians"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("out","blas","baseline","diagonal","screen","shadow"):
        p.add_argument(name,type=Path)
    p.add_argument("--n",type=int,required=True,choices=[8,12,16])
    p.add_argument("--previous",type=Path)
    p.add_argument("--repeats",type=int,default=3)
    args=p.parse_args()
    if args.repeats<1:
        p.error("need at least one round")
    bench(args)
