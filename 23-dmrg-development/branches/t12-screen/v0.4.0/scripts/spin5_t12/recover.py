"""Recover only H, P, L² and C₂ on immutable matched tensors, without solving."""
import argparse
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

sys.path.insert(0,str(Path(__file__).resolve().parent))
from launch import (BASE,NODE,ROOT,RESULTS,SPEC,checksum,collect,files_of,hashdata,need,
                    replace,snapshot,submit)
from review import FIX,JOBS

MEAN_NODE="example-node-384-0"
DIR="v0.4.0/scripts/spin5_t12/"
READ="v0.4.0/scripts/spin5_t_readout/measure.py"


def snapshot_mean(sha,n,tag):
    submit.target(tag)
    git=["git","-C",str(ROOT),"-c","core.autocrlf=false"]
    need(len(sha)==40 and subprocess.check_output(git+["rev-parse",sha+"^{commit}"]).decode().strip()==sha,
         "use full SHA")
    parent="tp"+str(n)
    job,revision,_=JOBS[parent]
    need(revision==FIX,"wrong source")
    src=snapshot(FIX,n,parent)
    files=files_of((RESULTS/f"{parent}-{job}.tar.gz").read_bytes())
    need(files["staged.sha256"]==src["staged.sha256"],"source receipt mismatch")
    home=f"small/trial-04/trial-{job}/"
    result=files[home+"result.json"]
    count=len(json.loads(result)["rows"])
    manifest=files[home+f"cp/generation_{count:08d}/manifest.json"]
    prior=hashdata(files["small/trial-04/inputs.sha256"])
    need(json.loads(result)["identity"]["source"]==prior,"wrong solved state")
    def read(name):
        return subprocess.check_output(git+["show",sha+":"+name])
    need(read(DIR+"recover.py")==Path(__file__).read_bytes().replace(b"\r\n",b"\n"),"version mismatch")
    # Load exactly the tested block2 converter, leaving out its warm-run CLI.
    raw=read(READ).decode()
    converter=raw[raw.index("def block2_state("):raw.index("def restore(")]
    run=replace(read(DIR+"scalar.py").decode(),"# CONVERTER",converter)
    compile(run,"scalar.py","exec")
    env={p[9:]:data for p,data in src.items() if p.startswith("snapshot/") and p!="snapshot/source.sha256"}
    env[BASE+"recheck.py"]=run.encode()
    env["source.sha256"]=checksum(env)
    out={"snapshot/"+k:v for k,v in env.items()}
    adapter=replace(src["adapter/worker.py"].decode(),NODE,MEAN_NODE)
    adapter=replace(adapter,'"tools.verify_join" in loaded','"fsdmrg.paired" in loaded')
    out["adapter/worker.py"]=adapter.encode()
    out["qa/n6/cache.sha256"]=src["qa/n6/cache.sha256"]
    body=replace(src["job.sbatch"].decode(),NODE,MEAN_NODE,2)
    start,rest=body.split("mkdir small\ncd small\n")
    _,tail=rest.split("\ncd ..\n")
    remote=submit.target(parent)
    # Keep the original hard cgroup cap. BLAS uses one thread.
    out["job.sbatch"]=(start+f'''export MALLOC_ARENA_MAX=2
test "$(cat {remote}/job)" = "{job}"
mkdir small
cd small
run_t_phase check-spin check {remote} {job} {n}
cd ..
'''+tail).encode()
    meta=dict(tag=tag,sha=sha,parent=job,N=n,node=MEAN_NODE,inputs=prior,
              result=hashdata(result),manifest=hashdata(manifest),convert=hashdata(converter.encode()))
    out["revision.json"]=(json.dumps(meta,sort_keys=True)+"\n").encode()
    out["staged.sha256"]=checksum(out)
    out["inputs.sha256"]=out["staged.sha256"]
    return out


def send(sha,n,tag,apply):
    remote=submit.target(tag)
    nt,gb,*_=SPEC[n]
    bundle=snapshot_mean(sha,n,tag)
    buf=io.BytesIO()
    with tarfile.open(fileobj=buf,mode="w:") as tar:
        for key,data in sorted(bundle.items()):
            item=tarfile.TarInfo(key)
            item.mode=0o600
            item.size=len(data)
            tar.addfile(item,io.BytesIO(data))
    raw=buf.getvalue()
    need(files_of(raw)==bundle,"transport changed")
    print("INPUT",n,sha,hashdata(raw),len(bundle))
    if not apply:
        return
    cmd=f"""set -euo pipefail
umask 077
mkdir {remote}
cd {remote}
mkdir logs
cat >bundle.tar
echo "{hashdata(raw)}  bundle.tar"|sha256sum -c -
tar -xf bundle.tar
sha256sum --strict --quiet -c staged.sha256
bash -n job.sbatch
scontrol show node -o {MEAN_NODE}|tr ' ' '\\n'|grep -E '^(State|CPUAlloc|CPUEfctv|RealMemory|AllocMem|FreeMem)=' >node.txt
cat node.txt
field() {{ sed -n "s/^$1=//p" node.txt; }}
grep -Eq '^State=(IDLE|MIXED)' node.txt
[[ $(( $(field CPUEfctv)-$(field CPUAlloc) )) -ge {nt*2} ]]
[[ $(( $(field RealMemory)-$(field AllocMem) )) -ge {gb*1024} ]]
[[ $(field FreeMem) -gt {(gb+8)*1024} ]]
sbatch --parsable --job-name=tmean{n} job.sbatch|tee job
"""
    print(submit.ssh(cmd,raw).decode(),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag")
    p.add_argument("--sha")
    p.add_argument("--n",type=int,choices=SPEC)
    op=p.add_mutually_exclusive_group()
    op.add_argument("--submit",action="store_true")
    op.add_argument("--collect")
    args=p.parse_args()
    if args.collect:
        collect.fetch(args.tag,args.collect,RESULTS,False)
    else:
        need(args.sha and args.n in SPEC,"missing SHA or N")
        send(args.sha,args.n,args.tag,args.submit)
