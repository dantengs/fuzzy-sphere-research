"""Prepare a separate T worker for one open N=12 point and a N=6 migration check."""
import argparse
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path[:0]=[str(ROOT/"qa/n6"),str(HERE.parent/"spin5_t")]
import collect, stage, submit
from submit import hashdata, need
from audit import files_of
submit.ROOT="/work/example/dqcp_dmrg/spin5-t12-1223"
NODE="example-node-384-3"
PILOT="b26dcccf68b964d9954be57b89630182fca46b22"
BASE="v0.4.0/scripts/spin5_t/"
RESULTS=ROOT/"v0.4.0/results_cluster/spin5_t12"
SPEC={6:(8,12,.8614354464649371,[128,192,192],64),
      12:(16,48,1.009228795685491,[1500,3000,3000,3000],1600)}


def replace(body,old,new,count=1):
    need(body.count(old)==count,"unexpected template: "+old)
    return body.replace(old,new)


def node(body):
    return replace(body,"example-node-384-0",NODE)


def render(raw,name,n):
    """All numerical modules remain intact. Change node and registered sample only."""
    if name not in (BASE+"run.py",BASE+"recheck.py",BASE+"worker.py"):
        return raw
    body=node(raw.decode())
    if n==12:
        if name==BASE+"run.py":
            body=replace(body,"choices=(6,8,10)","choices=(12,)")
            body=replace(body,"{6:.8614354464649371,8:.8903705662882018,10:.9437}",
                         "{12:"+repr(SPEC[n][2])+"}")
            body=replace(body,"n = a.N",'n = a.N\nneed(a.algo=="spin" and not a.audit,"Spin T only")')
        if name==BASE+"recheck.py":
            body=replace(body,"n in (6,8,10)","n==12")
    compile(body,name,"exec")
    return body.encode()


def batch(data,n):
    nt,gb,_,caps,extra=SPEC[n]
    text=replace(data.decode(),"example-node-384-0",NODE,2)
    for key,val in [("cpus-per-task=8",f"cpus-per-task={nt}"),("--mem=12G",f"--mem={gb}G"),
                    (" -eq 8",f" -eq {nt}"),("OMP_NUM_THREADS=8",f"OMP_NUM_THREADS={nt}"),
                    ('here="$PWD/v0.4.0/scripts/spin5_t"','here="$PWD/adapter"'),
                    ('cat revision','cat revision.json'),
                    ('python -B "$here/stage.py" --out "$envdir"','test -d "$envdir"'),
                    ('../$phase/inputs.sha256','../small/$phase/inputs.sha256')]:
        text=replace(text,key,val,2 if key.startswith("../") else 1)
    header,tail=text.split("run_t_phase tensors test\n")
    _,last=tail.split('run_t_phase check-spin check 6 check trial-04 "$job"\n')
    ladder=" ".join(map(str,caps))
    return (header+f'''mkdir small
cd small
run_t_phase trial-04 solve {n} spin {ladder} --extra {extra} --center after-cold
run_t_phase check-spin check {n} check trial-04 "$job"
cd ..
'''+last).encode()


def checksum(files):
    return "".join(f"{hashdata(data)}  {key}\n" for key,data in sorted(files.items())).encode()


def snapshot(sha,n,tag):
    submit.target(tag)
    git=["git","-C",str(ROOT),"-c","core.autocrlf=false"]
    need(len(sha)==40 and subprocess.check_output(git+["rev-parse",sha+"^{commit}"]).decode().strip()==sha,
         "use full SHA")
    mapping=list(stage.files())
    items=[src for _,_,src in mapping]+[BASE+name for name in
           ("snapshot.txt","stage.py","worker.py","smoke.sbatch")]+[
           "qa/n6/cache.sha256","v0.4.0/scripts/spin5_t12/PLAN.md","v0.4.0/scripts/spin5_t12/launch.py"]
    tree=subprocess.check_output(git+["archive","--format=tar",sha,"--",*items])
    allfiles={}
    with tarfile.open(fileobj=io.BytesIO(tree)) as tar:
        for m in tar:
            if not m.isdir():
                need(m.isfile() and m.name in items and m.name not in allfiles,"wrong archive")
                allfiles[m.name]=tar.extractfile(m).read()
    need(set(items)==set(allfiles) and len(mapping)==53,"incomplete export")
    for key,where in (("v0.4.0/scripts/spin5_t12/launch.py",Path(__file__)),
                      (BASE+"snapshot.txt",stage.INDEX),(BASE+"stage.py",Path(stage.__file__))):
        if sha!=PILOT or where!=Path(__file__):
            need(allfiles[key]==where.read_bytes().replace(b"\r\n",b"\n"),"wrong assembler version")
    numerical={}
    for h,dest,src in mapping:
        raw=allfiles[src]
        need(hashdata(raw)==h,"frozen input changed "+src)
        if sha!=PILOT and dest in ("v0.4.0/spin_dmrg/channels.py","v0.4.0/spin_dmrg/verify.py"):
            text=replace(raw.decode(),"if N not in (4,5,6,7,8,10):","if N not in (4,5,6,7,8,10,12):")
            if dest.endswith("channels.py"):
                text=replace(text,"only released N=4..8 and N=10 are enabled","T screen supports N=4..8, 10, 12")
            else:
                text=replace(text,"only released pair sizes","T screen supports N=4..8, 10, 12")
            compile(text,dest,"exec")
            raw=text.encode()
        numerical[dest]=render(raw,dest,n)
    revision=dict(sha=sha,N=n,tag=tag,archive=hashdata(tree),node=NODE)
    bundle={"snapshot/"+key:data for key,data in numerical.items()}
    bundle.update({"snapshot/source.sha256":checksum(numerical),
                   "adapter/worker.py":render(allfiles[BASE+"worker.py"],BASE+"worker.py",n),
                   "job.sbatch":batch(allfiles[BASE+"smoke.sbatch"],n),
                   "qa/n6/cache.sha256":allfiles["qa/n6/cache.sha256"],
                   "revision.json":(json.dumps(revision,sort_keys=True)+"\n").encode()})
    bundle["staged.sha256"]=checksum(bundle)
    bundle["inputs.sha256"]=bundle["staged.sha256"]
    return bundle


def send(sha,n,tag,apply):
    remote=submit.target(tag)
    nt,gb,_,_,_=SPEC[n]
    bundle=snapshot(sha,n,tag)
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
    cmd=f'''set -euo pipefail
umask 077
mkdir -p {submit.ROOT}
mkdir {remote}
cd {remote}
mkdir logs
cat >bundle.tar
echo "{hashdata(raw)}  bundle.tar"|sha256sum -c -
tar -xf bundle.tar
sha256sum -c --quiet staged.sha256
bash -n job.sbatch
scontrol show node -o {NODE} |tr ' ' '\\n'|grep -E '^(State|CPUAlloc|CPUEfctv|RealMemory|AllocMem|FreeMem)=' >node.txt
cat node.txt
field() {{ sed -n "s/^$1=//p" node.txt; }}
grep -Eq '^State=(IDLE|MIXED)' node.txt
[[ $(( $(field CPUEfctv)-$(field CPUAlloc) )) -ge {nt*2} ]]
[[ $(( $(field RealMemory)-$(field AllocMem) )) -ge {gb*1024} ]]
[[ $(field FreeMem) -gt {(gb+8)*1024} ]]
sbatch --parsable --job-name=ts{n} job.sbatch|tee job
'''
    print(submit.ssh(cmd,raw).decode(),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag")
    p.add_argument("--sha")
    p.add_argument("--n",type=int,choices=SPEC)
    op=p.add_mutually_exclusive_group()
    op.add_argument("--submit",action="store_true")
    op.add_argument("--collect")
    a=p.parse_args()
    if a.collect:
        collect.fetch(a.tag,a.collect,RESULTS,False)
    else:
        need(a.sha and a.n in SPEC,"missing SHA or N")
        send(a.sha,a.n,a.tag,a.submit)
