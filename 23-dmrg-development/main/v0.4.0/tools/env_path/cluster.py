"""Stage immutable EPYC builds and trials. Reuse the N6 receipt collector."""
import argparse
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

ROOT = Path(__file__).resolve().parents[3]
HERE = "v0.4.0/tools/env_path/"
sys.path.insert(0, str(ROOT / "qa/n6"))
import submit
import collect
from submit import hashdata, need

BASE = "/work/example/dqcp_dmrg/env-path-1223"
CACHE = submit.ROOT + "/native-cache/" + hashdata((ROOT / "qa/n6/cache.sha256").read_bytes())
submit.ROOT = BASE
SIZES = {6:(4,12),8:(8,20),10:(16,32)}


def snapshot(sha, n, edge=False, extra=()):
    git = ["git", "-C", str(ROOT), "-c", "core.autocrlf=false"]
    need(len(sha) == 40 and subprocess.check_output(git + ["rev-parse", sha+"^{commit}"]).decode().strip()==sha,
         "expected full commit")
    paths = [HERE + f for f in ("cluster.py", "PLAN.md", "walk.cpp", "build.sbatch")]
    paths.extend(extra)
    if n:
        inputs = subprocess.check_output(git+["show",sha+":qa/n6/sources.txt"]).decode().splitlines()
        paths += inputs + ["qa/n6/gate.py", "qa/n6/cache.sha256", "v0.4.0/speed/extension"]
        paths += [HERE + f for f in ("run.sbatch","bridge.py","trial.py","audit.py")]
        if edge:
            paths.append(HERE+"edge.py")
    archive = subprocess.check_output(git+["archive","--format=tar",sha,"--",*paths])
    need(subprocess.check_output(["git","get-tar-commit-id"],input=archive).decode().strip()==sha,
         "unexpected Git export")
    index = {}
    with tarfile.open(fileobj=io.BytesIO(archive)) as src:
        for m in src:
            if m.isdir():
                continue
            need(m.isfile() and not m.name.startswith("/") and ".." not in Path(m.name).parts and
                 m.name not in index, m.name)
            data=src.extractfile(m).read()
            if m.name.endswith(".py"):
                compile(data,m.name,"exec")
            index[m.name]=hashdata(data)
    tree=subprocess.check_output(git+["rev-parse",sha+"^{tree}"]).decode().strip()
    return archive,index,tree


def stage(args, *, base=BASE, extra=(), transfer=False, confirmation=False):
    remote=submit.target(args.tag).replace(BASE+"/",base+"/",1)
    need(not args.edge or (args.n==6 and args.order=="ab"), "use --edge with --n 6 --order ab")
    archive,index,tree=snapshot(args.sha,args.n,args.edge,extra)
    n=args.n
    if confirmation:
        need(n in SIZES and not transfer and not args.edge,"invalid confirmation")
        nt,gb=SIZES[n]
        node="example-node-384-4"
        script="v0.4.0/scripts/warm_spectrum/confirm.sbatch"
        build=None
    elif n:
        need(args.build and args.library and len(args.library)==64, "build name and SHA required")
        build=submit.target(args.build)
        nt,gb=SIZES[n]
        node=getattr(args,"node","example-node-384-0")
        need(node in {"example-node-384-"+str(i) for i in range(5)},"unexpected EPYC host")
        script=HERE+"run.sbatch"
    else:
        build=None
        nt,gb=1,2
        node="example-node-384-3"
        script=HERE+"build.sbatch"
    revision=dict(sha=args.sha,tree=tree,archive=hashdata(archive),tag=args.tag,N=n,
                  build=build,library=args.library,cache=CACHE,order=args.order)
    if args.edge:
        revision["edge"]=True
    if transfer:
        revision["transfer"]=True
    if n and node!="example-node-384-0":
        revision["node"]=node
    meta=(json.dumps(revision,sort_keys=True,indent=2)+"\n").encode()
    index["revision.json"]=hashdata(meta)
    checks="".join(f"{h}  {name}\n" for name,h in sorted(index.items())).encode()
    data=io.BytesIO()
    with tarfile.open(fileobj=data,mode="w:") as dest:
        for name,raw in (("source.tar",archive),("revision.json",meta),("staged.sha256",checks)):
            item=tarfile.TarInfo(name)
            item.size=len(raw)
            dest.addfile(item,io.BytesIO(raw))
    print(meta.decode(),flush=True)
    if not args.submit:
        return
    cmd=f"""set -euo pipefail
umask 077
mkdir -p {base}
mkdir {remote}
cd {remote}
mkdir logs
cat > stage.tar
echo '{hashdata(data.getvalue())}  stage.tar' |sha256sum -c -
tar -xf stage.tar
tar -xf source.tar
sha256sum --quiet -c staged.sha256
bash -n {script}
scontrol show node -o {node} | tr ' ' '\\n'|grep -E '^(CPUAlloc|CPUEfctv|FreeMem|AllocMem|RealMemory|State)=' > node.txt
read_field() {{ sed -n "s/^$1=//p" node.txt; }}
cat node.txt
[[ $(read_field FreeMem) -gt {1024*(gb+4)} ]]
[[ $(( $(read_field CPUEfctv) - $(read_field CPUAlloc) )) -ge {2*nt} ]]
[[ $(( $(read_field RealMemory) - $(read_field AllocMem) )) -ge {gb*1024} ]]
grep -Eq '^State=(MIXED|IDLE)' node.txt
sbatch --parsable --nodelist={node} --cpus-per-task={nt} --mem={gb}G --job-name=path{n} {script} |tee job
"""
    print(submit.ssh(cmd,data.getvalue()).decode(),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag")
    p.add_argument("--sha")
    p.add_argument("--n",type=int,choices=SIZES,default=0)
    p.add_argument("--build")
    p.add_argument("--library")
    p.add_argument("--order",choices=("ab","ba","abba"),default="ab")
    p.add_argument("--edge",action="store_true",help="synthetic boundary checks only, no DMRG solve")
    action=p.add_mutually_exclusive_group()
    action.add_argument("--submit",action="store_true")
    action.add_argument("--collect",metavar="JOBID")
    args=p.parse_args()
    if args.collect:
        collect.fetch(args.tag,args.collect,ROOT/"v0.4.0/results_cluster/env_path",True)
    else:
        need(args.sha,"missing commit")
        stage(args)
