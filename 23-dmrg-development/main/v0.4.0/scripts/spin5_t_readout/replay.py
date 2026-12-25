"""Prepare, submit and collect immutable T scalar readouts from the warm checkpoints."""
import argparse
import json
import re
import subprocess
import time

from seal import EXPECTED,HERE,NODE,ROOT,WARM,need,read,INDEX
from cluster import MEM_GIB,files,files_of,hashdata,ssh,state


CLUSTER = "/work/example/dqcp_dmrg/spin5-t-readout-1223"
PROOFS = HERE.parents[1]/"results_cluster/spin5_t_readout"


def remote(tag):
    need(re.fullmatch(r"[a-z][a-z0-9_-]{1,28}",tag),"bad work directory")
    return f"{CLUSTER}/{tag}"


def archive(sha):
    need(re.fullmatch(r"[0-9a-f]{40}",sha),"full commit required")
    sources = [src for _,_,src in files()]
    for folder,names in ((HERE.parent/"spin5_t",("stage.py","snapshot.txt")),
                         (WARM,("worker.py","warm.py","design.py")),
                         (HERE,("measure.py","read.sbatch","PLAN.md","seal.py","endpoints.json","replay.py"))):
        sources.extend((folder/p).relative_to(ROOT).as_posix() for p in names)
    blob = subprocess.check_output(["git","-C",str(ROOT),"-c","core.autocrlf=false",
                                    "archive","--format=tar",sha,"--",*sources])
    need(subprocess.check_output(["git","get-tar-commit-id"],input=blob).decode().strip()==sha,
         "wrong archive revision")
    content = files_of(blob)
    need(set(sources)==content.keys(),"incomplete deployment")
    for p,b in content.items():
        if p.endswith(".py"):
            compile(b,p,"exec")
    return blob,content


def submit(tag,sha,parent,run):
    folder = remote(tag)
    n = EXPECTED[parent]
    seal = read(INDEX)[parent]
    raw,content = archive(sha)
    revision = dict(tag=tag,sha=sha,archive_sha256=hashdata(raw),files=len(content),
                    parent=parent,parent_receipt=seal["receipt"],N=n,node=NODE,cores=16,
                    mem_gib=MEM_GIB[n])
    print(json.dumps(revision),flush=True)
    if not run:
        return
    need(all((ROOT/k).read_bytes()==v for k,v in content.items()),"changed measured inputs")
    content["revision.json"]=(json.dumps(revision,sort_keys=True)+"\n").encode()
    manifest = "\n".join(f"{hashdata(b)}  {p}" for p,b in sorted(content.items()))
    cmd = f"""set -euo pipefail
umask 077
mkdir -p {CLUSTER}
mkdir {folder}
cd {folder}
mkdir logs
cat >source.tar
echo '{hashdata(raw)}  source.tar'|sha256sum -c -
test "$(git get-tar-commit-id <source.tar)" = {sha}
tar -xf source.tar
cat >revision.json <<'END'
{content["revision.json"].decode().strip()}
END
cat >staged.sha256 <<'END'
{manifest}
END
sha256sum --quiet -c staged.sha256
bash -n v0.4.0/scripts/spin5_t_readout/read.sbatch
scontrol show node -o {NODE} |tr ' ' '\\n'|grep -E '^(CPUAlloc|CPUEfctv|FreeMem|AllocMem|RealMemory|State)=' >node.txt
cat node.txt
field() {{ sed -n "s/^$1=//p" node.txt; }}
[[ $(field FreeMem) -gt {1024*(MEM_GIB[n]+4)} ]]
[[ $(( $(field CPUEfctv) - $(field CPUAlloc) )) -ge 32 ]]
[[ $(( $(field RealMemory) - $(field AllocMem) )) -ge {1024*MEM_GIB[n]} ]]
grep -Eq '^State=(MIXED|IDLE)' node.txt
sbatch --parsable --mem={MEM_GIB[n]}G --job-name=tmean{n} v0.4.0/scripts/spin5_t_readout/read.sbatch {parent} |tee job
"""
    print(ssh(cmd,raw).decode(),flush=True)


def fetch(tag,job):
    folder = remote(tag)
    need(job.isdecimal(),"bad job")
    while True:
        status = state(folder,job)
        print(tag,job,status,flush=True)
        if status not in ("PENDING","CONFIGURING","RUNNING","COMPLETING"):
            break
        time.sleep(5)
    cmd = f"""set -euo pipefail
cd {folder}
test "$(cat job)" = {job}
test -s logs/{job}.final
if grep -q ' JobState=COMPLETED ' logs/{job}.final;then
    sha256sum --quiet -c inputs.sha256
fi
find . -type f \\( -name job -o -name node.txt -o -name revision.json -o -name '*.sha256' \\
  -o -path './logs/*' -o -path './mean/*.json' \\) \\
  | sed 's|^./||' | LC_ALL=C sort | tar -czf - -T -
"""
    raw = ssh(cmd)
    data = files_of(raw)
    need(data["job"].decode().strip()==job and f"logs/{job}.final" in data,"missing final metadata")
    need(all(re.fullmatch(r"[A-Za-z0-9_./-]+",k) and ".." not in k.split("/")
             and not k.startswith("/") for k in data),"unsafe paths")
    PROOFS.mkdir(parents=True,exist_ok=True)
    out = PROOFS/f"{tag}-{job}.tar.gz"
    with out.open("xb") as f:
        f.write(raw)
    need(out.read_bytes()==raw,"copy error")
    print(out,len(data),hashdata(raw))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("--fetch")
    parser.add_argument("--sha")
    parser.add_argument("--parent",choices=tuple(EXPECTED))
    parser.add_argument("--submit",action="store_true")
    args = parser.parse_args()
    if args.fetch:
        need(not (args.sha or args.parent or args.submit),"conflicting actions")
        fetch(args.tag,args.fetch)
    else:
        need(args.sha and args.parent,"missing sha or parent")
        submit(args.tag,args.sha,args.parent,args.submit)
