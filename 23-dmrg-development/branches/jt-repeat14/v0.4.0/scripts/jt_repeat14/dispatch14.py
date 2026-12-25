"""Deploy isolated N=14 AB trials and retain only logs and metadata."""
import argparse
import json
import re
import subprocess
import sys
import time

from fixed import CLUSTER,G,HERE,NODES,ORDERS,PROOFS,ROOT,TARGET,need
sys.path.insert(0,str(ROOT/"qa/n6"))
from audit import files_of,hashdata
from collect import state
from submit import ssh


def remote(tag):
    need(re.fullmatch(r"[a-z][a-z0-9_-]{1,28}",tag),"bad work directory")
    return f"{CLUSTER}/{tag}"


def archive(sha):
    need(re.fullmatch(r"[0-9a-f]{40}",sha),"full commit required")
    sources = [p.relative_to(ROOT).as_posix() for p in (ROOT/"v0.3.0/fsdmrg").glob("*.py")]
    sources.extend(p.relative_to(ROOT).as_posix() for p in (PROOFS/"parents").rglob("*") if p.is_file())
    for folder,names in ((HERE.parent/"cal14",("pin.py",)),
                         (HERE.parent/"calibration",("timed.py",)),
                         (HERE.parent/"spin5_t_warm",("worker.py","warm.py","design.py")),
                         (HERE.parent/"jt_onesite",("step.py","policy.py","parents.json")),
                         (HERE,("solve.py","run.sbatch","PLAN.md","fixed.py","dispatch14.py"))):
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


def submit(tag,sha,session,run):
    folder = remote(tag)
    node = NODES[session]
    mem = 12 if session=="six" else 224
    raw,content = archive(sha)
    revision = dict(tag=tag,sha=sha,archive_sha256=hashdata(raw),files=len(content),
                    session=session,g=G[6] if session=="six" else TARGET,
                    node=node,cores=32,mem_gib=mem,order=ORDERS[session])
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
bash -n v0.4.0/scripts/jt_repeat14/run.sbatch
scontrol show node -o {node} |tr ' ' '\\n'|grep -E '^(CPUAlloc|CPUEfctv|FreeMem|AllocMem|RealMemory|State)=' >node.txt
cat node.txt
field() {{ sed -n "s/^$1=//p" node.txt; }}
test "$(df -Pk . | awk 'END {{print $4}}')" -gt 209715200
[[ $(( $(field CPUEfctv) - $(field CPUAlloc) )) -ge 64 ]]
[[ $(( $(field RealMemory) - $(field AllocMem) )) -ge {1024*mem} ]]
grep -Eq '^State=IDLE$' node.txt
test -z "$(squeue --noheader --nodelist={node} --states=RUNNING,COMPLETING)"
sbatch --parsable --nodelist={node} --mem={mem}G --job-name=jtr{session} v0.4.0/scripts/jt_repeat14/run.sbatch {session} |tee job
"""
    print(ssh(cmd,raw).decode(),flush=True)


def fetch(tag,job):
    folder = remote(tag)
    need(job.isdecimal(),"bad job")
    while True:
        try:
            status = state(folder,job)
        except (OSError,subprocess.SubprocessError) as exc:
            print("ssh retry",exc,flush=True)
            time.sleep(10)
            continue
        print(tag,job,status,flush=True)
        if status not in ("PENDING","CONFIGURING","RUNNING","COMPLETING"):
            break
        time.sleep(4 if tag.startswith("six") else 45)
    cmd = f"""set -euo pipefail
cd {folder}
test "$(cat job)" = {job}
test -s logs/{job}.final
if grep -q ' JobState=COMPLETED ' logs/{job}.final;then
    sha256sum --quiet -c staged.sha256
fi
find . -type f \\( -name job -o -name node.txt -o -name revision.json -o -name '*.sha256' \\
  -o -path './logs/*' -o -path './runs/*/*.json' -o -path './runs/*/checkpoints/*/COMPLETE' \\) \\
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
    parser.add_argument("--session",choices=tuple(ORDERS))
    parser.add_argument("--submit",action="store_true")
    args = parser.parse_args()
    if args.fetch:
        need(not (args.sha or args.session or args.submit),"conflicting actions")
        fetch(args.tag,args.fetch)
    else:
        need(args.sha and args.session,"missing SHA or size")
        submit(args.tag,args.sha,args.session,args.submit)
