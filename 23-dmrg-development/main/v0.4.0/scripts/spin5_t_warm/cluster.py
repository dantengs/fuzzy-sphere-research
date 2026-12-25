"""Package one immutable T warm job, or collect its logs without reading wave functions."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
import time

from design import G,HERE,NODE,need


ROOT = HERE.parents[2]
REMOTE = "/work/example/dqcp_dmrg/spin5-t-warm-1223"
MEM_GIB = {6:12,8:20,10:40}
sys.path[:0] = [str(ROOT/"qa/n6"),str(HERE.parent/"spin5_t")]
from audit import files_of,hashdata
from collect import state
from submit import ssh
from stage import files


def remote(tag):
    need(re.fullmatch(r"[a-z][a-z0-9_-]{1,28}",tag),"invalid run tag")
    return f"{REMOTE}/{tag}"


def archive(sha):
    need(re.fullmatch(r"[0-9a-f]{40}",sha),"full commit ID required")
    paths = [src for _,_,src in files()]
    paths += ["qa/n6/cache.sha256","v0.4.0/scripts/spin5_t/stage.py",
              "v0.4.0/scripts/spin5_t/snapshot.txt"]
    paths += [(HERE/k).relative_to(ROOT).as_posix() for k in
              ("PLAN.md","parents.json","design.py","worker.py","warm.py","run.sbatch","cluster.py")]
    blob = subprocess.check_output(["git","-C",str(ROOT),"-c","core.autocrlf=false",
                                    "archive","--format=tar",sha,"--",*paths])
    need(subprocess.check_output(["git","get-tar-commit-id"],input=blob).decode().strip()==sha,
         "unexpected revision")
    contents = files_of(blob)
    need(set(contents)==set(paths),"incomplete archive")
    for p,b in contents.items():
        if p.endswith(".py"):
            compile(b,p,"exec")
    return blob,contents


def stage(sha,n,tag,submit=False,reverse_after=None):
    folder = remote(tag)
    blob,contents = archive(sha)
    meta = dict(sha=sha,archive_sha256=hashdata(blob),files=len(contents),N=n,g=G[n],tag=tag,
                node=NODE,cores=16,mem_gib=MEM_GIB[n])
    direction = "forward"
    if reverse_after is not None:
        from review import review
        first = review(reverse_after,repo=True)
        need(n==10 and first["candidate"] and first["order"]==["ab","spin"],
             "reverse requires a qualified forward N=10 receipt")
        original = archive(first["revision"]["sha"])[1]
        changed = {k for k in contents if original[k]!=contents[k]}
        allowed = {(HERE/k).relative_to(ROOT).as_posix() for k in ("cluster.py","run.sbatch")}
        need(changed<=allowed and set(contents)==set(original),"changed solver in repeated trial")
        direction = "reverse"
        meta.update(reverse=True,first_job=first["job"],first_receipt=first["receipt_sha256"])
    print(json.dumps(meta),flush=True)
    if not submit:
        return
    for path,b in contents.items():
        need((ROOT/path).read_bytes()==b,"uncommitted source "+path)
    revision = (json.dumps(meta,sort_keys=True)+"\n").encode()
    contents["revision.json"] = revision
    index = "".join(f"{hashdata(v)}  {k}\n" for k,v in sorted(contents.items()))
    cmd = f"""set -euo pipefail
umask 077
mkdir -p {REMOTE}
mkdir {folder}
cd {folder}
mkdir logs
cat >source.tar
echo '{hashdata(blob)}  source.tar'|sha256sum -c -
test "$(git get-tar-commit-id <source.tar)" = {sha}
tar -xf source.tar
cat >revision.json <<'END'
{revision.decode().strip()}
END
cat >staged.sha256 <<'END'
{index.rstrip()}
END
sha256sum --quiet -c staged.sha256
bash -n v0.4.0/scripts/spin5_t_warm/run.sbatch
scontrol show node -o {NODE} |tr ' ' '\\n'|grep -E '^(CPUAlloc|CPUEfctv|FreeMem|AllocMem|RealMemory|State)=' >node.txt
cat node.txt
field() {{ sed -n "s/^$1=//p" node.txt; }}
[[ $(field FreeMem) -gt {1024*(MEM_GIB[n]+4)} ]]
[[ $(( $(field CPUEfctv) - $(field CPUAlloc) )) -ge 32 ]]
[[ $(( $(field RealMemory) - $(field AllocMem) )) -ge {1024*MEM_GIB[n]} ]]
grep -Eq '^State=(MIXED|IDLE)' node.txt
sbatch --parsable --mem={MEM_GIB[n]}G --job-name=twarm{n} v0.4.0/scripts/spin5_t_warm/run.sbatch {n} {direction} |tee job
"""
    print(ssh(cmd,blob).decode(),flush=True)


def fetch(tag,job):
    folder = remote(tag)
    need(job.isdecimal(),"invalid job ID")
    while True:
        status = state(folder,job)
        print(tag,job,status,flush=True)
        if status not in ("PENDING","CONFIGURING","RUNNING","COMPLETING"):
            break
        time.sleep(10)
    cmd = f"""set -euo pipefail
cd {folder}
test "$(cat job)" = {job}
test -s logs/{job}.final
if grep -q ' JobState=COMPLETED ' logs/{job}.final;then
    sha256sum --quiet -c inputs.sha256
fi
find . -type f \\( -name job -o -name node.txt -o -name revision.json -o -name '*.sha256' \\
  -o -path './logs/*' -o -path './warm/*/*.json' -o -path './warm/*/checkpoints/*/COMPLETE' \\) \\
  | sed 's|^./||' | LC_ALL=C sort | tar -czf - -T -
"""
    raw = ssh(cmd)
    data = files_of(raw)
    need(data["job"].decode().strip()==job and f"logs/{job}.final" in data,"missing job")
    need(all(re.fullmatch(r"[A-Za-z0-9_./-]+",k) and ".." not in k.split("/")
             and not k.startswith("/") and k.endswith((".json",".rss",".out",".final",".start",
             ".sha256","job","node.txt","COMPLETE")) for k in data),"unexpected member")
    save = HERE.parents[1]/"results_cluster/spin5_t_warm"
    save.mkdir(parents=True,exist_ok=True)
    out = save/f"{tag}-{job}.tar.gz"
    with out.open("xb") as f:
        f.write(raw)
    need(out.read_bytes()==raw,"copy error")
    print(out,len(data),hashdata(raw))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("--fetch",metavar="JOB")
    parser.add_argument("--sha")
    parser.add_argument("--N",type=int,choices=tuple(G))
    parser.add_argument("--submit",action="store_true")
    parser.add_argument("--reverse-after",type=Path,help="qualified N=10 forward receipt")
    a = parser.parse_args()
    if a.fetch:
        need(not (a.submit or a.sha or a.N or a.reverse_after),"conflicting actions")
        fetch(a.tag,a.fetch)
    else:
        need(a.sha and a.N,"--N and --sha required")
        stage(a.sha,a.N,a.tag,a.submit,a.reverse_after)
