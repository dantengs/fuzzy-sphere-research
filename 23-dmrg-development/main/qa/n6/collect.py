"""Capture the short-lived Slurm receipt, then copy only logs and metadata."""
import argparse
import gzip
import io
from pathlib import Path
import re
import tarfile
import time

from submit import hashdata,need,ssh,target


def state(remote,job):
    cmd = f"""set -euo pipefail
cd {remote}
test "$(cat job)" = {job}
log=logs/{job}.final
if [[ ! -s "$log" ]];then
    data=$(scontrol show job -o {job})
    if [[ "$data" =~ JobState=(COMPLETED|FAILED|CANCELLED|TIMEOUT|OUT_OF_MEMORY|NODE_FAIL) ]];then
        (set -C;umask 077;printf '%s\\n' "$data" > "$log")
    fi
else
    data=$(cat "$log")
fi
printf '%s\\n' "$data"|tr ' ' '\\n'|grep '^JobState='
"""
    return ssh(cmd).decode().strip().split("=",1)[1]


def fetch(tag,job,folder,wait):
    need(job.isdecimal(),"numeric job ID")
    remote = target(tag)
    while True:
        status = state(remote,job)
        print(tag,job,status,flush=True)
        if status in ("COMPLETED","FAILED","CANCELLED","TIMEOUT","OUT_OF_MEMORY","NODE_FAIL"):
            break
        need(wait and status in ("PENDING","CONFIGURING","COMPLETING","RUNNING"),"not yet terminal")
        time.sleep(10)
    cmd = f"""set -euo pipefail
cd {remote}
test "$(cat job)" = {job}
if grep -q ' JobState=COMPLETED ' logs/{job}.final;then
    sha256sum -c --quiet inputs.sha256
fi
find . -type f \\( -name job -o -name node.txt -o -name revision.json -o -name '*.sha256' \\
 -o -path './logs/*' -o -path './qa/n6/*' \\
 -o -path './small/*.json' -o -path './warm/*.json' -o -path '*/checkpoints/generation_*/COMPLETE' \\) \\
 | LC_ALL=C sort | tar -czf - -T -
"""
    raw = ssh(cmd)
    files = {}
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:gz") as src:
        for member in src:
            name = member.name.removeprefix("./")
            need(member.isfile() and name not in files and re.fullmatch(r"[A-Za-z0-9_./-]+",name) and
                 ".." not in name.split("/") and not name.startswith("/"),"unsafe archive member")
            files[name] = src.extractfile(member).read()
    need(files["job"].strip()==job.encode() and f"logs/{job}.final" in files,"wrong job")
    buf = io.BytesIO()
    files["receipts.sha256"] = "".join(f"{hashdata(v)}  {k}\n" for k,v in sorted(files.items())).encode()
    with tarfile.open(fileobj=buf,mode="w:") as dest:
        for name,data in sorted(files.items()):
            meta = tarfile.TarInfo(name)
            meta.size = len(data)
            meta.mode = 0o600
            dest.addfile(meta,io.BytesIO(data))
    receipt = gzip.compress(buf.getvalue(),mtime=0)
    folder.mkdir(parents=True,exist_ok=True)
    path = folder/f"{tag}-{job}.tar.gz"
    with path.open("xb") as out:
        out.write(receipt)
    need(path.read_bytes()==receipt,"local copy differs")
    print(path,len(files),len(receipt),hashdata(receipt))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("tag")
    p.add_argument("job")
    p.add_argument("folder",type=Path)
    p.add_argument("--wait",action="store_true")
    opts = p.parse_args()
    fetch(opts.tag,opts.job,opts.folder,opts.wait)
