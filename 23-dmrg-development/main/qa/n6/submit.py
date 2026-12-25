"""Stage one immutable Git archive and run its N6 DMRG checks on research-cluster."""
import argparse
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile


HERE = Path(__file__).resolve().parent
ROOT = "/work/example/dqcp_dmrg/main-qa-1223"
NODE = "example-node-384-0"
NODES = tuple(f"example-node-384-{i}" for i in range(5))
SSH = ["ssh","-o","BatchMode=yes","-o","ConnectTimeout=15","research-cluster"]
REFERENCE = "61b6a98ca5c8fc9e5b584b82b4a972e283e2a47f702318a31a683aa9406ea535"


def need(ok,reason):
    if not ok:
        raise RuntimeError(reason)


def hashdata(data):
    return sha256(data).hexdigest()


def target(tag):
    need(re.fullmatch(r"[a-z][a-z0-9_-]{1,35}",tag),"use a new short alphanumeric tag")
    return ROOT+"/"+tag


def ssh(cmd,data=None):
    return subprocess.check_output(SSH+[cmd],input=data)


def stage(repo,sha,cache=None,node=NODE):
    need(node in NODES,"unsupported N6 node")
    need(re.fullmatch(r"[0-9a-f]{40}",sha),"full SHA required")
    if cache is not None:
        need(re.fullmatch(r"/[a-zA-Z0-9_./-]+",cache) and ".." not in cache.split("/"),
             "expected an absolute cluster cache path")
    git = ["git","-C",str(repo),"-c","core.autocrlf=false"]
    files = (HERE/"sources.txt").read_text().splitlines()
    archive = subprocess.check_output(git+["archive","--format=tar",sha,"--",*files])
    need(subprocess.check_output(["git","get-tar-commit-id"],input=archive).decode().strip()==sha,
         "wrong snapshot")
    tree = subprocess.check_output(git+["rev-parse",sha+"^{tree}"]).decode().strip()
    members = {}
    with tarfile.open(fileobj=io.BytesIO(archive),mode="r:") as src:
        for m in src:
            if m.isdir():
                continue
            need(m.isfile() and m.name not in members and ".." not in Path(m.name).parts and
                 m.name.startswith(("v0.3.0/","v0.4.0/")) and m.name.endswith((".py",".cpp",".sbatch")),
                 "unexpected member "+m.name)
            raw = src.extractfile(m).read()
            if m.name.endswith(".py"):
                compile(raw,m.name,"exec")
            members[m.name] = hashdata(raw)
    for item in files:
        need(any(f==item or f.startswith(item+"/") for f in members),"missing "+item)
    payload = {}
    for item in ("run.sbatch","gate.py","sources.txt","reference.json","submit.py","cache.sha256"):
        raw = (HERE/item).read_bytes().replace(b"\r\n",b"\n")
        if item.endswith(".py"):
            compile(raw,item,"exec")
        payload["qa/n6/"+item] = raw
    need(hashdata(payload["qa/n6/reference.json"])==REFERENCE,"reference changed")
    fallback = ROOT+"/native-cache/"+hashdata(payload["qa/n6/cache.sha256"])
    revision = dict(sha=sha,tree=tree,node=node,archive_sha256=hashdata(archive),reference_sha256=REFERENCE,
                    native_cache=cache,cache_fallback=fallback,
                    solver_files=len(members),qa={k:hashdata(v) for k,v in payload.items()})
    payload["revision.json"]=(json.dumps(revision,sort_keys=True,indent=2)+"\n").encode()
    members.update({k:hashdata(v) for k,v in payload.items()})
    payload["staged.sha256"]="".join(f"{h}  {k}\n" for k,h in sorted(members.items())).encode()
    outer = io.BytesIO()
    payload["source.tar"]=archive
    with tarfile.open(fileobj=outer,mode="w:") as tar:
        for key,data in sorted(payload.items()):
            info = tarfile.TarInfo(key)
            info.size = len(data)
            info.mode = 0o600
            tar.addfile(info,io.BytesIO(data))
    return outer.getvalue(),revision


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("repo",type=Path)
    parser.add_argument("sha")
    parser.add_argument("tag")
    parser.add_argument("--cache",help="verified native build directory on the cluster")
    parser.add_argument("--node",choices=NODES,default=NODE)
    parser.add_argument("--submit",action="store_true")
    args = parser.parse_args()
    remote = target(args.tag)
    blob,revision = stage(args.repo,args.sha,args.cache,args.node)
    print(json.dumps(revision,indent=2),flush=True)
    if not args.submit:
        return
    cmd = f"""set -euo pipefail
umask 077
mkdir -p {ROOT}
mkdir {remote}
cd {remote}
mkdir logs
cat > stage.tar
echo '{hashdata(blob)}  stage.tar'|sha256sum -c -
tar -xf stage.tar
test "$(git get-tar-commit-id < source.tar)" = {args.sha}
echo '{revision['archive_sha256']}  source.tar'|sha256sum -c -
tar -xf source.tar
sha256sum --quiet -c staged.sha256
bash -n qa/n6/run.sbatch
scontrol show node -o {args.node} |tr ' ' '\\n'|grep -E '^(CPUAlloc|CPUEfctv|FreeMem|AllocMem|RealMemory|State)=' >node.txt
cat node.txt
read_field() {{ sed -n "s/^$1=//p" node.txt; }}
[[ $(read_field FreeMem) -gt 16384 ]]
[[ $(( $(read_field CPUEfctv) - $(read_field CPUAlloc) )) -ge 8 ]]
[[ $(( $(read_field RealMemory) - $(read_field AllocMem) )) -ge 12288 ]]
grep -Eq '^State=(MIXED|IDLE)' node.txt
sbatch --parsable --nodelist={args.node} --job-name=dmrg-main-n6 qa/n6/run.sbatch |tee job
"""
    print(ssh(cmd,blob).decode(),flush=True)


if __name__=="__main__":
    main()
