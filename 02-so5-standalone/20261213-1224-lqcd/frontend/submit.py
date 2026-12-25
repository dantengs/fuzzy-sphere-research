"""Build a new immutable release or submit a frozen Slurm workload."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import uuid

from .archive import digest,identity,write_json
from .frozen import frozen_config

SOURCE=Path(__file__).resolve().parents[1]


def freeze(release,blas,arch):
    release=release.resolve()
    if SOURCE in release.parents or release==SOURCE:
        raise ValueError("keep the frozen release outside the source")
    release.mkdir(parents=True,exist_ok=False)
    src=release/"src"
    for name in ("frontend","backend","tests","configs","cluster","validation"):
        shutil.copytree(SOURCE/name,src/name,ignore=shutil.ignore_patterns(
            "__pycache__","*.pyc","*.log","*.so","*.o","*.npz","*.bin"))
    shutil.copy2(SOURCE/"Makefile",src/"Makefile")
    with (release/"compiler.txt").open("w") as log:
        subprocess.run(["g++","--version"],check=True,stdout=log)
        args=["make","all","physics","spot","bridge","boundary","fields","OUTPUT=../build/dqcp_cpu","ARCH_FLAGS="+arch]
        subprocess.run(args,cwd=src,check=True,stdout=log,stderr=subprocess.STDOUT)
    manifest=release/"freeze.sha256"
    items=sorted(p for p in release.rglob("*") if p.is_file())
    with manifest.open("x") as f:
        for p in items:
            print(digest(p),p.relative_to(release),file=f,sep="  ")
        print(digest(blas),blas,file=f,sep="  ")
    for p in items+[manifest]:
        p.chmod(p.stat().st_mode & ~0o222)
    for p in (src/"configs",src):
        p.chmod(p.stat().st_mode & ~0o222)
    print(release,digest(manifest))


def benchmark_source(golden,out):
    """Keep reports outside the pinned originals, also after a queue delay."""
    golden=Path(golden).resolve(strict=True)
    out=Path(out).resolve()
    # samefile also catches a bind mount of the fixture directory.
    if any(p.exists() and p.samefile(golden) for p in (out,*out.parents)):
        raise ValueError("keep benchmark output outside the fixture directory")
    if os.path.lexists(golden/"bridge.bin") and os.path.lexists(out/"bridge.json"):
        raise FileExistsError(out/"bridge.json")
    return golden


def submit(args):
    release,blas=args.release.resolve(),args.blas.resolve()
    if args.command=="freeze":
        return freeze(release,blas,args.arch)
    out=args.out.resolve()
    if any(p==out or p in out.parents for p in (SOURCE,release)):
        raise ValueError("keep results outside the source and release")
    snapshot=digest(release/"freeze.sha256")
    if getattr(args,"expected_snapshot",snapshot)!=snapshot:
        raise ValueError("frozen manifest changed since preflight")
    subprocess.run(["sha256sum","-c","freeze.sha256","--quiet"],cwd=release,check=True)
    blas_hash=digest(blas)
    if not any(line.startswith(blas_hash+"  ") and (release/line[66:]).resolve()==blas
               for line in (release/"freeze.sha256").read_text().splitlines()):
        raise ValueError("the requested OpenBLAS library is not in the frozen manifest")
    src=release/"src"
    cmd=["sbatch","--parsable","--job-name=dq_"+args.command,
         "--output="+str(out/"logs"/"%j.log")]
    if args.node:
        cmd+=["--nodelist",args.node]
    if args.command=="run":
        if Path(args.config).name!=args.config:
            raise ValueError("use a frozen configuration name")
        config=src/"configs"/args.config
        cfg,config_hash=frozen_config(release,config,snapshot)
        chains=args.chains or [cfg["chain_id"]]
        if min(chains)<0 or len(set(chains))!=len(chains):
            raise ValueError("chain IDs must be distinct and nonnegative")
        cmd+=["--array",",".join(map(str,chains))]
        rest=[config]
        if args.legacy:
            if chains!=[0] or config.name!="n8.json":
                raise ValueError("legacy comparison applies to N=8 chain 0 only")
            rest.append(args.legacy.resolve())
    else:
        rest=[benchmark_source(args.golden,out)]
        from tests.fixtures import verify
        fixtures=verify(rest[0])
    cmd+=list(map(str,[src/"cluster"/"chain.sbatch",release,out,blas,args.command,*rest]))
    audit=out/"audit"/(uuid.uuid4().hex+".json")
    (out/"logs").mkdir(exist_ok=True,parents=True)
    record=dict(command=cmd,python=sys.executable,release_sha256=snapshot)
    env=dict(os.environ,DQCP_PYTHON=sys.executable,DQCP_SNAPSHOT=snapshot)
    if args.command=="run":
        record.update(config_sha256=config_hash,config=cfg,chain_ids=chains)
        env["DQCP_CONFIG_SHA256"]=config_hash
    else:
        record.update(fixtures=fixtures)
        env["DQCP_FIXTURES_SHA256"]=identity(fixtures)
    write_json(audit,record)
    proc=subprocess.run(cmd,env=env,text=True,capture_output=True)
    write_json(audit,dict(record,job=proc.stdout.strip(),exit_code=proc.returncode,stderr=proc.stderr))
    if proc.returncode:
        print(proc.stderr,file=sys.stderr)
        proc.check_returncode()
    print(proc.stdout.strip())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="command",required=True)
    for name in ("freeze","benchmark","run"):
        p=sub.add_parser(name)
        p.add_argument("release",type=Path)
        p.add_argument("blas",type=Path)
        if name=="freeze":
            p.add_argument("--arch",default="")
        else:
            p.add_argument("out",type=Path)
            p.add_argument("--node")
            if name=="benchmark":
                p.add_argument("golden",type=Path)
            else:
                p.add_argument("config")
                p.add_argument("--chains",type=int,nargs="+")
                p.add_argument("--legacy",type=Path)
    submit(parser.parse_args())
