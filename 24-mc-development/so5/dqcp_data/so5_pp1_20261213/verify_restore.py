"""Recompute the sealed PP1 report from the transferred archives on Ubuntu 24.04.

Usage in the original Python environment: python -B verify_restore.py /new/path
This script needs ~18 GB of temporary space beside that new destination.
Only freshly extracted inputs are temporary. It keeps the new report for comparison.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

P = "1a1e27a399868ff320bbe1a6815ee8d54d7ab9b7f639bdfd038f3e01740642e1"
S = "9c4e2f1c26ecd47a1343a48701722b28bb967658afc9655a827150d36afc0d0f"
R = "fb514674995e07224fe67e39ce7a99a73b149140e488b7e3023594e5775cfc0b"
T = "26ad323f536767b954de3ba023f9fca36005515b478aa0bda9dbcd3beb22e202"
C = "3cc1effeda86c098edea245b82cf558be96d32b6e58d1cf9cf3d371402cee351"


def require(value, wanted, source):
    if value!=wanted:
        raise ValueError(f"{source}: {value!r} differs from {wanted!r}")


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def restore(path, root, digest):
    import tarfile
    start = time.monotonic()
    require(sha(path),digest,path.name)
    with path.open("rb",buffering=4*1024*1024) as f:
        with tarfile.open(fileobj=f,mode="r|",bufsize=65536) as q:
            q.extractall(root,filter="data")
    return time.monotonic()-start


def main():
    bundle = Path(__file__).resolve().parent
    target = Path(sys.argv[1]).resolve()
    if target.exists() or bundle in target.parents:
        raise ValueError("use a fresh destination outside the evidence bundle")
    start = time.monotonic()
    record = dict(plan=P,seal=S,report=R,study=T,execution=C)
    with TemporaryDirectory(dir=target.parent,prefix="pp1-verify-") as tmp:
        root = Path(tmp)
        record["runtime_s"] = restore(bundle/"runtime/execution.tar",root,C)
        record["study_s"] = restore(bundle/"study.tar",root,T)
        for filename,digest in (("plan.json",P),("seal.json",S)):
            require(sha(root/"study"/filename),digest,filename)
        env = dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
                   OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
        for name in ("PYTHONPATH","PYTHONHOME"):
            env.pop(name,None)
        then = time.monotonic()
        key = subprocess.check_output([sys.executable,"-B","-m","frontend.physical_study",
                 "analyze",root/"study",P,S,target],cwd=root/"src",env=env,text=True).strip()
        record["analysis_s"] = time.monotonic()-then
        require(key,R,"analyze")
        require(sha(target/"report.json"),R,"report.json")
        require((target/"COMPLETE").read_text(),R,"COMPLETE")
        paths = {p.name for p in target.iterdir()}
        require(paths,{p.name for p in (bundle/"results").iterdir()},"report files")
        for name in paths:
            require(sha(target/name),sha(bundle/"results"/name),name)
        record["byte_equal"] = sorted(paths)
    record["wall_s"] = time.monotonic()-start
    print(json.dumps(record,indent=2))


if __name__=="__main__":
    main()

