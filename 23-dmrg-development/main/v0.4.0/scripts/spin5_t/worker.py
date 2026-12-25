"""Start one frozen T process and attest its imported project files."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import runpy
import sys


def require(ok,message):
    if not ok:
        raise RuntimeError(message)


def main(root,mode,argv):
    root = root.resolve()
    sources = {}
    for line in (root/"source.sha256").read_text().splitlines():
        h,name = line.split("  ")
        sources[name] = h
    active = [int(i) for i in os.environ["DQCP_PINNED"].split(",")]
    cores = int(os.environ["SLURM_CPUS_PER_TASK"])
    require(len(active)==cores and os.sched_getaffinity(0)==set(active),"affinity")
    require(os.environ["SLURMD_NODENAME"]=="example-node-384-0" and 1<=cores<=32,"wrong node")
    v4,v3 = root/"v0.4.0",root/"v0.3.0"
    entry = {"test":v4/"tests/test_spin5_single.py",
             "solve":v4/"scripts/spin5_t/run.py",
             "check":v4/"scripts/spin5_t/recheck.py"}[mode]
    # The running script directory is the migration tooling, never a solver root.
    sys.path[:1] = [str(p) for p in (v4,v4/"tools",v3,v3/"tests")]
    modules = {k.split(".")[0] for k in ("spin_dmrg","fsdmrg","scripts","env_batch","tools","native_gemm")}
    require(not modules.intersection(sys.modules),"a project module was previously imported")
    loaded = {}

    def attest(name,file):
        rel = Path(file).resolve().relative_to(root).as_posix()
        h = hashlib.sha256((root/rel).read_bytes()).hexdigest()
        require(sources.get(rel)==h,f"unexpected code {name}: {file}")
        loaded[name] = rel

    attest("entry",entry)
    expected = "v0.4.0/spin_dmrg/sweep.py"
    require(importlib.util.find_spec("spin_dmrg.sweep").origin==str(root/expected),"wrong engine")
    sys.argv = [str(entry),*argv]
    try:
        runpy.run_path(str(entry),run_name="__main__")
    except SystemExit as e:
        if e.code not in (None,0):
            raise
    for key,module in tuple(sys.modules.items()):
        path = getattr(module,"__file__",None)
        if key.partition(".")[0] in modules and path:
            attest(key,path)
    if mode!="solve" or argv[1]=="spin":
        require(loaded.get("spin_dmrg.sweep")==expected,"missing T engine")
    if mode=="solve" and argv[1]=="spin":
        require("env_batch.benchmark" in loaded and "native_gemm" in loaded,"missing native support")
    if mode=="check":
        require("spin_dmrg.charged_verify" in loaded and "tools.verify_join" in loaded,"wrong verifier")
    record = dict(root=str(root),mode=mode,args=argv,loaded=loaded)
    with Path("imports.json").open("x") as f:
        json.dump(record,f,sort_keys=True,indent=1)
    print("VERIFIED_IMPORTS",mode,len(loaded))


if __name__=="__main__":
    main(Path(sys.argv[1]),sys.argv[2],sys.argv[3:])
