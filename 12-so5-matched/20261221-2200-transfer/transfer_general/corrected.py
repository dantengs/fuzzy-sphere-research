"""Read-only e1 and n8v1 vacuum generations, disjoint new endpoint outputs."""
from pathlib import Path
import json
import os
import sys
cpu_count = len(os.sched_getaffinity(0))
from lattice import CUTS, archive, collect, compare
from stable import one_cut


def run(base, n, action, threads, attempt):
    if n not in (5,8) or not attempt.isdigit():
        raise ValueError("unsupported validation or attempt")
    old = base/("e1" if n==5 else "n8v1")
    out = base/("e2" if n==5 else "n8v2")
    if action=="merge":
        if n==8:
            from projection import finish
            finish(out,attempt)
        else:
            data = collect(out/"cuts")
            result = compare(data,base.parent/"ed01/step/curve200.npz")
            archive(out/"match/curve200.npz",data)
            with (out/"match/flags.json").open("x") as f:
                json.dump(result,f,allow_nan=False)
            if not result["passed"]:
                raise SystemExit(1)
        return
    j = int(action)
    if threads!=(2 if n==5 else 256) or cpu_count<threads or j not in CUTS:
        raise ValueError("unexpected resources or geometry")
    record = out/"attempts"/f"{attempt}-{j}.json"
    state = out/"attempts"/f"{attempt}-{j}.npz"
    if any((out/"cuts"/f"{j}.{extension}").exists() for extension in ("npz","json","lock")):
        raise RuntimeError("existing endpoint, refusing replacement")
    archive(state,one_cut(n,threads,old/"outer",j,record))
    for f in (state,record):
        f.chmod(0o400)
        os.link(f,out/"cuts"/(str(j)+f.suffix))


if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),sys.argv[5])
