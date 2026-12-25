"""Re-read a perf_pair cold checkpoint with the unmodified a11 verifier."""
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import sys
from time import perf_counter

from cost_replay import report
from spin_dmrg import checkpoint, sweep, verify


def check(log):
    lines = log.read_text().splitlines()
    def record(key):
        row, = (line for line in lines if line.startswith(key+" "))
        return json.loads(row[len(key)+1:])
    spec = record("trial")
    old = record("physics")["checks"]
    n = spec["config"]["N"]
    if (n not in (6,10) or record("replay_passed")!={"N":n,"mode":"cold"}
            or spec["mode"]!="cold" or spec["initial_generation"]!=0
            or log.name!=f"job-{int(spec['job'])}.out"):
        raise ValueError("expected a completed cold solve")
    base = Path(f"k{n}")
    cfg = json.loads((base/"config.json").read_bytes())
    if (cfg!=spec["config"] or cfg["threads"]!=int(os.environ["SLURM_CPUS_PER_TASK"])
            or cfg["source"]!=sha256(Path("inputs.sha256").read_bytes()).hexdigest()):
        raise ValueError("configuration mismatch")
    work = Path(__file__).resolve().parent
    if any(sha256((work/file).read_bytes()).hexdigest()!=digest
           for file,digest in spec["tools"].items()):
        raise ValueError("unmatched experiment snapshot")
    generation = 6 if n==10 else 8
    ref = work/f"run-{int(spec['job'])}"
    t = perf_counter()
    history,(rev,frames,x) = checkpoint.restore(ref,spec,generation)
    rows = verify.verify(sweep.end_sites(n,frames,x,not rev),cfg["g"],
                         cfg["threads"],streamed=n>=8)
    report("independent", job=spec["job"], elapsed=perf_counter()-t, checks=rows,
           peak_kib=sweep.peak(), log_sha256=sha256(log.read_bytes()).hexdigest())
    if len(rows)!=2 or len(old)!=2 or len(history)!=generation:
        raise ArithmeticError("incomplete replay")
    errors = []
    for a,b in zip(rows,old):
        if a.keys()!=b.keys() or len(a)!=10:
            raise ArithmeticError("different checks")
        errors.extend(abs(a[k]-b[k]) for k in a)
    if not all(math.isfinite(e) and e<=1e-9 for e in errors):
        raise ArithmeticError("cold verifier mismatch")
    report("audit_passed", values=len(errors), max_abs=max(errors))


if __name__=="__main__":
    check(Path(sys.argv[1]))
