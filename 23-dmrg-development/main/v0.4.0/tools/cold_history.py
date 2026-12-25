"""Measure a saved prefix of a public, completed cold run without advancing it."""
from collections import Counter
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import runpy
import sys
from time import perf_counter

from cost_replay import report
from perf_pair import spec_for
from spin_dmrg import checkpoint, sweep, verify
from verify_join import install


def prefix(n, job, generation):
    _, _, spec, original = spec_for(n,"cold")
    if not 1 <= generation <= original["sweeps"]:
        raise ValueError("generation outside the cold schedule")
    spec["job"] = str(job)
    work = Path(__file__).resolve().parent
    log = work.parent/f"job-{job}.out"
    def record(key):
        line, = (s for s in log.read_text().splitlines() if s.startswith(key+" "))
        return json.loads(line[len(key)+1:])
    if record("trial")!=spec or record("replay_passed")!={"N":n,"mode":"cold"}:
        raise ValueError("incomplete or unmatched source job")
    report("prefix", job=job, sweep=generation, log_sha256=sha256(log.read_bytes()).hexdigest())
    cfg = spec["config"]
    t = perf_counter()
    hist,(rev,frames,x) = checkpoint.restore(work/f"run-{job}",spec,generation)
    if len(hist)!=generation or [h["cap"] for h in hist]!=original["caps"][:generation]:
        raise ValueError("schedule mismatch")
    sites = sweep.end_sites(n,frames,x,not rev)
    stats = Counter()
    install("native",stats)
    rows = verify.verify(sites,cfg["g"],cfg["threads"],streamed=True)
    elapsed = perf_counter()-t
    if len(rows)!=2 or len(hist[-1]["aux"])!=2 or min(stats["L_products"],stats["R_products"])<=0:
        raise ArithmeticError("incomplete measurement")
    diff = [abs(r["energy"]+cfg["penalty"]*r["L2"]-e) for r,e in zip(rows,hist[-1]["aux"])]
    if not all(math.isfinite(d) and d<=1e-8 for d in diff):
        raise ArithmeticError("auxiliary identity")
    timing = record("pair")
    candidate = dict(N=n, g=cfg["g"], threads=cfg["threads"], sweeps=generation,
                     checks=rows, energies=[r["energy"] for r in rows],
                     dmrg_s=timing["init"]+sum(h["elapsed"] for h in hist),
                     peak_kib=max(h["peak_kib"] for h in hist))
    report("physics", checks=rows, elapsed=elapsed, peak_kib=sweep.peak(), reconstruction=diff)
    compare = runpy.run_path("tests/baseline.py")["compare"]
    result = compare(candidate,"/work/example/dqcp_dmrg/v0.4.0/verify-dev-01")
    # Prefix peaks are in-sweep samples only. Do not claim a new complete process.
    for key in ("cold_scan_ratio_if_comparable","peak_no_growth"):
        result.pop(key)
    report("baseline",**result)


if __name__=="__main__":
    prefix(*map(int,sys.argv[1:]))
