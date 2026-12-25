"""Fresh-process validation on a released a11 checkpoint. No new snapshots."""
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from cost_replay import hook, report, times
from spin_dmrg import checkpoint, sweep, verify, stream_verify as sv


def geometry(left, right, stats):
    """Count original product shapes, including all repeats from row tiling."""
    keys = [k for k in left if k in right]
    if not keys:
        return
    h, w = sv._rows(left,keys)[1], sv._rows(right,keys)[1]
    tile = max(1,(1<<21)//w)
    nr = (h+tile-1)//tile
    stats["sectors"] += 1
    stats["repeated_sectors"] += int(nr>1)
    stats["row_tiles"] += nr
    stats["max_tiles"] = max(stats["max_tiles"],nr)
    stats["max_join_bytes"] = max(stats["max_join_bytes"],16*h*w)
    for label, side in (("L",left),("R",right)):
        products, same_a, same_r = set(),set(),set()
        add = Counter()
        for k in keys:
            for row,R,A,_ in side[k]:
                flop = 2*R.size*A.shape[int(label=="L")]
                add["products"] += 1
                add["flops"] += flop
                for seen, pair, name in ((products,(id(R),id(A)),"unique"),
                                         (same_a,(k,row,id(A)),"group_a"),
                                         (same_r,(k,row,id(R)),"group_r")):
                    if pair not in seen:
                        seen.add(pair)
                        add[name] += flop
        for key,v in add.items():
            stats[label+"_"+key] += v
        stats[label+"_actual_flops"] += nr*add["flops"]
        stats[label+"_actual_products"] += nr*add["products"]


def profile(N, mode):
    if N not in (6,8,10):
        raise ValueError("released sizes only")
    base = Path(f"k{N}")
    cfg = json.loads((base/"config.json").read_bytes())
    if (cfg["N"]!=N or cfg["source"]!=sha256(Path("inputs.sha256").read_bytes()).hexdigest()
            or cfg["threads"]!=int(os.environ["SLURM_CPUS_PER_TASK"])):
        raise ValueError("wrong source, system size or thread count")
    job = {6:44042,8:44045,10:44048}[N]
    reference = json.loads((base/f"verified-{job}.json").read_bytes())
    generation = reference["sweeps"]
    if any(reference[k] != v for k,v in cfg.items()):
        raise ValueError("reference identity mismatch")
    _, (rev,frames,x) = checkpoint.restore(base/"checkpoints", cfg, generation)
    sites = sweep.end_sites(N,frames,x,not rev)
    report("profile", N=N, mode=mode, version=sha256(Path(__file__).read_bytes()).hexdigest(),
           config=cfg, generation=generation, reference=job)
    extra = Counter()
    if mode not in ("base","count"):
        import verify_join as change
        report("variant", sha256=sha256(Path(change.__file__).read_bytes()).hexdigest())
        change.install(mode, extra)
    for obj, name in [(verify, "paths"),(verify.audit,"_columns"),(verify.audit,"_raw_mpo")]:
        hook(obj, name, name)
    hook(sv, "_side", lambda *a: "right" if a[-1] else "left")
    hook(sv, "_append", "append")
    hook(sv, "_form", lambda *a: "form_R" if a[5] else "form_L")
    columns, append = sv.columns, sv._append
    if mode=="count":
        def counted(acc,left,right):
            geometry(left,right,extra)
            return append(acc,left,right)
        sv._append = counted

    order = iter((op,i) for op in ("H","L2","C2") for i in (0,1))
    def traced(*args, **kw):
        before = {k:v.copy() for k,v in times.items()}
        extra.clear()
        op, i = next(order)
        result = columns(*args, **kw)
        report("part", operator=op, root=i, extra=extra, peak_kib=sweep.peak(),
               timers={k:v-before.get(k,Counter()) for k,v in times.items() if v!=before.get(k)})
        return result
    sv.columns = traced
    t = perf_counter()
    rows = verify.verify(sites, cfg["g"], cfg["threads"], streamed=True)
    wall = perf_counter()-t
    if next(order,None) is not None or len(rows)!=2:
        raise ArithmeticError("missing roots or operators")
    report("verification", elapsed=wall, times=times, peak_kib=sweep.peak(), rows=rows)
    err = Counter()
    for row,old in zip(rows,reference["checks"]):
        if row.keys()!=old.keys():
            raise ArithmeticError("different checks")
        for k,v in row.items():
            if not np.isfinite(v):
                raise ArithmeticError(k)
            err[k] = max(err[k],abs(v-old[k]))
    report("difference", **err)
    if max(err.values())>1e-9:
        raise ArithmeticError("disagrees with independent reference")
    report("passed", mode=mode, N=N, max_abs=max(err.values()), elapsed=wall, peak_kib=sweep.peak())


if __name__=="__main__":
    profile(int(sys.argv[1]), sys.argv[2])
