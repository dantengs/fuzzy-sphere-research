"""Spin(5) invariant spectra on the two small sides and the central cut."""
from collections import Counter
import gzip
import json
import os
import resource
import sys
import tempfile
from pathlib import Path
from time import monotonic

import numpy as np

from fsdmrg import checkpoint
from fsdmrg.run import atomic_json
from spaces_n10 import EPS, inputs
from spin5_budget import _distance, _keep, _ranked
from spin5_density import prefix, invariant
from spin5_suffix import suffix
from spin5_work import compare, local_dims

CONTROL = {"pair":"43897-pair-H", "current":"43898-current-H",
           "pair_resume":"43900-pair_resume-state", "current_resume":"43901-current_resume-state"}


def _load(control, name, cut, complement=False):
    with gzip.open(control/f"{name}-{cut}.json.gz", "rt") as f:
        return {((20-n,a,b,-z) if complement else (n,a,b,z)):np.array(p)
                for (n,a,b,z),p in json.load(f)}


def _budget(spec):
    """Optimal for the chosen equal mixture. Retain actual losses per root."""
    ranked = _ranked({q:p.mean(axis=0) for q,p in spec.items()})
    report, counts = {}, {}
    for e in EPS:
        m, loss = _keep(ranked,e)
        per_root = sum(y[:,m[q]:].sum(axis=1) for q,y in spec.items())
        if abs(per_root.mean()-loss)>1e-14 or per_root.max()>len(per_root)*e+1e-15:
            raise ValueError("root loss mismatch")
        report[str(e)] = dict(kept=sum(m.values()),mean_loss=loss,loss=per_root.tolist())
        counts[e] = m
    return report, counts


def _complement(counts):
    return Counter({(20-n,a,b,-z):v for (n,a,b,z),v in counts.items()})


def measure(role, work, out):
    start = monotonic()
    driver, target, states, src, _, hashes = inputs(role,work/"scratch")
    control = Path("../v1")/("obs-"+CONTROL[role])
    ref = json.loads((control/"report.json").read_text())
    if (ref["inputs"] != hashes or ref["role"] != role or
            ref["code"] != "ce4126696ad7b869cf9a86d0293f9fae4a635b5943db19a8ba3ef838c5b753bd"):
        raise ValueError("wrong control")
    nr = len(states)
    coeff = np.array(src["records"][-1]["coeff"])
    report = dict(role=role,control=checkpoint._digest(control/"report.json"),
                  job=os.environ["SLURM_JOB_ID"], host=os.environ["SLURMD_NODENAME"],
                  code=checkpoint._digest(Path("inputs.sha256")), sides={}, work={})
    counts = {}
    for cut, side, fn in ((8,"L",prefix),(12,"R",suffix),(10,"L",prefix),(10,"R",suffix)):
        z = list(range(-9,11,2))
        right = side == "R"
        plan = z[cut//2:] if right else z[:cut//2]
        ab, g, each = invariant(fn(states,target,cut,coeff),plan,nr)
        if nr==2:
            name = "mix_right" if right else "mix_left"
        else:
            name = "J_physical_right" if right else "J_path_left"
        delta = 2*_distance({q:v.mean(axis=0) for q,v in ab.items()},
                            _load(control,name,cut,right and nr==2))
        if nr==2:
            for label, single in zip(("vacuum","S"),each):
                delta = max(delta,2*_distance(single,_load(control,label,cut,right)))
        if not delta<1e-10:
            raise ValueError(f"AB half expansion/QR mismatch {cut} {side} {delta}")
        item = dict(AB_check_L1=float(delta))
        for name,spec in (("AB",ab),("G",g)):
            item[name],counts[cut,side,name] = _budget(spec)
            with gzip.open(out/f"{cut}-{side}-{name}.json.gz","wt",compresslevel=2) as f:
                json.dump([[list(q),v[:,v.mean(axis=0)>1e-28].tolist()] for q,v in spec.items()
                           if np.any(v>1e-28)],f,allow_nan=False)
        report["sides"][f"{cut}{side}"] = item
        print("projected",cut,side,delta,monotonic()-start,flush=True)
    for e in EPS:
        row = dict(central_two_orbitals=local_dims(
            *(counts[c,s,g][e] for g in ("AB","G") for c,s in ((8,"L"),(12,"R"))), target))
        if nr==2:
            row["central_H"] = compare(counts[10,"L","AB"][e],_complement(counts[10,"R","AB"][e]),
                                       counts[10,"L","G"][e],_complement(counts[10,"R","G"][e]))
        report["work"][str(e)] = row
    report["seconds"] = monotonic()-start
    report["peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    atomic_json(str(out/"report.json"), report)
    print("complete",role,report["seconds"],report["peak_kib"],flush=True)


if __name__ == "__main__":
    role = sys.argv[1]
    out = Path(f"spin-{os.environ['SLURM_JOB_ID']}-{role}")
    out.mkdir()
    with tempfile.TemporaryDirectory(dir="/tmp",prefix=out.name+"-") as scratch:
        measure(role,Path(scratch),out)
