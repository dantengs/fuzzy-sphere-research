"""Central cut after exact global internal-singlet projection, diagnostic only."""
from collections import defaultdict
import gzip
import json
from math import sqrt
import os
from pathlib import Path
import resource
import sys
import tempfile
from time import monotonic

import numpy as np

from fsdmrg import checkpoint
from fsdmrg.run import atomic_json
from multiplet_bounds import AB, C2, dimension
from spaces_n10 import inputs, EPS
from spin5_budget import branches
from spin5_density import _rows, _spectra, channels, patterns_of
from spin5_n10 import _budget
from spin5_suffix import _basis, _suffix
from spin5_work import compare


def _sign(bits, c):
    swaps = sum((bits >> (4*m+1)) & (bits >> (4*m+2)) & 1 for m in range(c//2))
    return (1-2*(swaps & 1))[:,None]


def _blocks(state, target):
    size = len(state)
    if size not in (8,12,20) or target != (size,0,0,0):
        raise ValueError("expected N4/6 test or N10 AB singlet")
    c = size//2
    expand = _rows(state,c)
    rows, local = _basis(size,c)
    qs, right = _suffix(state,target,c,rows,local)
    pl = patterns_of(range(1-c,0,2))
    pr = patterns_of(range(1,c,2))
    sectors = defaultdict(list)
    for n,x,y,z in sorted(qs):
        sectors[size-n,-z].append((x,y))
    try:
        for (n,z), labels in sectors.items():
            l, r = {}, {}
            for x,y in labels:
                q, s = (n,x,y,z), (size-n,x,y,-z)
                p, a = expand(c,q,x,y)
                t, b = rows[c][s], right(s)[q]
                l[x,y] = p, [_sign(p,c)*a]
                r[x,y] = t, [_sign(t,c)*b]
            left = channels(l,pl[n,z])
            rhs = channels(r,pr[size-n,-z])
            # In these real bases the unitary part of symplectic conjugation
            # is the product of the A and B pi rotations. Every normalized
            # AB singlet in the parent singlet has the same sign.
            for lam in left.keys() & rhs.keys():
                d = dimension(*lam,C2)
                block = sum(sqrt(dimension(*mu,AB)/d)*(left[lam][mu][0] @ rhs[lam][mu][0].T)
                            for mu in left[lam])
                yield (n,*lam,z), block
    finally:
        expand.cache_clear()


def projected(states, target, coeff):
    out = {}
    for i,state in enumerate(states):
        for q, x in _blocks(state,target):
            if q not in out:
                out[q] = np.zeros((2,*x.shape))
            out[q] += coeff[i,:,None,None]*x
    gram = sum(x.reshape(2,-1) @ x.reshape(2,-1).T for x in out.values())
    w,u = np.linalg.eigh(gram)
    if not w[0]>1e-10 or w[-1]>1+1e-10:
        raise ValueError("invalid projected pair")
    # Symmetric orthogonalization preserves the two-dimensional subspace.
    rotate = (u/np.sqrt(w)) @ u.T
    for x in out.values():
        x[:] = (rotate @ x.reshape(2,-1)).reshape(x.shape)
    return gram, out


def _restricted(spec):
    pieces = defaultdict(list)
    for (n,a,b,z), x in spec.items():
        for mu in branches(a,b):
            pieces[(n,*mu,z)].append(x*(dimension(*mu,AB)/dimension(a,b,C2)))
    result = {}
    for q,parts in pieces.items():
        y = np.hstack(parts)
        result[q] = y[:,np.argsort(-y.sum(axis=0))]
    return result


def measure(role, work, out):
    if role not in ("pair","pair_resume"):
        raise ValueError("only the open N10 pair")
    start = monotonic()
    driver, target, states, src, checks, hashes = inputs(role,work/"scratch")
    g, blocks = projected(states,target,np.array(src["records"][-1]["coeff"]))
    loss = 1-g.diagonal()
    for p,d in zip(loss,checks):
        # In the AB singlet sector only (b,b) occur, C2 >= 2 off the singlet.
        mean = d["C2"]
        if not mean**2/(d["C2_residual"]**2+mean**2)-1e-10 <= p <= mean/2+1e-10:
            raise ValueError("singlet loss violates Casimir bounds")
    report = dict(role=role,inputs=hashes,job=os.environ["SLURM_JOB_ID"],
                  host=os.environ["SLURMD_NODENAME"],code=checkpoint._digest(Path("inputs.sha256")),
                  gram=g.tolist(),loss=loss.tolist(),sides={},work={})
    counts = {}
    for side in ("L","R"):
        spec = {q:_spectra(x if side=="L" else x.transpose(0,2,1),False)[0] for q,x in blocks.items()}
        if np.max(abs(sum(y.sum(axis=1) for y in spec.values())-1))>1e-10:
            raise ValueError("projected state trace")
        report["sides"][side] = {}
        for name,data in (("G",spec),("AB",_restricted(spec))):
            report["sides"][side][name],counts[name,side] = _budget(data)
        with gzip.open(out/f"{side}.json.gz","wt",compresslevel=2) as f:
            json.dump([[list(q),v[:,v.mean(axis=0)>1e-28].tolist()] for q,v in spec.items()
                       if np.any(v>1e-28)],f,allow_nan=False)
    for e in EPS:
        report["work"][str(e)] = compare(*(counts[name,s][e] for name in ("AB","G") for s in "LR"))
    report["seconds"] = monotonic()-start
    report["peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    atomic_json(str(out/"report.json"),report)
    print("complete",role,loss,report["seconds"],report["peak_kib"],flush=True)


if __name__ == "__main__":
    role = sys.argv[1]
    out = Path(f"singlet-{os.environ['SLURM_JOB_ID']}-{role}")
    out.mkdir()
    with tempfile.TemporaryDirectory(dir="/tmp",prefix=out.name+"-") as scratch:
        measure(role,Path(scratch),out)
