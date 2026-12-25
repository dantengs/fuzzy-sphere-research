"""Small blind transfer checks. Return booleans only, never coefficients."""
import json
from pathlib import Path
import sys
import numpy as np
from exact import basis
from transfer.discrete import make_step
from discrete import Transfer, dimension, trial

TOL = 1.e-9


def same(a,b):
    return (np.shape(a)==np.shape(b) and bool(np.isfinite(a).all())
            and bool(np.isfinite(b).all()) and bool(np.max(abs(a-b))<=TOL))


def permutation(n,s):
    if n not in (2,4,5):
        raise ValueError("small validation only")
    keys,idx,full = basis.sector(n,n+s,n-s)
    occupied = np.array([[(keys >> basis.bit(n,i,f)) & 1 for i in range(n)]
                         for f in range(4)])
    masks = np.array([sum((occupied[f,j] << j) for j in range(n)) for f in range(4)])
    rank = np.lexsort((*masks[::-1],occupied[0].sum(axis=0)))
    # Every inversion crosses an occupied earlier orbital in valley 1 with
    # a later orbital of valley 0 of the same spin.
    crossings = sum(occupied[f+1,i]*occupied[f,j]
                    for f in (0,2) for i in range(n) for j in range(i+1,n))
    signs = 1-2*(crossings[rank]&1)
    if len(rank) != dimension(n,s):
        raise RuntimeError("unexpected spin sector dimension")
    return keys, idx, full, rank, signs


def complex_ket(dim):
    j = np.arange(dim, dtype=float)+1
    return (np.sin(.31*j)+1j*np.cos(.47*j))/np.sqrt(dim)


def check(n, threads):
    if n not in (2,4,5) or threads != 2:
        raise ValueError("unregistered control")
    checks = {}
    maps = [permutation(n,s) for s in (0,1)]
    for s,(keys,ids,full,rank,parity) in enumerate(maps):
        old = make_step(n,n+s,n-s,.04)
        serial = Transfer(n,s,threads=1)
        parallel = Transfer(n,s,threads=threads)
        x = complex_ket(len(keys))
        v = (x[rank]*parity).copy()
        w = v.copy()
        entire = np.zeros((1,full),complex)
        entire[0,ids] = x
        for step in range(1,4):
            entire = old(entire)
            serial.advance(v)
            parallel.advance(w)
            reconstructed = np.zeros(full,complex)
            reconstructed[ids[rank]] = v*parity
            checks[f"spin{s}_step{step}"] = same(entire[0],reconstructed)
            checks[f"spin{s}_step{step}_threads"] = np.array_equal(v,w)
        w = (x[rank]*parity).copy()
        checks[f"spin{s}_batched"] = np.array_equal(v,parallel.advance(w,3))

    src,_,_,r,p = maps[0]
    dst,_,_,jr,jp = maps[1]
    parallel = Transfer(n,0,threads=threads)
    checks["trial"] = same(trial(n),basis.trial(n,src)[r]*p)
    x = complex_ket(len(src))
    v = x[r]*p
    h,ops = basis.contact(n,src,tuple(range(0,n,2)))
    for k,op in zip(range(0,n,2),ops):
        checks[f"V{k}"] = same(parallel.apply(v,"P",k), (op@x)[r]*p)
    measured = parallel.apply(v,"density")-parallel.apply(v,"P",0)
    checks["H"] = same(measured,(h@x)[r]*p)
    for m in (-1,0,1):
        ref = basis.current(n,src,dst,m) @ x
        checks[f"J{m}"] = same(parallel.apply(v,"Q",m),ref[jr]*jp)
    return dict(passed=all(checks.values()),checks=checks)


if __name__ == "__main__":
    report = check(int(sys.argv[1]),int(sys.argv[2]))
    with Path(sys.argv[3]).open("x") as f:
        json.dump(report,f,allow_nan=False)
    if not report["passed"]:
        raise SystemExit(1)
