"""One sealed MC-only replay. All 128 captured block matrices remain unchanged."""
import ctypes as ct
from pathlib import Path
import sys
from time import perf_counter, process_time

import numpy as np


def require(ok):
    if not ok:
        raise ArithmeticError("precision contract")


def solve(g,k):
    g = np.ascontiguousarray(g,dtype=np.float64)
    k = np.ascontiguousarray(k,dtype=np.float64)
    m,n,_ = g.shape
    require(g.shape==k.shape==(m,n,n))
    out = np.full((m+1,n),np.nan)
    require(lib.spectra(n,m,g,k,out)==0 and np.isfinite(out).all())
    require(np.all(np.diff(out,axis=1)>=0))
    return out


def synthetic():
    for n in range(1,14):
        e = np.arange(n)*.5-1.
        b = np.eye(n)
        if n>1:
            b[0,1]=1.
            b[1,1]=2.**(-14)
        x = np.arange(64)%2
        weights = 1.+x[:,None,None]/2.
        g = weights*(b.T @ b)
        k = weights*(b.T @ (e[:,None]*b))
        require(np.max(np.abs(solve(g,k)-e))<1e-10)


def replay(data):
    for name in list(data):
        if name.startswith("all_"):
            data["prior_"+name] = data.pop(name)
    for j,sl in enumerate((slice(None),slice(64),slice(64,128))):
        parts = []
        for d in (0,1):
            levels = []
            for i in range(7):
                g,k = (data[f"{p}{i}"][sl] for p in "GK")
                idx = data[f"mask{i}"] if not d else np.arange(g.shape[1])
                levels.append(solve(g[:,idx][:,:,idx],k[:,idx][:,:,idx]))
            energy = np.hstack(levels)
            h = levels[3][:,0]-levels[1][:,0]
            require(np.all(h!=0.))
            gap = energy-energy[:,0:1]
            parts.extend((h[:,None],energy,gap,gap/h[:,None]))
        matrix = np.hstack(parts)
        full, deleted = matrix[0],matrix[1:]
        m = len(deleted)
        if j==0:
            for key in ("value","se","bias","cov"):
                data["all_"+key] = np.full_like(data["prior_all_"+key],np.nan)
        data["all_value"][j] = full
        data[f"all_deleted{j}"] = deleted
        delta = deleted-full
        shift = delta.mean(axis=0)
        centered = delta-shift
        cov = (m-1)/m*(centered.T @ centered)
        data["all_se"][j] = np.sqrt(np.diag(cov))
        data["all_cov"][j] = cov
        data["all_bias"][j] = (m-1)*shift
    require(all(np.isfinite(v).all() for v in data.values()))


if __name__=="__main__":
    require(4<=int(sys.argv[1])<=8)
    runtime = ct.CDLL(str(Path("libquadmath.so.0").resolve()),mode=ct.RTLD_GLOBAL)
    lib = ct.CDLL(str(Path("quad.so").resolve()))
    ptr = lambda n:np.ctypeslib.ndpointer(np.float64, n, flags="C_CONTIGUOUS")
    lib.spectra.argtypes = [ct.c_int,ct.c_int,ptr(3),ptr(3),ptr(2)]
    lib.spectra.restype = ct.c_int
    with np.errstate(invalid="raise",divide="raise",over="raise"):
        synthetic()
        with np.load("original.npz") as orig:
            data = dict(orig)
        wall,cpu = perf_counter(),process_time()
        replay(data)
        data.update(refine_wall=perf_counter()-wall,refine_cpu=process_time()-cpu)
        with open("mc.npz","xb") as out:
            np.savez(out,**data)
