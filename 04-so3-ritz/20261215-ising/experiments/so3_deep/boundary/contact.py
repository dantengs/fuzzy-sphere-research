"""Independent full two-body convention check on a finite orbital shell.

Each column is a normalized ordered Fock pair (i,f)<(j,g). The density
sum is over *ordered* flavors. Pair removal uses a single triangle, as
in the segmented two-flavor implementation. The raw matrix is supplied
by a separately compiled C++ worker. No low-energy spectrum is needed.
"""
from itertools import combinations
from math import comb, sqrt

import numpy as np


def require(ok):
    if not ok:
        raise ArithmeticError("two-particle convention")


def operator(n):
    pairs=list(combinations(range(4*n),2))
    ix={key:i for i,key in enumerate(pairs)}
    dim=len(ix)
    # Relabel (02,13) into (03,12). A single permutation acts on
    # both the creation and annihilation side, including the CAR sign.
    flavor=(0,1,3,2)
    density=np.zeros((dim,dim))
    pair=np.zeros_like(density)
    negative=np.zeros_like(density)
    diagonal=np.zeros_like(density)
    for t in range(2*n-1):
        def remove(a,b):
            r=np.zeros(dim)
            for i in range(n):
                j=t-i
                if 0<=j<n:
                    u,v=4*i+flavor[a],4*j+flavor[b]
                    if u==v:
                        continue
                    weight=sqrt(comb(n-1,i)*comb(n-1,j)/comb(2*n-2,t))
                    r[ix[min(u,v),max(u,v)]] += (1 if u<v else -1)*weight
            return r
        def add(data,k):
            indices=np.flatnonzero(k)
            data[np.ix_(indices,indices)]+=np.outer(k[indices],k[indices])
        for a in range(4):
            for b in range(4):
                r=remove(a,b)
                require(abs(r@r-float(a!=b))<2.e-14)
                add(density,r)
        u,v=remove(0,2),remove(1,3)
        require(u@v==0)
        add(pair,u+v)
        add(negative,u-v)
        add(diagonal,u)
        add(diagonal,v)
    target=density-pair
    # Negative controls. Do not re-fit a coupling or energy origin.
    wrong=[density-4*pair,density-negative,density-diagonal,density*.5-pair]
    return target,wrong


def confirm(n,compressed,other):
    d=2*n*(4*n-1)
    target,wrong=operator(n)
    require(compressed==other)
    require(set(compressed)=={"dimension","index","values"} and compressed["dimension"]==d)
    cols=np.array(compressed["index"])
    values=np.array(compressed["values"],float)
    require(len(cols)>0 and cols.ndim==values.ndim==1 and cols.shape==values.shape)
    require(np.issubdtype(cols.dtype,np.integer) and np.all(np.diff(cols)>0))
    require(cols[0]>=0 and cols[-1]<d*d and np.isfinite(values).all() and np.all(values!=0))
    h=np.zeros((d,d))
    h.ravel()[cols]=values
    require(np.max(abs(h-h.T))<=1.e-13)
    error=float(np.max(abs(h-target)))
    controls=[float(np.max(abs(h-w))) for w in wrong]
    require(error<2.e-13 and min(controls)>.1)
    # For one contact harmonic there are five eigenvalues two and
    # one zero. Test the polynomial identity without a spectral solve.
    require(abs(np.trace(h)-10*(2*n-1))<1.e-10)
    require(np.max(abs(h@h-2*h))<1.e-12)
    return dict(dimension=d,entries=d*d,nonzero=len(cols),error=error,negative=controls)
