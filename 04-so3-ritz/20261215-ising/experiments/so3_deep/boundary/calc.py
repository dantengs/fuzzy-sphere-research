"""Only analytic seed definitions and locally generated Ritz coefficients."""
import ctypes as ct
from pathlib import Path

import numpy as np

from spectrum import DEPTH, PRIMARY, SECTORS, check, kernel, levels, sealed_library, width


def high_low(a):
    f=np.asarray(a,np.float64)
    tail=np.asarray(a-f,np.float64)
    check(np.array_equal(f.astype(np.longdouble)+tail,a))
    return dict(hi=f.tolist(),lo=tail.tolist())


def matrix(lib,n,leg):
    fn=lib.contact_check
    fn.argtypes=[ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_size_t]
    fn.restype=ct.c_int
    d=2*n*(4*n-1)
    a=np.full(d*d,np.nan)
    check(fn(n,leg,a.ctypes.data_as(ct.POINTER(ct.c_double)),len(a))==0)
    check(np.isfinite(a).all())
    i=np.flatnonzero(a)
    return dict(dimension=d,index=i.tolist(),values=a[i].tolist())


def calculate(n,sector,leg,filename,expected):
    check(type(n) is int and 3<=n<=12 and leg in (0,1))
    data=kernel(n,sector,leg,filename,expected=expected)
    point=levels(data,PRIMARY)[-1]
    check(point["depth"]==DEPTH and point["cut"]==PRIMARY)
    b=DEPTH*width(n,sector)
    k=2 if sector=="S" else 1
    roots=point["roots"]
    check(1<=len(roots)<=k)
    # Never supply a different pole in case of a missing second state.
    c=np.zeros((b,k),dtype=np.longdouble)
    for i,r in enumerate(roots):
        c[:,i]=np.array(r["coefficients"],np.longdouble)+np.array(r["low"],np.longdouble)
    check(c.flags.c_contiguous and np.isfinite(c).all())
    check(ct.sizeof(ct.c_longdouble)==c.itemsize and np.finfo(c.dtype).nmant>=63)
    lib=sealed_library(Path(filename),expected)
    fn=lib.boundary_moments
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_int,ct.POINTER(ct.c_longdouble),ct.c_size_t,
                 ct.POINTER(ct.c_double),ct.c_size_t,ct.POINTER(ct.c_uint64),ct.c_size_t]
    fn.restype=ct.c_int
    r=2*k
    dst=np.full((2,2,b+r,r),np.nan)
    meta=(ct.c_uint64*5)()
    rc=fn(n,SECTORS.index(sector),leg,c.ctypes.data_as(ct.POINTER(ct.c_longdouble)),
          c.size,dst.ctypes.data_as(ct.POINTER(ct.c_double)),dst.size,meta,len(meta))
    if rc:
        raise ArithmeticError("boundary action "+str(rc))
    check(np.isfinite(dst).all() and meta[4]==np.finfo(c.dtype).nmant+1)
    return dict(n=n,sector=sector,parent=data,active=len(roots),C=high_low(c),
                insert=dict(hi=dst[0].tolist(),lo=dst[1].tolist()),counts=list(meta),
                two=matrix(lib,n,leg) if sector=="S" else None)
