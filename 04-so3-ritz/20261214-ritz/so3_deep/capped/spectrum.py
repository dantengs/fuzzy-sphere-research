"""Finite-shell S,J,T Ritz values. No data lookup, reference eigenvectors or fit."""
import ctypes as ct
from hashlib import sha256
import math
import os
from threading import Lock
from pathlib import Path

import numpy as np


SECTORS = ("S","J","T")
DEPTH = 8
PRIMARY = 1.e-8
CUTS = (PRIMARY,1.e-7,1.e-9)
FIELDS = ("lengths","G","B","K")


def check(test):
    if not test:
        raise ArithmeticError("pole invariant")


def width(n,sector):
    return max(1,(n+1)//2-1) if sector=="S" else 1


def validate(n,sector):
    if type(n) is not int or not 3<=n<=16 or sector not in SECTORS:
        raise ValueError("64 bit representation needs 3..16 orbitals and S, J or T")


_lib_lock = Lock()
_libraries = {}


def sealed_library(path,expected):
    """Bind the exact bytes checked, even if the source path changes."""
    import fcntl
    raw = path.read_bytes()
    check(expected==sha256(raw).hexdigest() and raw.startswith(b"\x7fELF"))
    with _lib_lock:
        if expected not in _libraries:
            fd = os.memfd_create("orbit",os.MFD_CLOEXEC | os.MFD_ALLOW_SEALING)
            try:
                check(os.write(fd,raw)==len(raw))
                flags = fcntl.F_SEAL_SEAL|fcntl.F_SEAL_SHRINK|fcntl.F_SEAL_GROW|fcntl.F_SEAL_WRITE
                fcntl.fcntl(fd,fcntl.F_ADD_SEALS,flags)
                check(fcntl.fcntl(fd,fcntl.F_GET_SEALS) & flags == flags)
                check(os.pread(fd,len(raw),0)==raw)
                # Retain the fd for the lifetime of its loader name.
                _libraries[expected] = (fd,ct.CDLL("/proc/self/fd/"+str(fd)))
            except BaseException:
                os.close(fd)
                raise
        return _libraries[expected][1]


def kernel(n,sector,leg=0,library=None,*,expected):
    validate(n,sector)
    check(type(leg) is int and leg in (0,1))
    path = Path(library).resolve(strict=True) if library else Path(__file__).resolve().with_name("orbit.so")
    check(np.finfo(np.longdouble).nmant>=63)
    action = sealed_library(path,expected).orbit_moments
    action.argtypes = [ct.c_int,ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_size_t,
                       ct.POINTER(ct.c_uint64),ct.c_size_t]
    action.restype = ct.c_int
    b = DEPTH*width(n,sector)
    length = b+3*b*b
    array = (ct.c_double*(2*length))()
    stats = (ct.c_uint64*6)()
    rc = action(n,SECTORS.index(sector),leg,array,len(array),stats,len(stats))
    if rc:
        raise ArithmeticError("kernel "+str(rc))
    numbers = np.ctypeslib.as_array(array).reshape(2,length)
    check(np.isfinite(numbers).all() and stats[3]==np.finfo(np.longdouble).nmant+1>=64)

    def decode(raw):
        return dict(lengths=raw[:b].tolist(),
                    **dict(zip(FIELDS[1:],raw[b:].reshape(3,b,b).tolist())))
    return dict(n=n,sector=sector,leg=leg,counts=list(stats),
                library=expected,
                **decode(numbers[0]),tail=decode(numbers[1]))


def unpack(doc):
    n,k = doc["n"],doc["sector"]
    validate(n,k)
    b = DEPTH*width(n,k)
    native = "leg" in doc
    if native:
        check(set(doc)==set(FIELDS)|{"n","sector","tail","leg","counts","library"})
        check(set(doc["tail"])==set(FIELDS) and type(doc["leg"]) is int and doc["leg"] in (0,1))
        check(len(doc["counts"])==6 and doc["counts"][3]==np.finfo(np.longdouble).nmant+1>=64)
    else:
        check(set(doc)==set(FIELDS)|{"n","sector"} and n<=6)
    rows = []
    for field in FIELDS:
        main = np.asarray(doc[field],dtype=np.longdouble)
        low = np.asarray(doc["tail"][field],dtype=np.longdouble) if native else np.zeros_like(main)
        check(main.shape==low.shape==((b,) if field=="lengths" else (b,b)))
        check(np.isfinite(low).all() and np.isfinite(main).all())
        check(np.all(np.abs(low)<=np.maximum(1.,np.abs(main))*1.e-15))
        value = main+low
        check(np.array_equal(value.astype(float),main) and np.array_equal(value-main,low))
        rows.append(value)
    return rows


def levels(data,cutoff=PRIMARY):
    """Canonical metric orthogonalization at a declared relative cutoff."""
    n,sector = data["n"],data["sector"]
    check(cutoff in CUTS)
    size = width(n,sector)
    norms,metric,insertion,square = unpack(data)
    check(np.all(norms>=0) and np.min(norms[:size])>1.e-9)
    for mat in (metric,insertion,square):
        check(np.max(np.abs(mat-mat.T))<=1.e-9*max(1.,np.max(np.abs(mat))))
    # K = (D Psi)^* (D Psi). H is a sum of positive interaction channels.
    joint = np.block([[metric,insertion],[insertion.T,square]])
    for mom in (square,joint,insertion+(2*n-1)*metric):
        eig = np.linalg.eigvalsh(np.asarray((mom+mom.T)/2,float))
        check(eig[0]>=-1.e-9*max(1.,np.max(abs(mom))))
    for j in range(size):
        stopped = False
        for i in range(j,len(norms),size):
            check(not stopped or norms[i]==0)
            if norms[i]<=1.e-9:
                check(all(not mat[i].any() and not mat[:,i].any()
                          for mat in (metric,insertion,square)))
                stopped = True
    steps = []
    for depth in range(1,DEPTH+1):
        b = depth*size
        flags = []
        def part(mat):
            x = mat[:b,:b]
            return (x+x.T)*.5
        g,h,k = map(part,(metric,insertion,square))
        lam,vec = np.linalg.eigh(np.array(g,float))
        check(lam[-1]>0 and lam[0]>-1.e-10*max(1.,lam[-1]))
        bound = cutoff*lam[-1]
        if np.min(np.abs(lam-bound))<=.01*bound:
            flags.append("METRIC_EDGE")
        keep = lam>bound
        rank = int(keep.sum())
        frame = (vec[:,keep]/np.sqrt(lam[keep])).astype(np.longdouble)
        check(np.max(np.abs(frame.T@g@frame-np.eye(rank)))<2.e-6)
        # The second metric whitening removes eigenvector roundoff in
        # nearly null directions. It never changes the retained span.
        gram = np.asarray(frame.T@g@frame,float)
        l = np.linalg.cholesky((gram+gram.T)/2)
        frame = frame@np.linalg.solve(l.T,np.eye(rank)).astype(np.longdouble)
        little = frame.T@h@frame
        en,rot = np.linalg.eigh(np.array((little+little.T)/2,float))
        take = min(rank,2 if sector=="S" else 1)
        if take < (2 if sector=="S" else 1):
            flags.append("MISSING")
        roots = []
        for j in range(take):
            c = frame@rot[:,j].astype(np.longdouble)
            c /= np.sqrt(c@g@c)
            e = c@h@c
            check(abs(e-en[j])<=1.e-7*max(1.,abs(e)))
            defect = frame.T@(h@c-e*(g@c))
            gal = float(np.sqrt(defect@defect))
            if gal>1.e-7:
                flags.append("GALERKIN_"+str(j))
            # Keep the signed cancellation result. A negative value never
            # becomes evidence for a vanishing full-space residual.
            signed = c@(k@c)-2*e*(c@(h@c))+e*e*(c@(g@c))
            r2 = float(signed)
            check(math.isfinite(r2))
            if r2<0:
                flags.append(("NEGATIVE_K_" if r2 < -1.e-7 else "ROUNDING_K_")+str(j))
            roots.append(dict(energy=float(e+(2*n-1)),width_sq=r2,
                              width=math.sqrt(r2) if r2>=0 else None,galerkin=gal,
                              coefficients=np.array(c,float).tolist(),
                              low=(c-c.astype(float)).astype(float).tolist(),
                              shift=[float(e),float(e-float(e))],
                              width_sq_tail=float(signed-r2),
                              mantissa=int(np.finfo(np.longdouble).nmant)))
            if steps and j<len(steps[-1]["roots"]) and roots[j]["energy"]>steps[-1]["roots"][j]["energy"]+1.e-7:
                flags.append("NONNESTED_"+str(j))
        steps.append(dict(depth=depth,rank=rank,cut=cutoff,metric=lam.tolist(),
                          roots=roots,flags=flags))
    return steps


def convert(n,group):
    """Dimensionless energy ratios on a common vacuum, after all Ritz solves."""
    check(set(group)==set(SECTORS))
    series = []
    for i in range(DEPTH):
        steps = {k:group[k][i] for k in SECTORS}
        check(all(r["depth"]==i+1 and r["cut"]==steps["S"]["cut"] for r in steps.values()))
        roots = {k:e["roots"] for k,e in steps.items()}
        flags = [k+"_"+v for k in SECTORS for v in steps[k]["flags"]]
        ground = roots["S"][0]["energy"]
        s = roots["S"][1]["energy"]-ground if len(roots["S"])>=2 else None
        j = roots["J"][0]["energy"]-ground
        t = roots["T"][0]["energy"]-ground
        valid = s is not None and s>0
        if not valid:
            flags.append("S_GAP")
        if j<=0:
            flags.append("J_SCALE")
        if t<=0:
            flags.append("T_SCALE")
        series.append(dict(n=n,depth=i+1,cut=steps["S"]["cut"],vacuum=ground,s=s,j=j,t=t,
                           DeltaS_J=2*s/j if j>0 and valid else None,
                           DeltaS_T=3*s/t if t>0 and valid else None,
                           ratio=2*t/(3*j) if j>0 and t>0 else None,flags=flags))
    return series


def study(raw):
    check(sorted(r["sector"] for r in raw)==sorted(SECTORS))
    n, = {r["n"] for r in raw}
    lib, = {r["library"] for r in raw}
    leg, = {r["leg"] for r in raw}
    check(len(lib)==64 and all(c in "abcdef0123456789" for c in lib))
    check(type(leg) is int and leg in (0,1) and np.finfo(np.longdouble).nmant>=63)
    rows = []
    for threshold in CUTS:
        levels_by_channel = {r["sector"]:levels(r,threshold) for r in raw}
        rows.append(dict(cut=threshold,channels=levels_by_channel,
                         estimates=convert(n,levels_by_channel)))
    return rows
