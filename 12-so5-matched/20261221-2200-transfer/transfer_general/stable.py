"""Amended final reductions only. The e1 vacuum identity and kernels are unchanged."""
import json
from math import fsum, sqrt
import numpy as np
from lattice import load_state, identity, advance_physical, Transfer, MID, CUTS, DT, TOL

BLOCK = 32768


def blocks(length):
    for start in range(0,length,BLOCK):
        yield slice(start,start+BLOCK)


def total(products):
    """Accumulate matching real and imaginary components with math.fsum."""
    partial = np.asarray(products)
    values = [complex(fsum(p.real),fsum(p.imag)) for p in partial.reshape(len(partial),-1).T]
    return np.asarray(values).reshape(partial.shape[1:])


def inner(x,y):
    return total([np.vdot(x[s],y[s]) for s in blocks(len(x))]).item()


def gram(columns,w):
    one = np.array([inner(w,x) for x in columns])
    raw, residual = [], []
    for s in blocks(len(w)):
        u = np.stack([x[s] for x in columns])
        raw.append(u.conj() @ u.T)
        u -= one[:,None]*w[s]
        residual.append(u.conj() @ u.T)
    return one,total(raw),total(residual)


def original_reduction(columns,old_w,ratio):
    # Shadow calculation at j=7 only. Use the same evolved arms, adjusted
    # for the former normalization by linearity. This is NOT a replay of
    # roundoff inside the old propagation. No shadow value feeds the result.
    a = np.array([np.vdot(old_w,x*ratio) for x in columns])
    b = np.zeros((len(columns),len(columns)),complex)
    c = np.zeros_like(b)
    for s in blocks(len(old_w)):
        u = np.stack([x[s] for x in columns])*ratio
        b += u.conj() @ u.T
        u -= a[:,None]*old_w[s]
        c += u.conj() @ u.T
    return float(np.max(abs(c-b+np.outer(a.conj(),a))))


def one_cut(n,threads,folder,j,diagnostic):
    if j not in CUTS:
        raise ValueError("unregistered cut")
    spec = identity(n)
    w = load_state(folder,spec,MID)
    norm = sqrt(inner(w,w).real)
    if not (np.isfinite(norm) and norm>0):
        raise ArithmeticError("invalid midpoint norm")
    if j==7:
        old_norm = np.linalg.norm(w)
        old_w = w/old_norm
    w /= norm
    v = w
    if j:
        v = load_state(folder,spec,MID-j)
        v /= norm
    balanced = Transfer(n,0,DT,threads)
    columns = []
    for k in range(0,n,2):
        ket = balanced.apply(v,"P",k)
        columns.append(advance_physical(balanced,ket,j))
    del ket
    one,two,conn = gram(columns,w)
    err = np.max(abs(conn-two+np.outer(one.conj(),one)))
    psd = np.linalg.eigvalsh(conn).min() >= -1.e-10
    report = dict(j=j,finite=bool(np.isfinite(err)),psd=bool(psd),
                  identity=bool(err<=1.e-10),error=float(err))
    if j==7:
        report["legacy_shadow_error"] = original_reduction(columns,old_w,norm/old_norm)
        del old_w
    with diagnostic.open("x") as f:
        json.dump(report,f,allow_nan=False)
    if not (err <= 1.e-10 and psd):
        raise ArithmeticError("inconsistent Gram factors")
    row = dict(one=one,late=one.conj(),two=two,conn=conn,proj_error=err)
    if j==0:
        hv = balanced.apply(w,"density")
        hv -= columns[0]
        e = inner(w,hv)
        if not abs(e.imag) <= TOL:
            raise ArithmeticError("nonreal expectation of Hermitian operator")
        row["energy"] = e.real
        del hv
    del columns
    current = Transfer(n,1,DT,threads)
    norms = []
    for m in (-1,0,1):
        ket = balanced.apply(v,"Q",m)
        advance_physical(current,ket,j)
        norms.append(inner(ket,ket).real)
        del ket
    row.update(jm=np.asarray(norms),j=np.mean(norms))
    if not all(np.isfinite(a).all() for a in row.values()):
        raise ArithmeticError("nonfinite midpoint output")
    return row
