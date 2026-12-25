"""One j=0 deterministic reduction audit on an existing projected state.

Only the scalar and identity errors and Boolean checks leave this process.
No transfer steps, current, energy, spectrum, or fit inputs are evaluated.
"""
from pathlib import Path
import json
import math
import sys
import time
import numpy as np
from lattice import identity, load_state, MID, DT
from discrete import Transfer

BLOCK = 32768
THRESHOLD = 1.e-10
Z = np.clongdouble
R = np.longdouble


def pieces(n):
    for i in range(0,n,BLOCK):
        yield slice(i,i+BLOCK)


def peak(a):
    return float(np.max(abs(a)))


def checked(c):
    return bool(np.isfinite(c).all() and np.linalg.eigvalsh(c).min()>=-THRESHOLD)


def prod(a,b):
    return np.outer(a.conj(),b)


def compensated(values):
    # Each partial sum remains complex128. fsum collects their components.
    p = np.asarray(values)
    return np.array([complex(math.fsum(column.real), math.fsum(column.imag))
                     for column in p.reshape((len(p),-1)).T]).reshape(p.shape[1:])


def legacy(x,w,a):
    two = np.zeros((len(x),len(x)),complex)
    conn = np.zeros_like(two)
    for sl in pieces(len(w)):
        u = np.stack([v[sl] for v in x])
        two += u.conj() @ u.T
        u -= a[:,None]*w[sl]
        conn += u.conj() @ u.T
    return two,conn


def reference(x,w,a):
    # Independent extended-precision Hermitian inner products computed
    # on the very same binary64 amplitudes. Never cast partial sums down.
    if np.finfo(R).nmant < 63:
        raise ArithmeticError("need extended reference precision")
    def hermitian(z):
        y = np.empty((len(z),len(z)),Z)
        for i in range(len(z)):
            for j in range(i,len(z)):
                v = np.vdot(z[i],z[j])
                y[i,j] = v
                y[j,i] = v.conjugate()
        return y
    raw, centered = [], []
    for sl in pieces(len(w)):
        u = np.stack([v[sl] for v in [w]+x]).astype(Z)
        raw.append(hermitian(u))
        u[1:] -= a.astype(Z)[:,None]*u[:1]
        centered.append(hermitian(u[1:]))
    g = np.sum(raw,axis=0,dtype=Z)
    c = np.sum(centered,axis=0,dtype=Z)
    return g[0,0].real,g[0,1:],g[1:,1:],c


def compensated_check(x,w,ratio):
    # Counterfactual normalization on these same four images by linearity.
    # No extra call to the operator or to the physical transfer.
    inner,raw,centered = [],[],[]
    for sl in pieces(len(w)):
        u = np.stack([v[sl] for v in x])*ratio
        y = w[sl]*ratio
        inner.append(np.array([np.vdot(y,z) for z in u]))
        raw.append(u.conj() @ u.T)
    a = compensated(inner)
    for sl in pieces(len(w)):
        u = np.stack([v[sl] for v in x])*ratio
        u -= a[:,None]*(w[sl]*ratio)
        centered.append(u.conj() @ u.T)
    b,c = compensated(raw),compensated(centered)
    return a,b,c


def run(source, file, threads):
    start = time.perf_counter()
    w = load_state(source,identity(8),MID)
    norm = np.linalg.norm(w)
    short = math.sqrt(math.fsum(float(np.vdot(w[s],w[s]).real) for s in pieces(len(w))))
    if not (np.isfinite(norm+short) and min(norm,short)>0):
        raise ArithmeticError("nonfinite input normalization")
    w /= norm
    balanced = Transfer(8,0,DT,threads)
    x = [balanced.apply(w,"P",k) for k in range(0,8,2)]
    applied = time.perf_counter()
    a = np.array([np.vdot(w,v) for v in x])
    b,c = legacy(x,w,a)
    old = c-b+prod(a,a)
    reduced = time.perf_counter()
    g,ref_a,ref_b,ref_c = reference(x,w,a)
    cross = time.perf_counter()
    ratio = norm/short
    sa,sb,sc = compensated_check(x,w,ratio)
    alt = sc-sb+prod(sa,sa)
    # In extended arithmetic
    # C(a) = B - a_ref^dag a - a^dag a_ref + g a^dag a.
    # Hence the following sum reproduces the original identity residual.
    aa = a.astype(Z)
    terms = dict(
        norm=(g-1)*prod(aa,aa),
        one=prod(aa-ref_a,aa)+prod(aa,aa-ref_a),
        raw=ref_b-b.astype(Z),
        centered=c.astype(Z)-ref_c,
        final_roundoff=old.astype(Z)-(c.astype(Z)-b.astype(Z)+prod(aa,aa)))
    closure = old.astype(Z)-sum(terms.values())
    # Independently recompute normalized high-precision products via
    # the same data's bilinearity. Only discrepancies are published.
    rr = R(ratio)*R(ratio)
    alt_a = sa.astype(Z)
    alt_c_ref = (ref_b-prod(ref_a,alt_a)-prod(alt_a,ref_a)+g*prod(alt_a,alt_a))*rr
    finite = all(np.isfinite(v).all() for v in (a,b,c,ref_a,ref_b,ref_c,sa,sb,sc,g))
    errors = dict(
        old_norm_squared_minus_one=float(g-1),
        old_one_vs_extended=peak(aa-ref_a),
        identity_original=peak(old), decomposition_closure=peak(closure),
        identity_without_norm_term=peak(old-terms["norm"]),
        identity_without_one_term=peak(old-terms["one"]),
        identity_without_both_long_terms=peak(old-terms["norm"]-terms["one"]),
        compensated_norm_squared_minus_one=float(g*rr-1),
        compensated_one_vs_extended=peak(alt_a-ref_a*rr),
        compensated_raw_vs_extended=peak(sb.astype(Z)-ref_b*rr),
        compensated_centered_vs_extended=peak(sc.astype(Z)-alt_c_ref),
        identity_compensated=peak(alt))
    costs = dict(source_and_operators_s=applied-start,original_reductions_s=reduced-applied,
                 independent_extended_s=cross-reduced,short_reductions_s=time.perf_counter()-cross)
    status = dict(finite=bool(finite), original_psd=checked(c), compensated_psd=checked(sc),
                  original_identity=bool(peak(old)<=THRESHOLD),
                  compensated_identity=bool(peak(alt)<=THRESHOLD))
    report = dict(errors=errors,contributions={k:peak(v) for k,v in terms.items()},
                  checks=status,costs=costs)
    with file.open("x") as f:
        json.dump(report,f,allow_nan=False,indent=2)


if __name__ == "__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
