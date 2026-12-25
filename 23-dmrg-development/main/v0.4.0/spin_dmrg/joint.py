"""L=0 constraints inside a Spin(5)-singlet two-orbital search at M=0.

Use the full physical Gram K=V.T L² V=(L+ V).T (L+ V), with V the current
isometric embedding. The orbital boundary hop changes the prefix occupation
by one. Thus K has only equal and adjacent occupation blocks. Eliminate
inwards from both ends, solve the central compatibility condition and
orthonormalize the recovered vectors in the original metric.
"""
from collections import Counter
from time import monotonic

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from .action import paths
from .davidson import solve


def complete_frames(N, cap, counts):
    """Untruncated small-system control, including sectors of zero amplitude."""
    from .environment import partner
    left,right = counts
    frames = {}
    for k in range(N-1,1,-1):
        sizes = {q:m for q,m in right[k].items() if partner(q,N) in left[k]}
        frames[k] = identity(sizes,cap)
    return frames


def identity(sizes,cap):
    need = sum(sizes.values())
    if need>cap:
        raise ValueError(f"complete frames need {need} copies, cap={cap}")
    return {q:np.eye(m) for q,m in sizes.items()}


def gram_blocks(angular,k,L,R,plan):
    """Build the lower occupation blocks directly from the reduced paths."""
    if angular.g is not None or angular.penalty!=1.:
        raise ValueError("expected the pure L² operator")
    widths = Counter()
    starts,slots = {},{}
    for q,(a,b) in plan.sizes.items():
        n = q[0]
        first = starts.setdefault(n,plan._offset[q])
        lo = widths[n]
        if plan._offset[q]!=first+lo:
            raise ValueError("occupation layers must be contiguous")
        slots[q] = slice(lo,lo+a*b)
        widths[n] += a*b
    if not widths[2*k]:
        raise ArithmeticError("missing central occupation layer")
    # Bound dense panels before allocating them. The maximum workspace
    # estimate includes QR, the Schur eigenvectors and reconstruction.
    panel = sum(w*(w+widths[n+1]) for n,w in widths.items())
    bound = 8*(panel + 6*max(widths.values())**2 + 3*plan.size*widths[2*k])
    if bound>2<<30:
        raise MemoryError(f"joint dense workspace estimate {bound} exceeds 2 GiB")
    diag = {n:angular.shift*np.eye(w) for n,w in widths.items()}
    lower = {n:np.zeros((w,widths[n-1])) for n,w in widths.items() if widths[n-1]}
    for q,p,l,r in paths(angular,k,L,R,plan.sizes):
        n,m = q[0],p[0]
        if n<m:
            continue
        if n-m>1:
            raise ArithmeticError("nonadjacent orbital ladder Gram")
        a,b = plan.sizes[q]
        c,d = plan.sizes[p]
        if l is None:
            l = np.eye(a)[None]
        if r is None:
            r = np.eye(b)[None]
        target = diag[n] if n==m else lower[n]
        target[slots[q],slots[p]] += np.einsum("iab,icd->acbd",l,r).reshape(a*b,c*d)
    return diag,lower,starts,bound


def nullspace(diag,lower,starts,center):
    """Destructive block Schur solve. Every off-centre pivot must be positive.

    A nonzero kernel vector with central layer zero contradicts injectivity of
    the intra-segment raising (lowering) maps below (above) half filling.
    Each pivot is therefore positive definite, including after elimination.
    """
    layers = sorted(diag)
    order = [n for n in layers if n<center]+[n for n in reversed(layers) if n>center]
    maps = {}
    for n in order:
        m = n+1 if n<center else n-1
        chol = cho_factor(diag[n])
        if m not in diag:
            continue
        edge = lower.pop(max(n,m))
        coupling = edge.T if n<m else edge
        transfer = -cho_solve(chol,coupling)
        diag[m] += coupling.T@transfer
        maps[n] = m,transfer
    s,u = np.linalg.eigh(diag[center])
    eps = 5e-11
    if s[0]<-eps or not np.isfinite(s).all():
        raise ArithmeticError(f"indefinite central Schur block {s[0]}")
    rank = int(np.count_nonzero(s<=eps))
    if rank<2:
        raise ArithmeticError(f"joint space has {rank} roots, Schur spectrum starts {s[:4]}")
    rows = sum(len(a) for a in diag.values())
    v = np.zeros((rows,rank))
    def block(n):
        return v[starts[n]:starts[n]+len(diag[n])]
    block(center)[:] = u[:,:rank]
    for n in reversed(order):
        if n in maps:
            m,t = maps[n]
            block(n)[:] = t@block(m)
    z = np.linalg.qr(v,mode="reduced")[0]
    err = float(np.linalg.norm(z.T@z-np.eye(rank)))
    if err>1e-9:
        raise ArithmeticError("lost isometry in joint reconstruction")
    return z,dict(rank=rank,center=len(s),max_zero=float(max(abs(s[:rank]))),
                  next_eigenvalue=float(s[rank]) if rank<len(s) else None,
                  isometry=err,layers={str(n):len(diag[n]) for n in layers})


def basis(angular,k,factors,plan):
    start = monotonic()
    a,b,first,bound = gram_blocks(angular,k,*factors,plan)
    built = monotonic()
    z,stats = nullspace(a,b,first,2*k)
    stats.update(gram_seconds=built-start,kernel_seconds=monotonic()-built,
                 dense_bound_bytes=bound)
    return z,stats


def constrained(plan,diag,guess,z,shift,tol,space):
    """Physical H only. Use the rotated diagonal as a Davidson preconditioner."""
    d = (z*z).T@diag + shift
    def apply(v):
        return z.T@plan.apply(z@v)+shift*v
    values,rows,info = solve(apply,d,None if guess is None else guess@z,tol=tol,space=space)
    return values,rows@z.T,info
