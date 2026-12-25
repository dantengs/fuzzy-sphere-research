"""Real Spin(5) orbital Clebsch-Gordan maps in the fsdmrg.spin5 convention.

The canonical gauge extends tests/spin5_intertwine: follow the Spin(4)
branches by lowering X,Y and use positive SU(2) ladders inside each branch.
Only one parent multiplet and a 0..4-particle orbital enter these operations.
"""
from fractions import Fraction
from functools import lru_cache
from math import sqrt, comb

import numpy as np
from scipy.linalg import qr
from scipy.sparse import csr_matrix, eye, kron

from fsdmrg import ed, spin5


def dim(lam):
    a,b = lam
    if not a >= b >= 0:
        raise ValueError("expected dominant Sp(4) weight")
    return (a-b+1)*(b+1)*(a+2)*(a+b+3)//6


def channels(lam,n):
    """Map output weight to multiplicity, including the n=2 local singlet."""
    a,b = lam
    if n in (0,4):
        return {lam:1}
    if n in (1,3):
        other = ((a+1,b),(a-1,b),(a,b+1),(a,b-1))
    elif n == 2:
        other = ((a+1,b+1),(a+1,b-1),(a-1,b+1),(a-1,b-1))
    else:
        raise ValueError("expected occupation 0..4")
    out = {q:1 for q in other if q[0]>=q[1]>=0}
    if n == 2:
        out[lam] = 1 + int(a>b)
    return out


@lru_cache(None)
def local(n):
    """Weights and two negative simple roots in ascending local bit order."""
    bits = np.array([s for s in range(16) if bin(s).count('1') == n])
    w,f = spin5._representation("G",1)
    weights = ((bits[:,None] >> np.arange(4)) & 1) @ w
    ops = np.zeros((2,len(bits),len(bits)))
    for op,root in zip(ops,f):
        for i,j in zip(*np.nonzero(root)):
            t,z,ok = ed._annihilate(bits,root[i,j],int(j))
            t,z,free = ed._create(t,z,int(i))
            ix = np.flatnonzero(ok & free)
            op[np.searchsorted(bits,t[ix]),ix] += z[ix]
    return weights,ops


@lru_cache(None)
def _layout(lam):
    """Indices in (2s_A,2s_B,number of A and B lowerings) order."""
    a,b = lam
    labels = [(a-i-j,b-i+j,u,v) for i in range(b+1) for j in range(a-b+1)
              for u in range(a-i-j+1) for v in range(b-i+j+1)]
    if lam == (1,0):
        labels = [labels[i] for i in (0,2,1,3)]
    return labels


@lru_cache(None)
def theta(lam):
    """Product of pi_y rotations on columns. Singlet = theta.T/sqrt(dim)."""
    d = dim(lam)
    rot = np.zeros((d,d))
    labels = _layout(lam)
    idx = {q:i for i,q in enumerate(labels)}
    for i,(x,y,u,v) in enumerate(labels):
        rot[idx[x,y,x-u,y-v],i] = (-1)**(u+v)
    return rot


def _product(lam,n):
    p,f = irreps(lam)
    q,g = local(n)
    weights = (p[:,None,:]+q[None,:,:]).reshape(-1,2)
    x,b = [kron(csr_matrix(u),eye(len(q)),format='csr') +
           kron(eye(len(p)),csr_matrix(v),format='csr') for u,v in zip(f,g)]
    y = b@x-x@b
    a = (y@x-x@y)*.5
    return weights,(x,b,y,a)


def _highest(out,weights,ops,exclude=None):
    """A single allowed channel after removing the optional scalar copy."""
    ix = np.flatnonzero((weights == out).all(axis=1))
    if not len(ix):
        raise ArithmeticError("empty target weight")
    rows = [f[ix,:].T.toarray() for f in ops[:2]]
    if exclude is not None:
        rows.append(exclude[None,ix])
    m = np.vstack(rows)
    m = m[np.any(m,axis=1)]
    if len(ix) == 1:
        v = np.ones(1)
    else:
        u,r,_ = qr(m.T, mode="full", pivoting=True)
        if len(r.diagonal())<len(ix)-1 or np.min(abs(r.diagonal()[:len(ix)-1])) < 1e-10:
            raise ArithmeticError("lost highest-weight constraints")
        v = u[:,-1]
        if v[np.flatnonzero(abs(v)>1e-10)[0]] < 0:
            v = -v
    if np.linalg.norm(m@v)>1e-10:
        raise ArithmeticError("not highest weight")
    top = np.zeros(len(weights))
    top[ix] = v
    return top


def _descend(lam,top,ops):
    x,b,y,a = ops
    labels = _layout(lam)
    k = {q:i for i,q in enumerate(labels)}
    basis = np.empty((len(top),len(labels)),order="F")
    seen = {}
    # For the defining representation B+ follows A+ before A-.
    for i,(p,q,u,v) in enumerate(labels):
        key = p-2*u,q-2*v
        if i==0:
            z = top
        elif v:
            z = b @ basis[:,k[p,q,u,v-1]] / sqrt(v*(q-v+1))
        elif u:
            z = a @ basis[:,k[p,q,u-1,0]] / sqrt(u*(p-u+1))
        else:
            if p-q < lam[0]-lam[1]:
                z = x @ basis[:,k[p+1,q-1,0,0]]
            else:
                z = y @ basis[:,k[p+1,q+1,0,0]]
            # Already generated higher Spin(4) branches at this weight.
            for j in seen.get(key,()):
                z -= (basis[:,j] @ z)*basis[:,j]
            length = np.linalg.norm(z)
            if not length>1e-10:
                raise ArithmeticError("missing Spin(4) branch")
            z /= length
        basis[:,i] = z
        seen.setdefault(key,[]).append(i)
    return basis


@lru_cache(None)
def irreps(lam):
    """Weights and negative simple roots F[2,d,d] in the Spin(4) basis.

    R[p,q], S[p,q] are the squared highest-to-highest matrix elements
    of X and Y=[B,X], from (p,q) to (p-1,q+1) and (p-1,q-1). Evaluating
    [X†,X]=H_A-H_B and [Y†,Y]=H_A+H_B on each branch top fixes both.
    Exact rational recurrence avoids repeatedly lowering roundoff across
    different irreps. The other transitions follow by pi rotation.
    """
    d = dim(lam)
    labels = _layout(lam)
    w = np.array([(p-2*u,q-2*v) for p,q,u,v in labels])
    k = {t:i for i,t in enumerate(labels)}
    r,s = {},{}
    ops = np.zeros((2,d,d))
    x,b = ops
    for i,(p,q,u,v) in enumerate(labels):
        if not u and not v:
            a = r.get((p+1,q-1),Fraction(0))
            h = s.get((p+1,q+1),0)
            r[p,q] = p-q+a+h*Fraction(p-q,(p+1)*(q+1))
            s[p,q] = p+q+h*(1-Fraction(1,(p+1)*(q+1)))-r[p,q]/(q+1)-Fraction(a,p+1)
        if v<q:
            b[k[p,q,u,v+1],i] = sqrt((q-v)*(v+1))
        if u<p and r[p,q]:
            x[k[p-1,q+1,u,v],i] = sqrt(r[p,q]*(p-u)*(q-v+1)/(p*(q+1)))
        if u<p and v and s[p,q]:
            x[k[p-1,q-1,u,v-1],i] = -sqrt(s[p,q]*(p-u)*v/(p*q))
    t = theta(lam)
    x -= t@x.T@t.T
    return w,ops


@lru_cache(64)
def fuse(lam,n):
    """Map output weight to ordered real CG maps [parent, orbital, output].

    n=2 puts the scalar orbital first when output equals parent. Read only.
    """
    d = dim(lam)
    if n in (0,4):
        return {lam:[np.eye(d)[:,None,:]]}
    weights,ops = _product(lam,n)
    result = {}
    for out,count in channels(lam,n).items():
        maps = result[out] = []
        if n == 2 and out == lam:
            scalar = np.array([0.,1.,0.,0.,1.,0.])/sqrt(2)
            maps.append(np.eye(d)[:,None,:]*scalar[None,:,None])
        if count>len(maps):
            skip = maps[0][:,:,0].ravel() if maps else None
            u = _descend(out,_highest(out,weights,ops,skip),ops)
            maps.append(u.reshape(d,comb(4,n),dim(out)))
    return result


@lru_cache(None)
def recouple(lam,n,out):
    """Left to right singlet center transformation [right copy, left copy].

    The physical order is always left, site, right. Right maps use (right,
    site) tensor indices with no permutation of the underlying Fock modes.
    """
    left = fuse(lam,n)[out]
    right = fuse(out,n)[lam]
    # Inner product of the two normalized physical singlet tensors.
    a = [(v @ theta(out).T).ravel() for v in left]
    b = [(v @ theta(lam)).transpose(2,1,0).ravel() for v in right]
    mat = np.array(b) @ np.array(a).T / sqrt(dim(lam)*dim(out))
    if not np.max(abs(mat.T@mat-np.eye(len(left))))<1e-10:
        raise ArithmeticError(f"singlet recoupling failed {lam},{n},{out}")
    return mat
