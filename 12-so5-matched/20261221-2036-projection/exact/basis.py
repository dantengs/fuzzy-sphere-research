"""Independent fixed-charge Fock reference. No MC code or published spectrum."""
import itertools as it
from math import sqrt
from functools import lru_cache
import numpy as np
from scipy import sparse


def bit(n, j, f):
    return 2*n*(f//2) + 2*j + f%2


def sector(n, up, down, mz=None):
    def halves(npart):
        return np.array([sum(1 << i for i in p) for p in it.combinations(range(2*n),npart)],dtype=np.int64)
    a,b=halves(up),halves(down)
    z=(a[:,None] | (b[None,:] << (2*n))).ravel()
    val=sum((z >> bit(n,j,f))&1 for j in range(n) for f in (0,2))
    keep=val==n
    if mz is not None:
        orbital=sum((2*j+1-n)*((z >> bit(n,j,f))&1) for j in range(n) for f in range(4))
        keep &= orbital==2*mz
    return z[keep],np.flatnonzero(keep),len(z)


@lru_cache(None)
def parity(n):
    x=np.arange(1 << (2*n),dtype=np.int64)
    result=np.ones_like(x,dtype=np.int8)
    for b in range(2*n):
        result *= 1-2*((x>>b)&1)
    return result


def transitions(n, src, terms, create_last):
    """terms: (coefficient, annihilated index, second annihilation or creation)."""
    p=parity(n)
    mask=(1<<(2*n))-1
    rr=[]; cc=[]; vv=[]
    for value,i,j in terms:
        if value==0: continue
        occupied=((src>>i)&1)!=0
        x=src^(1<<i)
        dest_empty=((x>>j)&1)==0
        c=np.flatnonzero(occupied & (dest_empty if create_last else ~dest_empty))
        if not len(c): continue
        signs=(src[c]&((1<<i)-1)) ^ (x[c]&((1<<j)-1))
        rr.append(x[c]^(1<<j));cc.append(c)
        vv.append(value*p[signs&mask]*p[signs>>(2*n)])
    if not rr:
        return np.empty(0,dtype=np.int64), np.empty(0,dtype=np.int64), np.empty(0)
    return tuple(map(np.concatenate,(rr,cc,vv)))


def mapping(n,src,terms,dst=None,*,one=True):
    z,col,v=transitions(n,src,terms,one)
    if dst is None:
        rows,row=np.unique(z,return_inverse=True)
        size=len(rows)
    else:
        sort=np.argsort(dst)
        row=sort[np.searchsorted(dst[sort],z)]
        if not np.array_equal(dst[row],z): raise ValueError("operator leaves sector")
        size=len(dst)
    return sparse.csr_matrix((v,(row,col)),shape=(size,len(src)))


def pair_coefficients(n,k):
    """Highest weight from annihilation by L+, all other m's by exact lowering."""
    ell=n-1-k
    t=n-1+ell
    v=np.zeros((n,n))
    v[t-n+1,n-1]=1
    def rp(j):
        return sqrt((j+1)*(n-1-j))
    for j in range(t-n+2,n):
        v[j,t-j]=-v[j-1,t-j+1]*rp(j-1)/rp(t-j)
    v/=np.linalg.norm(v)
    lower=np.diag([rp(j) for j in range(n-1)],1)
    for m in range(ell,-ell-1,-1):
        if abs(np.linalg.norm(v)-1)>1e-10 or np.max(abs(v-v.T))>1e-10:
            raise ValueError("invalid angular momentum coefficient")
        yield [(int(a),int(b),v[a,b]) for a,b in zip(*np.nonzero(v))]
        if m>-ell:
            v=(lower@v+v@lower.T)/sqrt((ell+m)*(ell-m+1))


def contact(n,src,ks=(0,2,4)):
    den=sparse.csr_matrix((len(src),len(src)))
    ops=[]
    for k in ks:
        op=sparse.csr_matrix(den.shape)
        for weights in pair_coefficients(n,k):
            def terms(f,h):
                return [(w,bit(n,a,f),bit(n,b,h)) for a,b,w in weights]
            if k==0:
                for f,h in it.combinations(range(4),2):
                    a=mapping(n,src,terms(f,h),one=False)
                    den+=2*(a.T@a)
            p=mapping(n,src,terms(0,3)+terms(1,2),one=False)
            op+=p.T@p
        ops.append(op)
    h=den-ops[0]
    if (h-h.T).nnz: raise RuntimeError("non-Hermitian H")
    return h,ops


def trial(n,src):
    z=sum(1<<bit(n,j,f) for j in range(n) for f in (0,3))
    v=np.asarray(src==z,float)
    if v.sum()!=1: raise RuntimeError("trial determinant")
    return v


def current(n,src,dst,m):
    """Spherical rank-one orbital moments times spin raising, valley identity."""
    s=(n-1)/2
    terms=[]
    for j in range(n):
        if not 0<=j+m<n: continue
        coeff=sqrt(3)/(s+1)
        if m==0: coeff*=j-s
        if m==1: coeff*=-sqrt((n-1-j)*(j+1)/2)
        if m==-1: coeff*=sqrt((n-j)*j/2)
        for f in (0,1):
            terms.append((coeff,bit(n,j,f+2),bit(n,j+m,f)))
    return mapping(n,src,terms,dst)


def quantum(n,src):
    """At M=0, L²=L- L+. Orthonormal sp(4) basis W times symmetric matrices."""
    terms=[(sqrt((n-1-j)*(j+1)),bit(n,j,f),bit(n,j+1,f))
           for j in range(n-1) for f in range(4)]
    L=mapping(n,src,terms)
    l2=L.T@L
    c2=sparse.csr_matrix(l2.shape)
    for i,j in it.combinations_with_replacement(range(4),2):
        terms=[]
        for a,b in sorted({(i,j),(j,i)}):
            w=(1 if a>1 else -1)/(1 if i==j else sqrt(2))
            terms += [(w,bit(n,o,b),bit(n,o,3-a)) for o in range(n)]
        gen=mapping(n,src,terms)
        c2+=(gen.T@gen)*.5
    return l2,c2


def particle_hole(n,src):
    """PH with internal symplectic rotation W; compare signs relative to vacuum."""
    ph=np.full_like(src,(1<<(4*n))-1)
    sign=np.ones(len(src))
    for index in reversed(range(4*n)):
        f=(index//(2*n))*2+index%2
        j=(index%(2*n))//2
        i=bit(n,j,3-f)
        occupied=(src>>index)&1
        below=(ph&((1<<i)-1))
        p=parity(n)
        sgn=p[below&((1<<(2*n))-1)]*p[below>>(2*n)]*(1 if f<2 else -1)
        sign*=np.where(occupied,sgn,1)
        ph ^= occupied << i
    order=np.argsort(src)
    idx=order[np.searchsorted(src[order],ph)]
    if not np.array_equal(src[idx],ph): raise ValueError("PH sector")
    return sparse.csr_matrix((sign,(idx,np.arange(len(src)))),shape=(len(src),)*2)
