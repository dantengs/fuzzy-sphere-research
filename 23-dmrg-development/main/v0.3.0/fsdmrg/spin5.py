"""Reduced real singlet action at a complete-orbital cut.

A side is indexed by the LEFT (n,a,b,2Lz), with physical highest components
(bits, U) in local Fock order. For G use Sp(4) orthogonal weight coordinates,
for K the doubled SU(2) spins. Only the setup sees the half Fock embeddings.
No magnetic or K expansion of a G vector is needed in the contraction.
"""
from collections import defaultdict
from functools import lru_cache
from math import gcd, sqrt

import numpy as np
from scipy.sparse import csr_matrix

from . import model


@lru_cache(None)
def _roots(group):
    # (weight, coroot, lowering operator in the defining representation).
    e = np.eye(16).reshape(4,4,4,4)
    b = ((0,2),(0,1),e[3,1])
    if group == "G":
        return (((1,-1),(1,-1),e[1,0]-e[2,3]),b)
    if group == "K":
        return (((2,0),(1,0),e[2,0]),b)
    raise ValueError(group)


@lru_cache(None)
def _gram(lam,group,u,v):
    # Shapovalov form of F_u|lam>, F_v|lam>. [E_i,F_j]=delta_ij H_i.
    if not u:
        return int(not v)
    i, rest = u[0], u[1:]
    roots = _roots(group)
    x,y = lam
    a,b = roots[i][1]
    total = 0
    for j in reversed(range(len(v))):
        if i == v[j]:
            total += (a*x+b*y)*_gram(lam,group,rest,v[:j]+v[j+1:])
        p,q = roots[v[j]][0]
        x,y = x-p,y-q
    return total


@lru_cache(None)
def _representation(group,kind):
    w = np.array([[1,0],[0,1],[-1,0],[0,-1]])
    f = [r[2] for r in _roots(group)]
    if kind==1:
        return w,f
    if kind==-1:
        return -w,[-a.T for a in f]
    ident = np.eye(4)
    return ((w[:,None]-w[None,:]).reshape(16,2),
            [np.kron(a,ident)-np.kron(ident,a.T) for a in f])


@lru_cache(None)
def _orthogonal(lam,group,words):
    # The small descendant Gram matrix is integral. Keep exact products
    # through orthogonalization, even at Weyl walls. No rank threshold.
    g = np.array([[int(_gram(lam,group,u,v)) for v in words] for u in words],object)
    if not np.array_equal(g,g.T):
        raise ArithmeticError("asymmetric weight form")
    basis = []
    for v in np.eye(len(words),dtype=object):
        for b,gb,d in basis:
            factor = v @ gb
            if factor:
                v = d*v-factor*b
                v //= gcd(*v)
        gv = g @ v
        norm = v @ gv
        if norm<0 or (norm==0 and np.any(gv)):
            raise ArithmeticError("indefinite descendant form")
        if norm:
            if any(gv @ b for b,_,_ in basis):
                raise ArithmeticError("nonorthogonal descendants")
            basis.append((v,gv,norm))
    return tuple((np.array(b,float),d) for b,_,d in basis)


@lru_cache(None)
def _metric(group,kind,lam,out):
    # Read only the highest output row. Move each input lowering through
    # the operator. The terms with F acting on the output bra vanish.
    # Conjugating the right by the common pi rotation pairs identical real
    # lowering words. Sum over a complete weight space through Gram^+.
    w, f = _representation(group,kind)
    idx = np.flatnonzero(np.all(w==np.subtract(out,lam),axis=1))
    if not len(idx):
        return (),None
    layers = defaultdict(list)

    def walk(word,mat,depth):
        layers[depth].append((word,mat))
        for i,t in enumerate(f):
            m = mat @ t
            if m.any():
                walk((i,)+word,m,(depth[0]+(i==0),depth[1]+(i==1)))
    walk((),np.eye(len(w))[idx],(0,0))
    kernel = np.zeros((len(idx),len(idx),len(w),len(w)))
    for depth,entries in layers.items():
        # Zero commutator is not zero descendant. Its overlap with the
        # other words enters Gram^+, in particular in the adjoint zero weight.
        maps = dict(entries)
        words = [()]
        for _ in range(sum(depth)):
            words = [word+(i,) for word in words for i in (0,1) if word.count(i)<depth[i]]
        stack = [maps.get(word,np.zeros_like(entries[0][1])) for word in words]
        for b,d in _orthogonal(lam,group,tuple(words)):
            t = np.tensordot(b,stack,axes=1)
            kernel += np.einsum("ab,cd->acbd",t,t)/d
    return tuple(idx),kernel


def _words(h,N):
    """Split normal-ordered monomials. Signed indices are one-based."""
    if h.one or h.const:
        raise ValueError("expected pure two-body physical Hamiltonian")
    halves = [[],[]]
    crosses = defaultdict(list)
    for (a,b,c,d),val in h.two.items():
        l,r = [],[]
        for i,sgn in ((a,1),(b,1),(c,-1),(d,-1)):
            if i<2*N:
                val *= (-1)**len(r)
                l.append(sgn*(i+1))
            else:
                # theta^dagger c_f theta, theta=(pi_y,pi_y).
                val *= -1 if i%4<2 else 1
                r.append(sgn*((i-2*N ^ 2)+1))
        if not l or not r:
            halves[int(bool(r))].append((tuple(l or r),val))
        else:
            dn = sum(1 if i>0 else -1 for i in l)
            dz = sum((1 if i>0 else -1)*(2*((abs(i)-1)//4)+1-N) for i in l)
            if abs(dn)>1:
                raise ValueError("pair transfer across ordered orbital cut")
            crosses[dn,dz].append((tuple(l),tuple(r),val))
    return halves,crosses


def _operators(dn,terms):
    # V[l,r,f,g] is the orbital and flavour coefficient table. On the
    # three-operator side form the exact tensor dual to the single operator.
    if dn:
        short = 0 if len(terms[0][0])==1 else 1
        op = terms[0][short][0]
        i = (abs(op)-1)//4
        kind = 1 if op>0 else -1
        one = [[((kind*(4*i+f+1),),1.)] for f in range(4)]
        three = [[] for _ in range(4)]
        for row in terms:
            single,other = row[short],row[1-short]
            if len(single)!=1 or (kind*single[0]-1)//4!=i:
                raise ValueError("unexpected charged channel")
            three[(abs(single[0])-1)%4].append((other,row[2]))
        return kind,np.eye(4)[None,None],([three,one] if short else [one,three])

    def label(x):
        a,b = x
        if not a>0>b:
            raise ValueError("neutral tensor")
        return ((a-1)//4,(-b-1)//4), 4*((a-1)%4)+((-b-1)%4)

    labels = [sorted({label(t[side])[0] for t in terms}) for side in range(2)]
    ops = [[ [((4*i+f+1,-4*j-g-1),1.)] for i,j in half
             for f in range(4) for g in range(4)] for half in labels]
    table = np.zeros((len(labels[0]),len(labels[1]),16,16))
    for a,b,v in terms:
        i,f = label(a)
        j,g = label(b)
        table[labels[0].index(i),labels[1].index(j),f,g] += v
    return 0,table,ops


@lru_cache(8192)
def _mask(word):
    # Compile ed._annihilate/_create parity and occupation tests.
    mask = want = flip = parity = sign = 0
    for op in reversed(word):
        bit = 1 << (abs(op)-1)
        required = (bit if op<0 else 0) ^ (flip & bit)
        if mask & bit and (want & bit)!=required:
            return 0,1,0,0,0
        mask |= bit
        want |= required
        parity ^= bit-1
        sign ^= bin(flip & (bit-1)).count("1") & 1
        flip ^= bit
    return mask,want,flip,parity,sign


def _compile(terms):
    words,values = zip(*terms)
    return np.array([_mask(w) for w in words],dtype=np.int64).T.copy(), np.array(values)


def _element(dst,src,op):
    """Sparse signed partial permutations, projected on highest components."""
    (mask,want,flip,parity,neg),v = op
    p,u = dst
    b,x = src
    i,j = np.nonzero((mask[:,None]&b)==want[:,None])
    end = b[j]^flip[i]
    k = np.searchsorted(p,end)
    take = k<len(p)
    take[take] = p[k[take]]==end[take]
    i,j,k = i[take],j[take],k[take]
    s = 1-2*((np.bitwise_count(b[j]&parity[i])^neg[i])&1)
    if len(mask)==1:
        return u[k].T @ ((s*v[i])[:,None]*x[j])
    a = csr_matrix((v[i]*s,(k,j)),shape=(len(p),len(b)))
    return u.T @ (a @ x) if x.shape[1]<=u.shape[1] else (a.T @ u).T @ x


def _factor(group,kind,table,lam,out,dim):
    idx,kernel = _metric(group,kind,lam,out)
    if not idx:
        return None
    t = np.einsum("ijab,xyab->ixjy",table,kernel,optimize=True)
    t = t.reshape(len(idx)*len(table),-1)*sqrt(dim(*out)/dim(*lam))
    if not t.any():
        return None
    u,s,v = np.linalg.svd(t,full_matrices=False)
    keep = s > s[0]*max(t.shape)*np.finfo(float).eps
    a,b = u[:,keep].T*s[keep,None],v[keep]
    if np.linalg.norm(a.T@b-t)>1e-13*np.linalg.norm(t):
        raise ArithmeticError("recoupling table rank loss")
    indices = [np.array([i*len(table[0,0])+j for i in range(n) for j in idx]) for n in table.shape[:2]]
    return indices,(a,b)


def reduced_paths(N,g,group,left,right,dim):
    """Yield (dst,src,L,R) for Y_dst += sum_i L_i X_src R_i^T.

    G reads only the Spin(5) highest weight. K uses both SU(2) highest
    weights. Forward and adjoint use the same real Hamiltonian.
    """
    local,terms = _words(model.hamiltonian(N,g),N)
    for side,ops in zip((left,right),local):
        op = _compile(ops)
        for q,h in side.items():
            m = _element(h,h,op)
            if np.max(abs(m-m.T))>1e-10:
                raise ArithmeticError("half-Hamiltonian not Hermitian")
            if m.any():
                yield (q,q,m[None],None) if side is left else (q,q,None,m[None])
    sectors = defaultdict(list)
    for q in left:
        sectors[q[0],q[3]].append(q)
    for (dn,dz),words in sorted(terms.items()):
        if dn<0 or (dn==0 and dz<0):
            continue
        kind,table,ops = _operators(dn,words)
        code = [[_compile(t) for t in part] for part in ops]
        cache = {}
        for src in left:
            n,a,b,z = src
            for dst in sectors.get((n+dn,z+dz),()):
                if not dn and not dz and dst<src:
                    continue
                key = (a,b),dst[1:3]
                if key not in cache:
                    cache[key] = _factor(group,kind,table,*key,dim)
                if cache[key] is None:
                    continue
                indices,trans = cache[key]
                mats = []
                for side,of,ii,t in zip((left,right),code,indices,trans):
                    p = np.stack([_element(side[dst],side[src],of[i]) for i in ii])
                    mats.append((t @ p.reshape(len(p),-1)).reshape(-1,*p.shape[1:]))
                # Right fermions pass the input left particle number.
                if dn and n%2:
                    mats[0] *= -1
                yield dst,src,*mats
                if dst!=src:
                    yield src,dst,*(m.transpose(0,2,1) for m in mats)
