"""Directional renormalization of real highest-weight operator blocks.

Only the orbital CG maps and generators see magnetic components. Bond
coefficients are degeneracies, one copy per Spin(5) multiplet. A right block
uses physical suffix charges, with the newly attached orbital on its left.
"""
from collections import defaultdict
from functools import lru_cache
import numpy as np

from fsdmrg import spin5
from .fusion import channels, fuse, irreps, dim
from .channels import I, H, orbit, site_matrix

VAC = (0,0,0,0)


def partner(q,N):
    return (2*N-q[0],q[1],q[2],-q[3])


def layout(dims,site,N,wanted=None):
    """Coupling paths in deterministic order. No half-Fock columns."""
    z = 2*site+1-N
    paths = defaultdict(dict)
    size = defaultdict(int)
    for p,m in sorted(dims.items()):
        for n in range(5):
            for lam,count in channels(p[1:3],n).items():
                q = (p[0]+n,*lam,p[-1]+n*z)
                if wanted is not None and q not in wanted:
                    continue
                for h in range(count):
                    paths[q][p,n,h] = slice(size[q],size[q]+m)
                    size[q] += m
    return dict(paths),dict(size)


@lru_cache(None)
def components(kind,a,b):
    if kind==2:
        return (0,) if a==b else ()
    w,_ = spin5._representation("G",kind)
    return tuple(i for i,(x,y) in enumerate(w) if (x,y)==(a[0]-b[0],a[1]-b[1]))


@lru_cache(None)
def parents(lam,i):
    """Express a basis vector as a sum of simple lowerings of higher weights."""
    w,f = irreps(lam)
    ids = np.flatnonzero(np.all(w==w[i],axis=1))
    r,j = np.nonzero(np.any(f[:,ids,:]!=0,axis=1))
    a = f[r,:,j][:,ids].T
    v = np.linalg.lstsq(a,(ids==i).astype(float),rcond=1e-13)[0]
    if np.max(abs(a@v-(ids==i)))>1e-10:
        raise ArithmeticError("incomplete lowering span")
    return [(int(t),int(k),float(c)) for t,k,c in zip(r,j,v) if abs(c)>1e-13]


@lru_cache(200000)
def descend(kind,a,b,i,j):
    """Map highest matrix elements to <a,i|T|b,j> by commuting E and F."""
    idx = components(kind,a,b)
    if kind==2:
        return np.array([[float(i==j)]])
    w,f = spin5._representation("G",kind)
    if not i and not j:
        return np.eye(len(w))[:,idx]
    result = np.zeros((len(w),len(idx)))
    if i:
        # <u| E T |v> = <u|T E|v> + <u|[E,T]|v>
        fb = irreps(b)[1]
        for t,u,c in parents(a,i):
            result += c*(f[t] @ descend(kind,a,b,u,j))
            for v in np.flatnonzero(fb[t,j]):
                result += (c*fb[t,j,v])*descend(kind,a,b,u,int(v))
    else:
        # Highest output bra annihilates F.
        for t,v,c in parents(b,j):
            result -= c*(f[t].T @ descend(kind,a,b,0,v))
    return result


@lru_cache(None)
def top(a,n,A,h):
    c = fuse(a,n)[A][h][:,:,0]
    return tuple((int(i),orbit(n)[j],c[i,j]) for i,j in zip(*np.nonzero(abs(c)>1e-13)))


@lru_cache(3500)
def recoupling(bra,ket,kind):
    a,n,A,h = bra
    b,m,B,l = ket
    size = {2:1,1:4,-1:4,0:16}[kind]
    data = defaultdict(lambda:np.zeros((size,len(components(kind,a,b)))))
    for i,u,c in top(*bra):
        for j,v,d in top(*ket):
            data[u,v] += (c*d)*descend(kind,a,b,i,j)
    return dict(data)


def transfers(model,site,rev):
    by_old = defaultdict(list)
    names = defaultdict(set)
    for (new,old),paths in model.edges(site,rev).items():
        by_old[old].append((new,paths))
        for dst,_ in paths:
            names[new].add(dst)
    return by_old,{t:tuple(sorted(v)) for t,v in names.items()}


@lru_cache(None)
def slots(names,a,b):
    return {(field,j):i for i,(field,j) in enumerate(
        (field,j) for field in names for j in components(field[0],a,b))}


def transform(edges,bra,ket,sign,old,new):
    """Small recoupling matrix independent of both multiplicity dimensions."""
    a,b = bra[0],ket[0]
    mat = np.zeros((len(new),len(old)))
    for (dst,src),terms in edges.items():
        cs = components(src[0],a,b)
        if not cs or (src,cs[0]) not in old:
            continue
        u = old[src,cs[0]]
        data = recoupling(bra,ket,src[0])
        for (j,i),entries in terms.items():
            row = new.get((dst,j))
            if row is None:
                continue
            for value,word in entries:
                m = site_matrix(word)
                for y,x in nonzero(word):
                    if (y,x) in data:
                        mat[row,u:u+len(cs)] += (sign*value*m[y,x])*data[y,x][i]
    mat[abs(mat)<1e-14] = 0
    return mat if mat.any() else None


@lru_cache(None)
def nonzero(word):
    return tuple(zip(*np.nonzero(site_matrix(word))))


def delta(q,p):
    return q[0]-p[0],q[3]-p[3]


class Block:
    local_for = None  # (cut, right) marks a partial block for action.paths only

    def __init__(self,dims=None,names=None,mat=None):
        self.dims = {VAC:1} if dims is None else dims
        self.names = {(0,0):(I,)} if names is None else names
        self.mat = {(VAC,VAC):np.ones((1,1,1))} if mat is None else mat

    def project(self,frames):
        if self.local_for is not None:
            raise ValueError("cannot project an incomplete local block")
        dims = {q:v.shape[1] for q,v in frames.items()}
        data = {}
        for (q,p),m in self.mat.items():
            if q in frames and p in frames:
                l,r = frames[q],frames[p]
                data[q,p] = l.T @ (m @ r) if r.shape[1]*m.shape[1]<l.shape[1]*m.shape[2] else (l.T @ m) @ r
        return Block(dims,self.names,data)

    def grow(self,model,site,rev,paths,dims):
        if self.local_for is not None:
            raise ValueError("cannot extend an incomplete local block")
        links,names = transfers(model,site,rev)
        out = {}
        ways = defaultdict(lambda:defaultdict(list))
        for q,choices in paths.items():
            for (p,n,i),sl in choices.items():
                ways[p][n].append((q,sl,(p[1:3],n,q[1:3],i)))
        cache = {}
        z = 2*site+1-model.N
        for (a,b),M in self.mat.items():
            if a not in ways or b not in ways:
                continue
            e = delta(a,b)
            old = slots(self.names[e],a[1:3],b[1:3])
            flat = M.reshape(len(M),-1)
            for d,edges in links[e]:
                dn = d[0]-e[0]
                if d[1]-e[1]!=dn*z:
                    continue
                for m,tails in ways[b].items():
                    sign = (-1)**((m*e[0] if rev else b[0]*dn)%2)
                    for q,sy,bra in ways[a].get(m+dn,()):
                        for p,sx,ket in tails:
                            k = (d,e,bra,ket,sign)
                            if k not in cache:
                                new = slots(names[d],q[1:3],p[1:3])
                                cache[k] = transform(edges,bra,ket,sign,old,new) if new else None
                            coeff = cache[k]
                            if coeff is None:
                                continue
                            if (q,p) not in out:
                                out[q,p] = np.zeros((len(coeff),dims[q],dims[p]))
                            out[q,p][:,sy,sx] = (coeff@flat).reshape(-1,*M.shape[1:])
        return Block(dims,names,out)
