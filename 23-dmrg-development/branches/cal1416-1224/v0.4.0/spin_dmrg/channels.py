"""Exact normal-ordered prefix/suffix automata, in the v0.3 model orbital order.

A prefix with three operators is stored as the weighted complement of its
remaining single. Two operators straddling the cut on each side are neutral
by Lz conservation. All signs except Jordan-Wigner parities are compiled here.
"""
from collections import defaultdict
from functools import lru_cache
from math import sqrt

import numpy as np

from fsdmrg import model, spin5

# name, orbital indices and component. I and H are one-component scalars.
I, H = (2, -1), (2, -2)


def split(word, k):
    a, b, s = [], [], 1
    for t in word:
        if abs(t) <= 4*k:
            if len(b)%2:
                s = -s
            a.append(t)
        else:
            b.append(t)
    return tuple(a), tuple(b), s


def field(a,b):
    if not a:
        return I,0
    if len(a)==4:
        return H,0
    if len(a)==2:
        i,j = a
        if not i>0>j:
            raise ValueError("unexpected two-particle transfer")
        return (0,(i-1)//4,(-j-1)//4),4*((i-1)%4)+(-j-1)%4
    t = a[0] if len(a)==1 else -b[0]
    return ((1 if t>0 else -1),(abs(t)-1)//4), (abs(t)-1)%4


def difference(name,N):
    kind, i = name[:2]
    if kind==2:
        return 0,0
    if not kind:
        return 0,2*(i-name[2])
    return kind,kind*(2*i+1-N)


@lru_cache(None)
def orbit(n):
    return tuple(s for s in range(16) if bin(s).count('1')==n)


@lru_cache(None)
def site_matrix(word):
    mask,want,flip,p,sgn = spin5._mask(word)
    a = np.zeros((16,16))
    for i in range(16):
        if i & mask == want:
            a[i^flip,i] = (-1)**(sgn+bin(i&p).count("1"))
    return a


def terms(N,g,penalty):
    # A separate L² automaton supplies the full physical ladder Gram at M=0.
    if g is None:
        if penalty!=1.:
            raise ValueError("pure angular operator requires unit coefficient")
        op = model.l_squared(N)
    else:
        op = model.hamiltonian(N,g)
    if g is not None and penalty:
        op = op + model.l_squared(N).scaled(penalty)
    # The one-body piece of L² is j(j+1) per fermion. Factor it out
    # of all Ritz iterations at fixed particle number.
    unit = penalty*(N*N-1)/4
    if any(i!=j for i,j in op.one) or any(abs(op.one.get((i,i),0)-unit)>1e-10 for i in range(4*N)):
        raise ValueError("nonconstant one-body contribution")
    return [((a+1,b+1,-c-1,-d-1),v) for (a,b,c,d),v in op.pruned().two.items()], 2*N*unit+op.const


def graph(N,words,site,reverse):
    """One step with tensor-product order (parent,site) or (site,parent)."""
    edges, weighted = {}, defaultdict(float)
    k = site if reverse else site+1
    for w,v in words:
        l,r,sign = split(w,k)
        a,b = (r,l) if reverse else (l,r)
        l,r,internal = split(a,site+1 if reverse else site)
        u,t = (r,l) if reverse else (l,r)
        dst,j = field(a,b)
        src,i = field(u,b+t)
        local = tuple((1 if x>0 else -1)*(abs(x)-4*site) for x in t)
        key = (dst,j,src,i,local)
        if len(u)<=2 and len(a)>=3:
            weighted[key] += v*sign*internal
        else:
            # The complementary triple already contains the original
            # coefficient and the reordering up to the preceding bond.
            edges[key] = 1 if len(u)==3 else internal
    edges.update(weighted)
    edges.setdefault((I,0,I,0,()),1)
    # group by parent and child quantum transfer, with local transition matrices.
    data = defaultdict(lambda:defaultdict(dict))
    for (dst,j,src,i,t),v in edges.items():
        if v:
            data[difference(dst,N),difference(src,N)][dst,src].setdefault((j,i),[]).append((v,t))
    return data


class Model:
    def __init__(self,N,g,penalty=8.):
        if N not in (4,5,6,7,8,10,12,14,16):
            raise ValueError("only N=4..8, 10, 12, 14, 16 are enabled")
        self.N,self.g,self.penalty = N,None if g is None else float(g),float(penalty)
        self.words,self.shift = terms(N,g,penalty)
        self._edges = {}
        self._cuts = {}

    def edges(self,site,reverse):
        key = site,reverse
        if key not in self._edges:
            self._edges[key] = graph(self.N,self.words,site,reverse)
        return self._edges[key]

    def cut(self,k):
        if k in self._cuts:
            return self._cuts[k]
        table = defaultdict(dict)
        for w,v in self.words:
            a,b,sign = split(w,k)
            if not a or not b:
                continue
            left,i = field(a,b)
            right,j = field(b,a)
            dn,dz = difference(left,self.N)
            if dn:
                # The corresponding three-operator field carries v*sign.
                table[dn,dz][left,right] = None
            else:
                block = table[dn,dz].setdefault((left,right),np.zeros((16,16)))
                rot = (-1 if j//4<2 else 1)*(-1 if j%4<2 else 1)
                block[i,j^10] += rot*v*sign
        self._cuts[k] = table
        return table
