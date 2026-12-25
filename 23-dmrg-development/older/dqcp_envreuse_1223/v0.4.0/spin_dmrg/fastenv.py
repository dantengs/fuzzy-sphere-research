"""Compiled orbital transfer maps for environment.Block.grow.

Use the original recoupling gauge and operator paths. Only the small linear
maps between operator components survive a bond update, never the MPS or its
projected environments. Site, direction and Hamiltonian distinguish tables.
"""
from collections import OrderedDict, defaultdict
from functools import lru_cache
from weakref import WeakKeyDictionary

import numpy as np

from .channels import orbit, site_matrix
from .environment import Block, delta, nonzero, recoupling, slots, transfers


@lru_cache(1800)
def _coupling(bra,ket,kind):
    """Gather occupied local pairs for every magnetic component at once."""
    left,right = orbit(bra[1]),orbit(ket[1])
    data = recoupling(bra,ket,kind)
    d,h = next(iter(data.values())).shape
    c = np.zeros((len(left),len(right),d,h))
    for (y,x),v in data.items():
        c[left.index(y),right.index(x)] = v
    return c.reshape(-1)


class _Edge:
    coupling = staticmethod(_coupling)

    def __init__(self,terms,source,target):
        self.terms = terms
        self.source = source
        self.target = target
        self.compiled = {}
        self.coeff = {}

    def compile(self,old,new,n,m):
        # Store parallel integer indices for a sparse transfer. A plan is
        # common to every pair of paths with the same highest-weight changes.
        left,right = orbit(n),orbit(m)
        rows = defaultdict(list)
        for (dst,src),terms in self.terms.items():
            kind = src[0]
            start = [index for (p,i),index in old.items() if p==src]
            if not start:
                continue
            axes = {2:1,1:4,-1:4,0:16}[kind]
            for (j,i),entries in terms.items():
                row = new.get((dst,j))
                if row is None:
                    continue
                for coeff,word in entries:
                    mat = site_matrix(word)
                    for y,x in nonzero(word):
                        if y not in left or x not in right:
                            continue
                        u = (left.index(y)*len(right)+right.index(x))*axes+i
                        for col,t in enumerate(start):
                            rows[kind].append((len(old)*row+t,u*len(start)+col,coeff*mat[y,x]))
        return [(kind,np.array(o),np.array(i),np.array(w))
                for kind,data in rows.items() for o,i,w in [zip(*data)]]

    def matrix(self,bra,ket):
        a,n,A,_ = bra
        b,m,B,_ = ket
        new = slots(self.target,A,B)
        if not new:
            return None
        old = slots(self.source,a,b)
        key = n,m,a[0]-b[0],a[1]-b[1],A[0]-B[0],A[1]-B[1]
        if key not in self.compiled:
            self.compiled[key] = self.compile(old,new,n,m)
        plan = self.compiled[key]
        if not plan:
            return None
        length = len(old)*len(new)
        mat = np.zeros(length)
        for kind,o,i,w in plan:
            mat += np.bincount(o,w*self.coupling(bra,ket,kind)[i],minlength=length)
        mat[abs(mat)<1e-14] = 0
        return mat.reshape(len(new),len(old)) if mat.any() else None


_CACHE = WeakKeyDictionary()
_PATHS = {}
_BUDGET = 8 << 20  # Approximate bytes per (model, site, direction) for retained coefficients.


class _Couplings:
    """Byte-budgeted hot map for one model pair, independent of MPS and g.

    The full bra and ket include both irreps, occupation and multiplicity.
    Only the gathered real coefficients, before orbital/site factors and
    signs, are shared. Keep an allowance per key in addition to array bytes.
    Eviction or a tile larger than the allowance reuses the standard path.
    """
    overhead = 640

    def __init__(self, budget):
        self.budget = budget
        self.data = OrderedDict()
        self.used = self.hits = self.misses = self.evictions = 0

    def __call__(self, bra, ket, kind):
        key = bra,ket,kind
        value = self.data.get(key)
        if value is not None:
            self.hits += 1
            self.data.move_to_end(key)
            return value
        self.misses += 1
        value = _coupling(*key)
        cost = value.nbytes+self.overhead
        if cost<=self.budget:
            while self.used+cost>self.budget:
                _,old = self.data.popitem(last=False)
                self.used -= old.nbytes+self.overhead
                self.evictions += 1
            self.data[key] = value
            self.used += cost
        return value


class _Paired(dict):
    """Intern only exactly identical small maps, never input environments."""
    def __init__(self,pool,couplings):
        super().__init__()
        self.pool = pool
        self.couplings = couplings
        self.hits = 0

    def intern(self,key,edge):
        if self.couplings is not None:
            edge.coupling = self.couplings
        previous = self.pool.setdefault(key,edge)
        if (previous is not edge and previous.source==edge.source and
                previous.target==edge.target and previous.terms==edge.terms and
                tuple(previous.terms)==tuple(edge.terms) and
                all(tuple(v)==tuple(previous.terms[k]) for k,v in edge.terms.items())):
            # Edge.compile depends on the iteration order as well as values.
            self.hits += 1
            return previous
        return edge


def pair_tables(first,second,*,coupling_bytes=0):
    """Share future matching coefficient tables under the original joint cap."""
    if first is second or first.N!=second.N or first in _CACHE or second in _CACHE:
        raise ValueError("pair two new models at the same orbital count")
    if type(coupling_bytes) is not int or coupling_bytes<0:
        raise ValueError("expected a nonnegative byte budget")
    pool = {}
    store = _Couplings(coupling_bytes) if coupling_bytes else None
    _CACHE[first],_CACHE[second] = _Paired(pool,store),_Paired(pool,store)


@lru_cache(None)
def _budget(N,site,rev,base):
    # Move idle edge capacity to the middle, keeping the same total
    # per direction for depths 1..N-1, with an independent spill cap.
    depth = N-site if rev else site+1
    weights = [min(i,N+1-i)**3 for i in range(1,N)]
    return base*(N-1)*weights[depth-1]//sum(weights) if depth<N else 0


def _project(dst,coeff,M,L,R):
    """Add the projected tile. Skip the enlarged channel panel when shrinking."""
    n,u,v = M.shape
    left,right = u if L is None else L.shape[1],R.shape[1]

    volume = max(u*v,left*right,min(u*right,left*v))
    if max(n,len(coeff))*volume <= 1<<20:
        if left*right*n < len(coeff)*u*v:
            z = M@R if L is None else ((L.T@M)@R if left*v<=u*right else L.T@(M@R))
            dst += (coeff@z.reshape(n,-1)).reshape(dst.shape)
        else:
            z = (coeff@M.reshape(n,-1)).reshape(-1,u,v)
            dst += z@R if L is None else ((L.T@z)@R if left*v<=u*right else L.T@(z@R))
        return

    def contract(x):
        if L is None:
            return x @ R
        return (L.T @ x) @ R if left*v <= u*right else L.T @ (x @ R)

    # Bound temporary panels to 8 MiB per array, or a single channel.
    # The operator and degeneracy axes commute, so shrink either pair first.
    step = max(1,(1<<20)//volume)
    if max(n,len(coeff))<=step and left*right*n < len(coeff)*u*v:
        tmp = contract(M).reshape(n,-1)
        dst += (coeff @ tmp).reshape(dst.shape)
    else:
        for lo in range(0,len(coeff),step):
            tile = slice(lo,lo+step)
            piece = (coeff[tile] @ M.reshape(n,-1)).reshape(-1,u,v)
            dst[tile] += contract(piece)


def grow(B,model,site,rev,paths,dims,frames=None,inputs=None,*,
         exclude=frozenset(),direct=frozenset(),reuse_views=False,local_only=False):
    """As Block.grow; frames requests a fused growth and projection.

    frames[q] has all enlarged rows and only retained columns. The projected
    route never stores an entire untruncated bond, even at initialization.
    inputs restricts the ket alone. The resulting rectangular Block.dims
    describes the bra, and its columns run over the supplied input frames.
    local_only constructs only the orientation consumed by action.paths.
    Such a block must be discarded immediately after that local solve.
    """
    if B.local_for is not None:
        raise ValueError("cannot extend an incomplete local block")
    if local_only and (inputs is not None or exclude or direct):
        raise ValueError("local orientation requires a complete two-leg projection")
    if frames is not None and inputs is not None:
        raise ValueError("choose both-leg frames or ket-only inputs")
    right = frames if frames is not None else inputs
    if right is not None:
        for q,F in right.items():
            if F.ndim!=2 or F.shape[0]!=dims[q]:
                raise ValueError(f"bad projected frame at {q}")
        if frames is not None:
            dims = {q:F.shape[1] for q,F in frames.items()}
    tables = _CACHE.setdefault(model,{})
    key = site,rev
    if key not in tables:
        links,names = transfers(model,site,rev)
        z = 2*site+1-model.N
        templates = defaultdict(list)
        for e,group in links.items():
            if e not in B.names:
                continue
            for d,edges in group:
                dn = d[0]-e[0]
                if d[1]-e[1]==dn*z:
                    edge = _Edge(edges,B.names[e],names[d])
                    if isinstance(tables,_Paired):
                        edge = tables.intern((key,e,d),edge)
                    templates[e].append((dn,edge))
        # Fixed-size caches per site, independent of retained multiplet count.
        tables[key] = (templates,names,B.names,[0])
    links,names,old,used = tables[key]
    if old!=B.names:
        raise ValueError("inconsistent parent operator labels")
    diagonal = set()
    if local_only:
        # action.paths emits both orientations from a single left pair.
        # On the right, partner reverses (dn,2dM) but preserves Spin(5)
        # labels, so ties within a zero transfer keep the same q>=p test.
        cut = site if rev else site+1
        z = 2*site+1-model.N
        keep = {(-a,-b) if rev else (a,b) for a,b in model.cut(cut) if (a,b)>(0,0)}
        active = defaultdict(list)
        for e,ds in links.items():
            for dn,edge in ds:
                d = e[0]+dn,e[1]+dn*z
                if d==(0,0):
                    diagonal.add(edge)
                if d==(0,0) or d in keep:
                    active[e].append((dn,edge))
        links = active
    partial = set()
    if exclude:
        # Only a retained square block with a known replacement may omit
        # these whole transfer groups. Never prune a residual image.
        if frames is None:
            raise ValueError("missing frame for shared operators")
        z = 2*site+1-model.N
        partial = {edge for e,ds in links.items() for dn,edge in ds
                   if (e[0]+dn,e[1]+dn*z) in exclude}
        if not direct:
            links = {e:[(dn,edge) for dn,edge in ds if edge not in partial]
                     for e,ds in links.items()}
            partial.clear()
    limit = _budget(model.N,site,rev,_BUDGET)
    ways = defaultdict(lambda:defaultdict(list))
    # Reuse each frame slice within *this* growth only. A ket-only
    # projection must keep every output path, even an absent input label.
    split = reuse_views and inputs is not None
    ket_ways = defaultdict(lambda:defaultdict(list)) if split else ways
    for q,choices in paths.items():
        if q not in dims:
            continue
        for (p,n,i),sl in choices.items():
            channel = (p[1:3],n,q[1:3],i)
            # Intern a complete path once, not once per orbital or operator.
            key = _PATHS.setdefault(channel,len(_PATHS))
            view = frames[q][sl] if reuse_views and frames is not None else sl
            ways[p][n].append((q,view,channel,key))
            if split and q in inputs:
                ket_ways[p][n].append((q,inputs[q][sl],channel,key))
    if partial:
        blocked = {(b,m):[t for t in tails if t[0] in direct]
                   for b,groups in ket_ways.items() for m,tails in groups.items()}
    out = {}
    spill = {}
    extra = 0
    for (a,b),M in B.mat.items():
        if a not in ways or b not in ket_ways:
            continue
        e = delta(a,b)
        if right is None:
            flat = M.reshape(len(M),-1)
        for dn,edge in links.get(e,()):
            cache = edge.coeff
            guarded = edge in partial
            triangular = edge in diagonal
            for m,tails in ket_ways[b].items():
                negative = (m*e[0] if rev else b[0]*dn)%2
                for q,sy,bra,i in ways[a].get(m+dn,()):
                    # On a matching transfer, recompute a pair if either
                    # its row or its column depends on an unverified frame.
                    for p,sx,ket,j in (blocked[b,m] if guarded and q not in direct else tails):
                        if triangular and q<p:
                            continue
                        if inputs is not None and not split and p not in inputs:
                            continue
                        key = i,j,negative
                        coeff = cache.get(key,False)
                        if coeff is False:
                            if used[0] >= limit and (edge,key) in spill:
                                coeff = spill[edge,key]
                            else:
                                coeff = edge.matrix(bra,ket)
                                if coeff is not None and negative:
                                    coeff *= -1
                                cost = 128 + (0 if coeff is None else 256+coeff.nbytes)
                                if used[0] < limit:
                                    cache[key] = coeff
                                    used[0] += cost
                                else:
                                    # Keep a bounded, transient overflow table.
                                    if extra >= _BUDGET:
                                        spill.clear()
                                        extra = 0
                                    spill[edge,key] = coeff
                                    extra += cost + 64
                        if coeff is None:
                            continue
                        pair = q,p
                        if pair not in out:
                            width = dims[p] if inputs is None else inputs[p].shape[1]
                            out[pair] = np.zeros((len(coeff),dims[q],width))
                        if split:
                            _project(out[pair][:,sy,:],coeff,M,None,sx)
                        elif inputs is not None:
                            _project(out[pair][:,sy,:],coeff,M,None,inputs[p][sx])
                        elif reuse_views and frames is not None:
                            _project(out[pair],coeff,M,sy,sx)
                        elif frames is not None:
                            _project(out[pair],coeff,M,frames[q][sy],frames[p][sx])
                        else:
                            out[pair][:,sy,sx] = (coeff@flat).reshape(-1,*M.shape[1:])
    result = Block(dims,names,out)
    if local_only:
        result.local_for = (cut,rev)
    return result
