"""Direct O(5) covariant, exact-L creator basis (small-size research backend).

No parent Fock basis or Casimir eigensystem is built. Independent, nonorthogonal
sparse creator polynomials are retained, with a small Cholesky metric. This is
NOT yet a Fock-expansion-free CFP implementation.
"""
from __future__ import annotations

from collections import OrderedDict, defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, sqrt
import sys
import time
import numpy as np

State = dict[int, complex]
CHANNELS = {'singlet': (0, 0, 1), 'vector': (1, 0, -1),
            'tensor14': (2, 0, 1), 'adjoint10': (1, 1, 1)}


@lru_cache(maxsize=8)
def _counted_multiplicities(n):
    from count_irreps import decompose
    rows,_=decompose(n)
    return {(r['L'],r['lambda1'],r['lambda2'],r['parity']):r['multiplicity'] for r in rows}


@lru_cache(maxsize=32768)
def cg(j1: int, m1: int, j2: int, m2: int, j: int, m: int) -> float:
    """Condon--Shortley CG; every argument is twice its physical value."""
    if m1+m2 != m or abs(m1)>j1 or abs(m2)>j2 or abs(m)>j:
        return 0.0
    if j<abs(j1-j2) or j>j1+j2 or (j1+j2+j)%2:
        return 0.0
    if (j1+m1)%2 or (j2+m2)%2 or (j+m)%2:
        return 0.0
    a,b,c = (j1+j2-j)//2, (j1-j2+j)//2, (-j1+j2+j)//2
    d = (j1+j2+j)//2+1
    pref = sqrt((j+1)*factorial(a)*factorial(b)*factorial(c)/factorial(d)
                *factorial((j1+m1)//2)*factorial((j1-m1)//2)
                *factorial((j2+m2)//2)*factorial((j2-m2)//2)
                *factorial((j+m)//2)*factorial((j-m)//2))
    aa,bb = (j1-m1)//2, (j2+m2)//2
    cc,dd = (j-j2+m1)//2, (j-j1-m2)//2
    total = 0.0
    for z in range(max(0,-cc,-dd), min(a,aa,bb)+1):
        den = factorial(z)*factorial(a-z)*factorial(aa-z)*factorial(bb-z)
        den *= factorial(cc+z)*factorial(dd+z)
        total += (-1)**z/den
    return pref*total


def inner(a: State, b: State) -> complex:
    if len(a)>len(b):
        return inner(b,a).conjugate()
    return sum(v.conjugate()*b.get(k,0) for k,v in a.items())


def norm(a: State) -> float:
    return sqrt(max(0.0, float(inner(a,a).real)))


def add_scaled(dst: State, src: State, scale: complex):
    for key,val in src.items():
        dst[key] = dst.get(key,0)+scale*val


def clean(a: State) -> State:
    # No numerical coefficient cutoff: exact zero entries only are omitted.
    return {k:v for k,v in a.items() if v != 0}


def wedge_sign(a: int,b: int) -> int:
    inversions = 0
    while a:
        low = a & -a
        inversions += (b & (low-1)).bit_count()
        a ^= low
    return -1 if inversions%2 else 1


def wedge_accumulate(dst: State,a: State,b: State,scale: complex,max_entries: int):
    for ka,va in a.items():
        for kb,vb in b.items():
            if ka & kb:
                continue
            key = ka|kb
            dst[key] = dst.get(key,0)+scale*wedge_sign(ka,kb)*va*vb
        if len(dst)>max_entries:
            raise MemoryError(f'candidate exceeds max_entries={max_entries}; no truncation performed')


def apply_one_body(state: State, entries) -> State:
    out = {}
    for bits,value in state.items():
        for dest,source,coeff in entries:
            sb,db = 1<<source,1<<dest
            if not bits & sb:
                continue
            rest = bits ^ sb
            if rest & db:
                continue
            exponent = (bits & (sb-1)).bit_count()+(rest & (db-1)).bit_count()
            key = rest | db
            out[key] = out.get(key,0)+(-1 if exponent%2 else 1)*coeff*value
    return clean(out)


def lowering_entries(n: int):
    return [(6*i+f,6*(i+1)+f,sqrt((i+1)*(n-1-i)))
            for i in range(n-1) for f in range(6)]


def sparse_bytes(state: State) -> int:
    return sys.getsizeof(state)+sum(sys.getsizeof(k)+sys.getsizeof(v) for k,v in state.items())


class PairCache:
    """Byte-bounded primitive multiplet cache, following Zhou's bounded reuse."""
    def __init__(self,n:int,budget_bytes:int=8*1024**2,max_entries:int=2_000_000,fragment_budget_bytes:int=0):
        self.n,self.budget,self.max_entries=n,budget_bytes,max_entries
        self.data=OrderedDict()
        self.resident=self.peak=self.hits=self.misses=0
        self.normalizers={}
        self.fragments=OrderedDict()
        self.fragment_budget=fragment_budget_bytes
        self.fragment_resident=self.fragment_peak=self.fragment_hits=0

    def remember_fragment(self,key,state):
        size=sparse_bytes(state)
        if size>self.fragment_budget: return
        while self.fragment_resident+size>self.fragment_budget:
            _,(_,old)=self.fragments.popitem(last=False)
            self.fragment_resident-=old
        self.fragments[key]=(state,size)
        self.fragment_resident+=size
        self.fragment_peak=max(self.fragment_peak,self.fragment_resident)

    def raw_pair(self,kind,j,m):
        if kind=='ss': flavours=[(5,5,1)]
        elif kind=='vv': flavours=[(0,1,1),(1,0,1),(2,3,1),(3,2,1),(4,4,1)]
        elif kind=='vs': flavours=[(0,5,1)]
        elif kind=='st': flavours=[(0,0,1)]
        elif kind=='as': flavours=[(0,2,1)]
        else: raise ValueError(kind)
        out={}
        s2=self.n-1
        for i in range(self.n):
            m1=2*i-s2
            m2=2*m-m1
            k=(m2+s2)//2
            if not 0<=k<self.n or (m2+s2)%2: continue
            c=cg(s2,m1,s2,m2,2*j,2*m)
            if c==0: continue
            for f,g,v in flavours:
                p,q=6*i+f,6*k+g
                if p==q: continue
                bits=(1<<p)|(1<<q)
                out[bits]=out.get(bits,0)+(1 if p<q else -1)*c*v
        return clean(out)

    def get(self,kind,j,m):
        key=(kind,j,m)
        if key in self.data:
            self.hits+=1
            value,size=self.data.pop(key)
            self.data[key]=(value,size)
            return value
        self.misses+=1
        nj=(kind,j)
        if nj not in self.normalizers:
            self.normalizers[nj]=norm(self.raw_pair(kind,j,j))
        z=self.normalizers[nj]
        value={k:v/z for k,v in self.raw_pair(kind,j,m).items()} if z>1e-14 else {}
        size=sparse_bytes(value)
        if size<=self.budget:
            while self.resident+size>self.budget:
                _,(_,oldsize)=self.data.popitem(last=False)
                self.resident-=oldsize
            self.data[key]=(value,size)
            self.resident+=size
            self.peak=max(self.peak,self.resident)
        return value


@lru_cache(maxsize=32768)
def vector_number(node):
    if len(node)==2: return {'ss':0,'vv':2,'vs':1,'st':2,'as':2}[node[0]]
    return vector_number(node[0])+vector_number(node[1])


def evaluate(node,m:int,cache:PairCache,memo:dict) -> State:
    key=(node,m)
    if key in memo: return memo[key]
    if len(node)==2:
        return cache.get(node[0],node[1],m)
    if key in cache.fragments:
        cache.fragment_hits+=1
        value,size=cache.fragments.pop(key)
        cache.fragments[key]=(value,size)
        return value
    left,right,j=node
    j1,j2=left[-1],right[-1]
    out={}
    for m1 in range(max(-j1,m-j2),min(j1,m+j2)+1):
        m2=m-m1
        c=cg(2*j1,2*m1,2*j2,2*m2,2*j,2*m)
        if c:
            wedge_accumulate(out,evaluate(left,m1,cache,memo),evaluate(right,m2,cache,memo),c,cache.max_entries)
    out=clean(out)
    memo[key]=out
    if len(left)==2 and len(right)==2:
        cache.remember_fragment(key,out)
    return out


def coupled_trees(leaves,target_l):
    def grow(tree,index):
        if index==len(leaves):
            if tree[-1]==target_l: yield tree
            return
        right=leaves[index]
        lower,upper=abs(tree[-1]-right[-1]),tree[-1]+right[-1]
        remaining=sum(x[-1] for x in leaves[index+1:])
        for j in range(lower,upper+1):
            if j>target_l+remaining or j+remaining<target_l: continue
            yield from grow((tree,right,j),index+1)
    yield from grow(leaves[0],1)


def candidates(n:int,channel:str,ell:int):
    if n%2 or n<2:
        raise ValueError('v0.0.1 supports even Norb >=2; odd sizes need unpaired-scalar seeds')
    symmetric_j=range(0,n,2)
    pairs=[(kind,j) for kind in ('ss','vv') for j in symmetric_j]
    if channel=='singlet':
        for leaves in combinations_with_replacement(pairs,n//2):
            yield from coupled_trees(leaves,ell)
    else:
        kind={'vector':'vs','tensor14':'st','adjoint10':'as'}[channel]
        js=range(n) if kind=='vs' else (range(1,n,2) if kind=='as' else symmetric_j)
        for j in js:
            for rest in combinations_with_replacement(pairs,n//2-1):
                yield from coupled_trees(((kind,j),)+rest,ell)


class LazyStates:
    """Coupling recipes plus byte-bounded LRU; no resident full basis embedding.

    Budget bounds the cache, not temporary candidate workspace or runtime.
    """
    def __init__(self,pairs:PairCache,budget_bytes:int):
        self.pairs,self.budget=pairs,budget_bytes
        self.recipes=[]
        self.cache=OrderedDict()
        self.resident=self.peak=self.hits=self.regenerations=0
        self.total_support=self.total_bytes=0

    def __len__(self): return len(self.recipes)

    def _remember(self,i,state):
        size=sparse_bytes(state)
        if size>self.budget: return
        while self.resident+size>self.budget:
            _,(_,old)=self.cache.popitem(last=False)
            self.resident-=old
        self.cache[i]=(state,size)
        self.resident+=size
        self.peak=max(self.peak,self.resident)

    def append(self,label,m,magnitude,state):
        i=len(self)
        self.recipes.append((label,m,magnitude))
        self.total_support+=len(state)
        self.total_bytes+=sparse_bytes(state)
        self._remember(i,state)

    def __getitem__(self,i):
        if not 0<=i<len(self): raise IndexError(i)
        if i in self.cache:
            self.hits+=1
            state,size=self.cache.pop(i)
            self.cache[i]=(state,size)
            return state
        self.regenerations+=1
        label,m,magnitude=self.recipes[i]
        state={k:v/magnitude for k,v in evaluate(label,m,self.pairs,{}).items()}
        self._remember(i,state)
        return state

    def __iter__(self):
        for i in range(len(self)): yield self[i]

    def clear(self):
        self.cache.clear()
        self.resident=0


@dataclass
class DirectBasis:
    n:int
    ell:int
    channel:str
    states:LazyStates
    labels:list
    chol:np.ndarray
    diagnostics:dict

    @property
    def dim(self): return len(self.states)

    def lift(self,x):
        # Q = B L^{-dagger}; a single sparse workspace, never a D x d array.
        coeff=np.linalg.solve(self.chol.conj().T,x)
        out={}
        for c,state in zip(coeff,self.states):
            if c!=0: add_scaled(out,state,c)
        return clean(out)

    def project(self,state):
        return np.linalg.solve(self.chol,np.array([inner(b,state) for b in self.states]))

    def gram(self):
        gram=np.zeros((self.dim,self.dim),complex)
        for i in range(self.dim):
            a=self.states[i]
            for j in range(i,self.dim):
                if vector_number(self.labels[i])!=vector_number(self.labels[j]): continue
                gram[i,j]=inner(a,self.states[j])
                gram[j,i]=gram[i,j].conjugate()
        return gram


def build_basis(n:int,ell:int,channel:str,expected_dim:int|None=None,*,rank_tol=1e-10,
                cache_mib=8,max_entries=2_000_000,basis_cache_mib=8,max_seconds=None,fragment_cache_mib=8) -> DirectBasis:
    if not isinstance(ell,int) or ell<0: raise ValueError('L must be a nonnegative integer')
    if not isinstance(n,int) or n<2 or n%2: raise ValueError('Norb must be an even integer >=2')
    if min(cache_mib,basis_cache_mib,fragment_cache_mib)<0 or max_entries<1: raise ValueError('invalid resource budget')
    if not 0<rank_tol<1: raise ValueError('rank_tol must be between0 and1')
    if channel not in CHANNELS: raise ValueError(channel)
    true_dim=_counted_multiplicities(n).get((ell,*CHANNELS[channel]),0)
    if expected_dim is None: expected_dim=true_dim
    if expected_dim!=true_dim:
        raise ValueError(f'expected_dim={expected_dim} differs from exact character multiplicity={true_dim}')
    start=time.perf_counter()
    cache=PairCache(n,int(cache_mib*1024**2),max_entries,int(fragment_cache_mib*1024**2))
    states=LazyStates(cache,int(basis_cache_mib*1024**2))
    labels=[]; chol=np.zeros((0,0),complex)
    count=0; max_support=0; max_temporary_bytes=0; retained=0
    rejected_max=0.0; accepted_min=1.0
    if expected_dim<0: raise ValueError('negative expected dimension')
    for label in candidates(n,channel,ell):
        if max_seconds is not None and time.perf_counter()-start>max_seconds:
            raise TimeoutError(f'direct basis time budget: accepted={len(states)}/{expected_dim}, '
                               f'candidates={count}, cache_payload_peak={states.peak}, '
                               f'regenerations={states.regenerations}; incomplete basis not returned')
        count+=1
        memo={}
        state=evaluate(label,ell,cache,memo)
        max_support=max(max_support,len(state))
        max_temporary_bytes=max(max_temporary_bytes,sum(sparse_bytes(x) for x in memo.values()))
        magnitude=norm(state)
        if magnitude<1e-13: continue
        state={k:v/magnitude for k,v in state.items()}
        nv=vector_number(label)
        g=np.array([inner(states[i],state) if vector_number(oldlabel)==nv else 0
                    for i,oldlabel in enumerate(labels)],complex)
        z=np.linalg.solve(chol,g) if states else g
        residual=1-float(np.vdot(z,z).real)
        if residual<=rank_tol:
            rejected_max=max(rejected_max,residual)
            continue
        accepted_min=min(accepted_min,residual)
        retained+=sparse_bytes(state)
        k=len(states)
        nxt=np.zeros((k+1,k+1),complex)
        nxt[:k,:k]=chol; nxt[k,:k]=z.conj(); nxt[k,k]=sqrt(residual)
        chol=nxt; states.append(label,ell,magnitude,state); labels.append(label)
        if len(states)>expected_dim:
            raise ArithmeticError('candidate rank exceeds exact character multiplicity')
        if len(states)==expected_dim: break
    if len(states)!=expected_dim:
        raise ArithmeticError(f'incomplete direct basis {n=} {ell=} {channel=}: {len(states)} != {expected_dim}')
    diagnostics=dict(seconds=time.perf_counter()-start,candidates_seen=count,
                     max_candidate_support=max_support,total_basis_support=states.total_support,
                     all_embeddings_bytes_if_retained=retained,
                     basis_cache_peak_bytes=states.peak,basis_cache_budget_bytes=states.budget,
                     cache_budget_scope='sparse_payload_only_excludes_LRU_metadata_and_recipes',
                     max_candidate_memo_bytes=max_temporary_bytes,
                     primitive_cache_peak_bytes=cache.peak,cache_hits=cache.hits,cache_misses=cache.misses,
                     fragment_cache_peak_bytes=cache.fragment_peak,
                     fragment_cache_budget_bytes=cache.fragment_budget,fragment_cache_hits=cache.fragment_hits,
                     rank_tol=rank_tol,accepted_min_schur_residual=accepted_min,
                     rejected_max_schur_residual=rejected_max,
                     parent_basis_enumerated=False,parent_dense_embedding_allocated=False,
                     backend='direct_covariants_lazy_sparse_fock_embedding')
    return DirectBasis(n,ell,channel,states,labels,chol,diagnostics)


def verify_basis(basis:DirectBasis):
    n,ell=basis.n,basis.ell
    q1,q2,p=CHANNELS[basis.channel]
    lup=[(j,i,c) for i,j,c in lowering_entries(n)]
    e1=[(6*i,6*i+2,1) for i in range(n)]+[(6*i+3,6*i+1,-1) for i in range(n)]
    e2=[(6*i+2,6*i+4,1) for i in range(n)]+[(6*i+4,6*i+3,-1) for i in range(n)]
    max_l=max_e=0.0
    for state in basis.states:
        for bits,coeff in state.items():
            if abs(coeff)<1e-12: continue # only tolerance for validation, not construction
            occ=[i for i in range(6*n) if bits>>i&1]
            assert len(occ)==n
            assert sum(2*(i//6)-(n-1) for i in occ)==2*ell
            assert sum((1 if i%6==0 else -1 if i%6==1 else 0) for i in occ)==q1
            assert sum((1 if i%6==2 else -1 if i%6==3 else 0) for i in occ)==q2
            assert (-1)**sum(i%6<5 for i in occ)==p
        max_l=max(max_l,norm(apply_one_body(state,lup)))
        max_e=max(max_e,norm(apply_one_body(state,e1)),norm(apply_one_body(state,e2)))
    gram=basis.gram()
    if basis.dim:
        err=float(np.linalg.norm(gram-basis.chol@basis.chol.conj().T))
        inv=np.linalg.solve(basis.chol.conj().T,np.eye(basis.dim))
        orth=float(np.linalg.norm(inv.conj().T@gram@inv-np.eye(basis.dim)))
        condition=float(np.linalg.cond(gram))
    else: err=orth=0.0; condition=1.0
    if max(max_l,max_e,err,orth)>1e-8:
        raise ArithmeticError(f'basis verification failed {(max_l,max_e,err,orth)}')
    return dict(max_Lplus_norm=max_l,max_internal_raising_norm=max_e,
                gram_cholesky_error=err,orthonormal_metric_error=orth,gram_condition=condition)
