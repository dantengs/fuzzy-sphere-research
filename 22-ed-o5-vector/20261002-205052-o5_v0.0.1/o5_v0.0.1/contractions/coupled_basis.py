"""Connect exact pair contractions to the physical SO(3) x O(5) CG trees.

Production operations in this module never enumerate occupation bitstrings.
A polynomial means a short linear combination of *pair products*, not a Fock
wavefunction. Large CG sums and target Gram matrices remain explicit costs.
"""
from __future__ import annotations
from collections import OrderedDict
from dataclasses import dataclass
from math import sqrt
import sys
import time
import numpy as np

from direct_basis import cg, candidates, CHANNELS, vector_number, _counted_multiplicities
from .pair_kernel import PairKernel


def poly_bytes(poly):
    return sys.getsizeof(poly)+sum(sys.getsizeof(k)+sum(sys.getsizeof(i) for i in k)+
                                  sys.getsizeof(v) for k,v in poly.items())


class CoupledEngine:
    def __init__(self,n,*,kernel_mib=16,tree_cache_mib=4,max_poly_terms=100000,kernel_factory=None):
        if not isinstance(n,int) or n<2 or n%2:
            raise ValueError('contraction basis currently requires even Norb>=2')
        if min(kernel_mib,tree_cache_mib)<0 or max_poly_terms<1:
            raise ValueError('invalid resource budget')
        self.n=n
        factory=PairKernel if kernel_factory is None else kernel_factory
        self.kernel=factory(cache_bytes=int(kernel_mib*1024**2),max_pairs=4)
        self.primitive_ids={}
        self.primitive_meta={}
        self.cache=OrderedDict()
        self.cache_budget=int(tree_cache_mib*1024**2)
        self.cache_resident=self.cache_peak=self.cache_hits=self.cache_misses=0
        self.max_poly_terms=max_poly_terms
        self.largest_polynomial=0
        self.cg_leaf_products=0
        self.deadline=None
        self.overlap_terms=0
        self.progress=''

    def check_deadline(self):
        if self.deadline is not None and time.perf_counter()>self.deadline:
            raise TimeoutError('cooperative contraction time budget; '+self.progress+'; incomplete basis not returned')

    def primitive(self,kind,j,m):
        key=(kind,j,m)
        if key in self.primitive_ids: return self.primitive_ids[key]
        n=self.n
        if not 0<=j<n or abs(m)>j: raise ValueError('invalid pair angular momentum')
        k=np.zeros((n,n),complex)
        for i in range(n):
            m1=2*i-(n-1)
            m2=2*m-m1
            q=(m2+n-1)//2
            if 0<=q<n and (m2+n-1)%2==0:
                k[i,q]=cg(n-1,m1,n-1,m2,2*j,2*m)
        f=np.zeros((6,6),complex)
        if kind=='ss': f[5,5]=1
        elif kind=='vv': f[0,1]=f[1,0]=f[2,3]=f[3,2]=f[4,4]=1
        elif kind=='vs': f[0,5]=1
        elif kind=='st': f[0,0]=1
        elif kind=='as': f[0,2]=1
        else: raise ValueError(kind)
        eps=(-1)**(n-1-j)
        f=f-eps*f.T
        magnitude=sqrt(float((np.vdot(k,k)*np.vdot(f,f)/2).real))
        if magnitude<1e-14: raise ValueError('Pauli-forbidden primitive pair')
        f/=magnitude
        identifier=self.kernel.register(k,f,key=('physical',n,kind,j,m))
        self.primitive_ids[key]=identifier
        self.primitive_meta[identifier]=dict(kind=kind,J=j,M=m,K=k,F=f,
                                             Nv={'ss':0,'vv':2,'vs':1,'st':2,'as':2}[kind])
        return identifier

    def _remember(self,key,poly):
        size=poly_bytes(poly)+sys.getsizeof(key)+256
        if size>self.cache_budget: return
        while self.cache_resident+size>self.cache_budget:
            _,(_,old)=self.cache.popitem(last=False)
            self.cache_resident-=old
        self.cache[key]=(poly,size)
        self.cache_resident+=size
        self.cache_peak=max(self.cache_peak,self.cache_resident)

    def expand(self,tree,m):
        self.check_deadline()
        key=(tree,m)
        if key in self.cache:
            self.cache_hits+=1
            poly,size=self.cache.pop(key)
            self.cache[key]=(poly,size)
            return poly
        self.cache_misses+=1
        if len(tree)==2:
            poly={(self.primitive(tree[0],tree[1],m),):1.+0j}
        else:
            left,right,j=tree
            j1,j2=left[-1],right[-1]
            poly={}
            for m1 in range(max(-j1,m-j2),min(j1,m+j2)+1):
                m2=m-m1
                coeff=cg(2*j1,2*m1,2*j2,2*m2,2*j,2*m)
                if coeff==0: continue
                a,b=self.expand(left,m1),self.expand(right,m2)
                for ka,va in a.items():
                    for kb,vb in b.items():
                        self.cg_leaf_products+=1
                        if self.cg_leaf_products%256==0: self.check_deadline()
                        ids=tuple(sorted(ka+kb))
                        poly[ids]=poly.get(ids,0)+coeff*va*vb
                        if len(poly)>self.max_poly_terms:
                            raise MemoryError('CG pair-product polynomial exceeds configured support; no truncation')
            poly={k:v for k,v in poly.items() if v!=0}
        self.largest_polynomial=max(self.largest_polynomial,len(poly))
        self._remember(key,poly)
        return poly

    def overlap(self,bra,ket):
        value=0j
        for b,cb in bra.items():
            for a,ca in ket.items():
                self.overlap_terms+=1
                if self.overlap_terms%256==0: self.check_deadline()
                value+=cb.conjugate()*ca*self.kernel.overlap(b,a)
        return value

    def statistics(self):
        return dict(primitive_count=len(self.primitive_ids),tree_cache_peak_bytes=self.cache_peak,
                    tree_cache_budget_bytes=self.cache_budget,tree_cache_hits=self.cache_hits,
                    tree_cache_misses=self.cache_misses,max_pair_product_polynomial_terms=self.largest_polynomial,
                    cg_leaf_products=self.cg_leaf_products,kernel=self.kernel.stats(),
                    occupation_vectors_constructed=0,parent_basis_enumerated=False)


@dataclass
class ContractedBasis:
    n:int
    ell:int
    channel:str
    engine:CoupledEngine
    labels:list
    polynomials:list
    norms:list
    gram:np.ndarray
    chol:np.ndarray
    diagnostics:dict

    @property
    def dim(self): return len(self.labels)

    def orthonormalize_matrix(self,h):
        if not self.dim: return np.zeros((0,0),complex)
        inv=np.linalg.solve(self.chol.conj().T,np.eye(self.dim))
        return inv.conj().T@h@inv

    def field_matrix(self):
        # N0 is constant inside each Nv sector, but H generally connects them.
        values=np.array([self.n-vector_number(t) for t in self.labels])
        return self.gram*values[None,:]


def build_contracted_basis(n,ell,channel,*,rank_tol=1e-10,kernel_mib=16,
                          tree_cache_mib=4,max_seconds=120,max_dim=512,kernel_factory=None,
                          sector_multiplicities=None):
    if not isinstance(ell,int) or ell<0: raise ValueError('L must be a nonnegative integer')
    if channel not in CHANNELS: raise ValueError('unsupported irrep/parity')
    if not 0<rank_tol<1 or max_seconds<=0: raise ValueError('invalid tolerance or time budget')
    engine=CoupledEngine(n,kernel_mib=kernel_mib,tree_cache_mib=tree_cache_mib,kernel_factory=kernel_factory)
    if n//2>4: raise ValueError('pair-contraction prototype currently limited to at most4 pairs')
    expected=_counted_multiplicities(n).get((ell,*CHANNELS[channel]),0)
    if sector_multiplicities is not None:
        if any(not isinstance(k,int) or not isinstance(v,int) or k<0 or k>n or v<0
               for k,v in sector_multiplicities.items()) or sum(sector_multiplicities.values())!=expected:
            raise ValueError('fixed-Nv target counts must be nonnegative integers summing to exact dimension')
    if expected>max_dim: raise MemoryError('target Gram exceeds configured dimension cap')
    t=time.perf_counter()
    engine.deadline=t+max_seconds
    labels=[]; polys=[]; norms=[]
    gram=np.zeros((0,0),complex); chol=gram.copy()
    seen=zeros=dependent=0
    accepted_by_nv={};skipped_saturated=0
    accepted_min=1.; negative_norm=0.
    for label in candidates(n,channel,ell):
        engine.progress=f'accepted={len(labels)}/{expected}, candidates={seen}'
        if time.perf_counter()-t>max_seconds:
            raise TimeoutError(f'contraction basis incomplete {len(labels)}/{expected}; candidates={seen}; '+
                               f'kernel={engine.kernel.stats()}')
        seen+=1
        nv=vector_number(label)
        if sector_multiplicities is not None and accepted_by_nv.get(nv,0)>=sector_multiplicities.get(nv,0):
            skipped_saturated+=1
            continue
        raw=engine.expand(label,ell)
        squared=engine.overlap(raw,raw)
        if abs(squared.imag)>1e-10*max(1,abs(squared.real)):
            raise ArithmeticError('complex norm from pair contractions')
        negative_norm=min(negative_norm,squared.real)
        if squared.real < -1e-10: raise ArithmeticError('negative contraction norm')
        if squared.real<1e-12:
            zeros+=1
            continue
        magnitude=sqrt(squared.real)
        poly={k:v/magnitude for k,v in raw.items()}
        nv=vector_number(label)
        g=np.array([engine.overlap(old,poly) if vector_number(tree)==nv else 0
                    for tree,old in zip(labels,polys)],complex)
        z=np.linalg.solve(chol,g) if labels else g
        residual=1-float(np.vdot(z,z).real)
        if residual<=rank_tol:
            dependent+=1
            continue
        accepted_min=min(accepted_min,residual)
        d=len(labels)
        newg=np.zeros((d+1,d+1),complex)
        newg[:d,:d]=gram;newg[:d,d]=g;newg[d,:d]=g.conj();newg[d,d]=1
        newc=np.zeros_like(newg)
        newc[:d,:d]=chol;newc[d,:d]=z.conj();newc[d,d]=sqrt(residual)
        gram,chol=newg,newc
        labels.append(label);polys.append(poly);norms.append(magnitude)
        accepted_by_nv[nv]=accepted_by_nv.get(nv,0)+1
        if len(labels)>expected: raise ArithmeticError('rank exceeds exact character count')
        if len(labels)==expected: break
    if len(labels)!=expected: raise ArithmeticError(f'incomplete rank {len(labels)} != {expected}')
    engine.deadline=None
    condition=float(np.linalg.cond(gram)) if expected else 1.
    error=float(np.linalg.norm(gram-chol@chol.conj().T)) if expected else 0.
    if error>1e-9: raise ArithmeticError('Gram factorization failed')
    diag=dict(seconds=time.perf_counter()-t,candidates_seen=seen,Pauli_null_candidates=zeros,
              dependent_candidates=dependent,accepted_min_residual=accepted_min,most_negative_norm=negative_norm,
              gram_condition=condition,gram_factorization_error=error,gram_bytes=gram.nbytes,
              retained_pair_product_terms=sum(map(len,polys)),
              fixed_Nv_target_counts=sector_multiplicities,accepted_by_Nv=accepted_by_nv,
              skipped_saturated_Nv_candidates=skipped_saturated,
              retained_polynomial_payload_bytes=sum(map(poly_bytes,polys)),statistics=engine.statistics())
    return ContractedBasis(n,ell,channel,engine,labels,polys,norms,gram,chol,diag)
