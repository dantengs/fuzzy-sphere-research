"""Canonical CG-pair projection of singlet ss/vv onebody insertions.

Only the small single-particle pair matrices are projected. This never forms a
many-body occupation vector or assumes independence of products of pairs.
"""
from __future__ import annotations
from math import sqrt
import time
import numpy as np
from direct_basis import cg


class CanonicalSingletInsertions:
    def __init__(self,basis,*,representative='zero'):
        if basis.channel!='singlet' or basis.ell!=0:
            raise ValueError('canonical insertion is restricted to singlet L=0')
        if representative not in ('zero','highest'):
            raise ValueError('representative must be zero or highest')
        self.representative=representative
        self.engine=basis.engine;self.kernel=basis.engine.kernel;self.n=basis.n
        self.zs={};self.vs=set();self.replacements={};self.matrices={}
        self.max_reconstruction_error=0.;self.projected_pairs=0
        self.returned_components=0

    def _matrix(self,pair):
        if pair not in self.matrices:
            self.matrices[pair]=sum(np.kron(k,f) for k,f in self.kernel.factors(pair))
        return self.matrices[pair]

    def _canonical(self,kind,j,m):
        if kind!='zs':
            pair=self.engine.primitive(kind,j,m)
            if kind=='vs':self.vs.add(pair)
            return pair
        key=(j,m)
        if key not in self.zs:
            n=self.n;k=np.zeros((n,n),complex)
            for i in range(n):
                m1=2*i-(n-1);m2=2*m-m1;q=(m2+n-1)//2
                if 0<=q<n and (m2+n-1)%2==0:
                    k[i,q]=cg(n-1,m1,n-1,m2,2*j,2*m)
            f=np.zeros((6,6),complex);f[4,5]=1;f[5,4]=-(-1)**(n-1-j)
            magnitude=sqrt(float((np.vdot(k,k)*np.vdot(f,f)/2).real))
            if magnitude<1e-14:raise ArithmeticError('zero canonical zs pair')
            f/=magnitude
            self.zs[key]=self.kernel.register(k,f,key=('canonical_zs',n,j,m))
        return self.zs[key]

    def _replacement(self,pair,orbital,flavour,component,l,m):
        key=(pair,component,l,m)
        if key in self.replacements:return self.replacements[key]
        meta=self.engine.primitive_meta.get(pair)
        if meta is None or meta['kind'] not in ('ss','vv'):
            raise ValueError('singlet canonical insertion requires original ss/vv primitive IDs')
        # Component/rank labels are used only with the authoritative matrices
        # supplied by batched_hamiltonian's fixed density-mode generator.
        a=self._matrix(pair);h=np.kron(orbital,flavour)
        derivative=h@a+a@h.T
        kind=meta['kind'] if component=='density' else ('vs' if self.representative=='highest' else 'zs')
        target_m=meta['M']+m;old_j=meta['J']
        reconstructed=np.zeros_like(derivative);coefficients=[]
        for j in range(self.n):
            if abs(target_m)>j or abs(j-old_j)>l or j+old_j<l:continue
            if kind in ('ss','vv') and j%2:continue
            identifier=self._canonical(kind,j,target_m)
            canonical=self._matrix(identifier)
            coefficient=np.vdot(canonical,derivative)/2
            if coefficient!=0:
                coefficients.append((identifier,complex(coefficient)))
                reconstructed+=coefficient*canonical
        error=float(np.linalg.norm(reconstructed-derivative))
        if error>1e-12*max(1.,float(np.linalg.norm(derivative))):
            raise ArithmeticError(f'canonical pair reconstruction failed: {error}, {meta}, {(component,l,m)}')
        self.max_reconstruction_error=max(self.max_reconstruction_error,error)
        self.projected_pairs+=1;self.returned_components+=len(coefficients)
        self.replacements[key]=tuple(coefficients)
        return self.replacements[key]

    def insert(self,poly,orbital,flavour,component,l,m,*,deadline=None):
        if component not in ('density','gradient'):raise ValueError(component)
        out={}
        for word,value in poly.items():
            for position,pair in enumerate(word):
                if deadline is not None and time.perf_counter()>deadline:
                    raise TimeoutError('canonical insertion deadline; incomplete H not returned')
                for new,coefficient in self._replacement(pair,orbital,flavour,component,l,m):
                    dest=tuple(sorted(word[:position]+(new,)+word[position+1:]))
                    out[dest]=out.get(dest,0j)+value*coefficient
        return {word:value for word,value in out.items() if value!=0}

    def stats(self):
        return dict(projected_primitive_insertions=self.projected_pairs,
                    returned_canonical_components=self.returned_components,
                    max_pair_matrix_reconstruction_error=self.max_reconstruction_error,
                    representative=self.representative,canonical_zs_pairs=len(self.zs),
                    canonical_vs_pairs=len(self.vs),retained_single_particle_matrix_bytes=
                    sum(a.nbytes for a in self.matrices.values()))
