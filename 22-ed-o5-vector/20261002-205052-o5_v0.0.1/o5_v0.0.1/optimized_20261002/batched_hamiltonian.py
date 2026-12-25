"""Exact H assembly through unique pair-product Gram rows, never Fock kets.

Each insertion produces a coefficient matrix C over a union of pair words.
The contraction is C† G C; G is neither assumed diagonal nor nonsingular.
Default assembly streams G's upper rows instead of retaining the union Gram.
"""
from __future__ import annotations
import time
import sys
from math import pi
import numpy as np
from contractions.hamiltonian import density_mode,vector_flavour_modes,insert_onebody


class AssemblyTimeout(TimeoutError):
    def __init__(self,diagnostics):
        super().__init__('batched H deadline; incomplete matrix not returned')
        self.diagnostics=diagnostics


def _pair_nv_support(kernel,pair):
    # At most a 6N x 6N SINGLE-particle matrix. No occupation-state enumeration.
    a=sum(np.kron(k,f) for k,f in kernel.factors(pair))
    return frozenset(int(i%6<5)+int(j%6<5) for i,j in zip(*np.nonzero(a)))


def _word_nv_support(kernel,word,cache):
    values={0}
    for pair in word:
        if pair not in cache:cache[pair]=_pair_nv_support(kernel,pair)
        values={a+b for a in values for b in cache[pair]}
    # A superset is sufficient: disjoint supports prove an exact zero overlap.
    return frozenset(values)


def _union_coefficients(polys,dim,workspace_bytes,strategy):
    words=sorted(set().union(*(set(p) for p in polys)))
    size=len(words)
    coefficient_bytes=16*size*dim
    gram_bytes=16*size*size if strategy=='dense' else 0
    # Conservative charge includes component/output/outer-product temporaries.
    # Dense BLAS C†GC additionally needs conjugated C and a C-sized intermediate.
    charged=coefficient_bytes*(3 if strategy=='dense' else 1)+gram_bytes+16*(10*dim*dim+8*dim)
    if charged>workspace_bytes:
        raise MemoryError(f'union coefficient/Gram arrays need {charged} bytes, budget {workspace_bytes}')
    c=np.zeros((size,dim),complex)
    index={word:i for i,word in enumerate(words)}
    for j,poly in enumerate(polys):
        for word,value in poly.items():c[index[word],j]=value
    return words,c,dict(coefficient_matrix_bytes=coefficient_bytes,
                        retained_union_gram_bytes=gram_bytes,charged_numpy_workspace_bytes=charged)


def gram_contract(kernel,polys,*,strategy='stream',prune_nv=True,
                  workspace_bytes=16*1024**2,check_deadline=lambda:None,nv_cache=None):
    """Compute exact C†GC and counts using the caller's unchanged kernel."""
    if strategy not in ('stream','dense'):raise ValueError('strategy must be stream or dense')
    check_deadline()
    d=len(polys);counts=list(map(len,polys))
    words,c,resources=_union_coefficients(polys,d,workspace_bytes,strategy)
    cache={} if nv_cache is None else nv_cache
    sectors=[_word_nv_support(kernel,w,cache) for w in words] if prune_nv else None
    size=len(words)
    h=np.zeros((d,d),complex)
    gram=np.zeros((size,size),complex) if strategy=='dense' else None
    evaluated=skipped=0;max_diagonal_imag=0.
    for i,word in enumerate(words):
        check_deadline()
        projected=np.zeros(d,complex)
        diagonal=0j
        for j in range(i,size):
            if (evaluated+skipped)%64==0:check_deadline()
            if prune_nv and not sectors[i]&sectors[j]:
                skipped+=1
                continue
            value=kernel.overlap(word,words[j]);evaluated+=1
            if j==i:
                diagonal=value
                max_diagonal_imag=max(max_diagonal_imag,abs(value.imag))
                if abs(value.imag)>1e-10*max(1.,abs(value.real)):
                    raise ArithmeticError('non-real pair-word norm')
            if gram is not None:
                gram[i,j]=value
                if j!=i:gram[j,i]=value.conjugate()
            elif j!=i:
                projected+=value*c[j]
        if gram is None:
            contribution=np.outer(c[i].conj(),projected)
            h+=contribution+contribution.conj().T
            h+=diagonal.real*np.outer(c[i].conj(),c[i])
    if gram is not None:h=c.conj().T@gram@c
    return h,dict(original_polynomial_product_calls=sum(counts[i]*counts[j] for i in range(d) for j in range(i,d)),
                  unique_words=size,unique_upper_pairs=size*(size+1)//2,
                  evaluated_unique_overlaps=evaluated,exact_nv_zero_skips=skipped,
                  max_word_norm_imaginary=max_diagonal_imag,**resources)


def assemble_hamiltonian(basis,*,U1=.197,h1=-.0985,singlet_reduction=True,max_seconds=120,
                         strategy='stream',prune_nv=True,workspace_mib=16,memory_probe=None,
                         canonical_singlet=False,representative='zero'):
    """Return nonorthogonal H and exact-work/resource diagnostics.

    N=4 supports full modes; N=6 currently permits only singlet L=0 with the
    validated covariance reduction. Workspace bounds NumPy C/Gram/work arrays,
    not the process RSS, Python source polynomials or persistent kernel factors.
    Optional memory_probe() records actual process memory at each stage end.
    For reduced singlet L=0 only, representative='highest' uses m=l and G_+e1
    instead of m=0 and G_0, with the same exact (2l+1) and 5 multiplicities.
    """
    if basis.n!=4 and not (basis.n==6 and basis.channel=='singlet' and basis.ell==0 and singlet_reduction):
        raise ValueError('supports N=4 or N=6 singlet L=0 with covariance reduction')
    if max_seconds<=0 or workspace_mib<=0:raise ValueError('positive time/workspace budgets required')
    if representative not in ('zero','highest'):
        raise ValueError('representative must be zero or highest')
    started=time.perf_counter();deadline=started+max_seconds
    kernel=basis.engine.kernel;n=basis.n;d=basis.dim
    reduced=singlet_reduction and basis.channel=='singlet' and basis.ell==0
    if representative=='highest' and not reduced:
        raise ValueError('highest representative requires the reduced singlet L=0 calculation')
    canonical=None
    if canonical_singlet and reduced:
        from .canonical_pairs import CanonicalSingletInsertions
        canonical=CanonicalSingletInsertions(basis,representative=representative)
    matrices={name:np.zeros((d,d),complex) for name in ('density','gradient')}
    diagnostics=dict(mode='unique_pairword_Gram_'+strategy,Norb=n,U1=U1,h1=h1,
                     coupling_status='benchmark_not_criticality_claim',singlet_covariance_reduction=bool(reduced),
                     occupation_vectors_constructed=0,prune_nv=bool(prune_nv),
                     canonical_singlet_insertions=canonical is not None,
                     representative=representative if reduced else 'all_modes',
                     original_polynomial_product_call_scope='naive upper candidate Gram using this runs inserted polynomials',
                     workspace_budget_bytes=int(workspace_mib*1024**2),stages=[])
    diagnostics['analytic_modes_skipped']=[]
    nv_cache={}
    def check():
        if time.perf_counter()>deadline:
            diagnostics.update(seconds=time.perf_counter()-started,kernel=kernel.stats())
            raise AssemblyTimeout(diagnostics)
    vectors=vector_flavour_modes()
    for l in range(n):
        for m in ([l if representative=='highest' else 0] if reduced else range(-l,l+1)):
            orbital=density_mode(n,l,m);weight=2*l+1 if reduced else 1
            channels=[('density',np.eye(6),n*weight,-1)]
            if l:
                selected=[(0,vectors[0])] if representative=='highest' else [(4,vectors[-1])]
                channels += [('gradient',g,-l*(l+1)*weight*(5 if reduced else 1),a)
                             for a,g in (selected if reduced else enumerate(vectors))]
            for component,flavour,scale,flavour_index in channels:
                check();stage_started=time.perf_counter();replacements={}
                if reduced and component=='density' and l in (0,1):
                    # Fixed Ne=N: N E(O00)^dag E(O00)=N/(4 pi) times identity.
                    # l=1 density modes are total angular momentum and kill L=0.
                    if l==0:matrices['density']+=n/(4*pi)*basis.gram
                    diagnostics['analytic_modes_skipped'].append(dict(
                        component='density',l=l,m=m,fixed_Ne=n,
                        identity='N/(4*pi) times Gram' if l==0 else 'total angular momentum annihilates L=0',
                        gram_coefficient=n/(4*pi) if l==0 else 0.))
                    continue
                try:
                    if canonical is not None:
                        polys=[canonical.insert(p,orbital,flavour,component,l,m,deadline=deadline)
                               for p in basis.polynomials]
                    else:
                        polys=[insert_onebody(kernel,p,orbital,flavour,replacement_cache=replacements,deadline=deadline)
                               for p in basis.polynomials]
                except TimeoutError:
                    check();raise
                inserted=time.perf_counter()
                matrix,stage=gram_contract(kernel,polys,strategy=strategy,prune_nv=prune_nv,
                                           workspace_bytes=diagnostics['workspace_budget_bytes'],
                                           check_deadline=check,nv_cache=nv_cache)
                matrices[component]+=scale*matrix
                stage.update(component=component,l=l,m=m,flavour_index=flavour_index,
                             insertion_seconds=inserted-stage_started,
                             gram_seconds=time.perf_counter()-inserted,
                             inserted_polynomial_payload_bytes=sum(sys.getsizeof(p)+sum(
                                 sys.getsizeof(w)+sum(sys.getsizeof(x) for x in w)+sys.getsizeof(v)
                                 for w,v in p.items()) for p in polys),
                             elapsed_seconds=time.perf_counter()-started,kernel=kernel.stats())
                if memory_probe is not None:stage['process_memory_at_stage_end']=memory_probe()
                diagnostics['stages'].append(stage)
    field=basis.field_matrix();h=matrices['density']-U1*matrices['gradient']+h1*field
    herm=float(np.linalg.norm(h-h.conj().T)/max(1.,np.linalg.norm(h)))
    if herm>1e-10:raise ArithmeticError(f'non-Hermitian batched H {herm}')
    stages=diagnostics['stages']
    diagnostics.update(seconds=time.perf_counter()-started,kernel=kernel.stats(),hermiticity_error=herm,
                       canonical_pair_diagnostics=canonical.stats() if canonical is not None else {},
                       totals={key:sum(s[key] for s in stages) for key in
                               ('original_polynomial_product_calls','unique_upper_pairs',
                                'evaluated_unique_overlaps','exact_nv_zero_skips')},
                       max_numpy_workspace_bytes=max((s['charged_numpy_workspace_bytes'] for s in stages),default=0),
                       components={name:{'real':a.real.tolist(),'imag':a.imag.tolist()}
                                   for name,a in [*matrices.items(),('field',field)]})
    return h,diagnostics
