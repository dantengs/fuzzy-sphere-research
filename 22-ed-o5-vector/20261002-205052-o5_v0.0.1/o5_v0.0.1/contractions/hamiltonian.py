"""O5 Hamiltonian by onebody-inserted pair-product overlaps, without Fock kets.

The density-mode factorization retains the onebody contractions automatically:
  density = N sum_lm E(O_lm x I)^dag E(O_lm x I)
  gradient = -sum_lm,a l(l+1) E(O_lm x G_a)^dag E(O_lm x G_a).
No normally ordered term is dropped and no parent configurations are built.
"""
from __future__ import annotations
from functools import lru_cache
from math import factorial, sqrt, pi
import time
import numpy as np


@lru_cache(maxsize=4096)
def _cg(j1,m1,j2,m2,j,m):
    """Condon--Shortley coefficient, with every argument doubled."""
    if m1+m2!=m or abs(m1)>j1 or abs(m2)>j2 or abs(m)>j:
        return 0.
    if j<abs(j1-j2) or j>j1+j2 or (j1+j2+j)%2:
        return 0.
    if (j1+m1)%2 or (j2+m2)%2 or (j+m)%2:
        return 0.
    a,b,c=(j1+j2-j)//2,(j1-j2+j)//2,(-j1+j2+j)//2
    pref=sqrt((j+1)*factorial(a)*factorial(b)*factorial(c)/factorial((j1+j2+j)//2+1)
              *factorial((j1+m1)//2)*factorial((j1-m1)//2)
              *factorial((j2+m2)//2)*factorial((j2-m2)//2)
              *factorial((j+m)//2)*factorial((j-m)//2))
    aa,bb=(j1-m1)//2,(j2+m2)//2
    cc,dd=(j-j2+m1)//2,(j-j1-m2)//2
    return pref*sum((-1)**z/(factorial(z)*factorial(a-z)*factorial(aa-z)*factorial(bb-z)
                            *factorial(cc+z)*factorial(dd+z))
                    for z in range(max(0,-cc,-dd),min(a,aa,bb)+1))


def density_mode(n,l,m):
    """Orbital O_lm at R^2=N, matching FuzzifiED mom_incr=true.

    Orbital index i means m_i=i-(n-1)/2.  This is derived from the two monopole
    harmonics in GetDensityObs, not fitted from a many-body Hamiltonian.
    """
    if n<3 or not 0<=l<n or abs(m)>l:
        raise ValueError('require N>=3, 0<=l<N, |m|<=l')
    s2=n-1
    pref=_cg(s2,-s2,s2,s2,2*l,0)/sqrt(4*pi*(2*l+1))
    out=np.zeros((n,n),complex)
    for j in range(n):
        i=j+m
        if 0<=i<n:
            out[i,j]=(-1)**j*pref*_cg(s2,2*i-s2,s2,s2-2*j,2*l,2*m)
    return out


def vector_flavour_modes():
    """Unitary weight-basis recombination of the five Cartesian model vectors.

    G_+e1=|+e1><s|+|s><-e1| etc.; G_0=|0><s|+|s><0|.
    Sum_a E(G_a)^dag E(G_a) equals the Cartesian-component sum exactly.
    """
    out=[]
    for i,j in ((0,1),(1,0),(2,3),(3,2),(4,4)):
        g=np.zeros((6,6),complex);g[i,5]=1;g[5,j]=1
        out.append(g)
    return tuple(out)


def insert_onebody(kernel,poly,orbital,flavour,*,replacement_cache=None,deadline=None):
    """Apply E(orbital x flavour) to a polynomial of pair IDs.

    Each pair replacement is registered as hA+Ah.T, a sum of Kronecker terms.
    The optional replacement_cache is local to this one fixed h.
    """
    cache={} if replacement_cache is None else replacement_cache
    out={}
    for ids,coefficient in poly.items():
        for position,pair in enumerate(ids):
            if deadline is not None and time.perf_counter()>deadline:
                raise TimeoutError('full-H contraction deadline during pair insertion; incomplete matrix not returned')
            if pair not in cache:
                terms=[]
                for k,f in kernel.factors(pair):
                    for kk,ff in ((orbital@k,flavour@f),(k@orbital.T,f@flavour.T)):
                        if np.any(kk) and np.any(ff):
                            terms.append((kk,ff))
                # Exact-zero elimination is only a single-particle test.
                nonzero=terms and np.any(sum(np.kron(k,f) for k,f in terms))
                cache[pair]=kernel.register_terms(terms) if nonzero else None
            changed=cache[pair]
            if changed is not None:
                dest=tuple(sorted(ids[:position]+(changed,)+ids[position+1:]))
                out[dest]=out.get(dest,0j)+coefficient
    return {k:v for k,v in out.items() if v!=0}


def polynomial_overlap(kernel,bra,ket,*,deadline=None):
    value=0j
    count=0
    for b,cb in bra.items():
        for a,ca in ket.items():
            if count%64==0 and deadline is not None and time.perf_counter()>deadline:
                raise TimeoutError('full-H contraction deadline within polynomial; incomplete matrix not returned')
            value+=complex(cb).conjugate()*ca*kernel.overlap(b,a)
            count+=1
    return value


def assemble_hamiltonian(basis,*,U1=.197,h1=-.0985,singlet_reduction=True,max_seconds=120):
    """Return (H in the retained nonorthogonal basis, diagnostics).

    Bounded first implementation: full H for N=4 or the N=6 singlet L=0 block.
    The exact field matrix
    is already basis.field_matrix() and applies to N=6 as well. For singlet
    L=0, rotational/internal covariance reduces each mode sum to m=0/G_0
    with density multiplicity (2l+1) and gradient multiplicity 5(2l+1).
    Set singlet_reduction=False for the full mode sum.
    """
    if basis.n!=4 and not (basis.n==6 and basis.channel=='singlet' and basis.ell==0 and singlet_reduction):
        raise ValueError('bounded full-H supports N=4 or N=6 singlet L=0 with covariance reduction')
    if max_seconds<=0:
        raise ValueError('max_seconds must be positive')
    reduced=singlet_reduction and basis.channel=='singlet' and basis.ell==0
    n=basis.n;dim=basis.dim;kernel=basis.engine.kernel
    start=time.perf_counter()
    density=np.zeros((dim,dim),complex)
    gradient=np.zeros((dim,dim),complex)
    identity=np.eye(6)
    vectors=vector_flavour_modes()
    insertions=0;largest=0
    for l in range(n):
        for m in ([0] if reduced else range(-l,l+1)):
            orbital=density_mode(n,l,m)
            weight=2*l+1 if reduced else 1
            channels=[(identity,n*weight,density)]
            if l:
                channels += [(g,-l*(l+1)*weight*(5 if reduced else 1),gradient)
                             for g in ([vectors[-1]] if reduced else vectors)]
            for flavour,coefficient,target in channels:
                if time.perf_counter()-start>max_seconds:
                    raise TimeoutError('full-H contraction deadline; incomplete matrix not returned')
                replace={}
                polys=[insert_onebody(kernel,p,orbital,flavour,replacement_cache=replace,
                                      deadline=start+max_seconds)
                       for p in basis.polynomials]
                largest=max(largest,max(map(len,polys),default=0));insertions+=1
                for i in range(dim):
                    if time.perf_counter()-start>max_seconds:
                        raise TimeoutError('full-H contraction deadline; incomplete matrix not returned')
                    for j in range(i,dim):
                        value=coefficient*polynomial_overlap(kernel,polys[i],polys[j],deadline=start+max_seconds)
                        target[i,j]+=value
                        if j!=i:target[j,i]+=value.conjugate()
    field=basis.field_matrix()
    h=density-U1*gradient+h1*field
    if np.linalg.norm(h-h.conj().T)>1e-9*max(1.,np.linalg.norm(h)):
        raise ArithmeticError('Hamiltonian contraction lost Hermiticity')
    return h,dict(seconds=time.perf_counter()-start,mode='onebody_mode_Gram_contractions',
                  Norb=n,U1=U1,h1=h1,coupling_status='benchmark_not_criticality_claim',
                  singlet_covariance_reduction=bool(reduced),onebody_insertions=insertions,
                  largest_inserted_polynomial=largest,occupation_vectors_constructed=0,
                  kernel=kernel.stats(),components={name:{'real':a.real.tolist(),'imag':a.imag.tolist()}
                         for name,a in [('density',density),('gradient',gradient),('field',field)]})
