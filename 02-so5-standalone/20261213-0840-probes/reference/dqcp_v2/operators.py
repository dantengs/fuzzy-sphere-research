"""Explicit operator metadata and LLL singlet-pair orbital wavefunctions.

Quantum numbers on a specification are claims until independently verified.
Many-body Casimir and raw particle-hole parity are constructed in ed.py;
physical Tcc parity additionally depends on vacuum phase and orbital L.
"""
from dataclasses import dataclass
from functools import lru_cache
from typing import Protocol
import numpy as np
from .model import _check_n, contact_cg


@dataclass(frozen=True)
class OperatorSpec:
    name: str
    body_rank: int
    spin_L: int
    casimir: float
    parity: int
    normalization: str
    verified: bool = False

    def __post_init__(self):
        if self.body_rank not in (1,2) or self.spin_L < 0 or self.parity not in (-1,1):
            raise ValueError("invalid operator metadata")


class OperatorPlugin(Protocol):
    """Future evaluators must expose sector mapping and contraction metadata."""
    spec: OperatorSpec
    def matrix(self, n: int, source_basis: tuple, target_basis: tuple): ...


@lru_cache(maxsize=256)
def pair_modes(n, relative):
    """Normalized symmetric Hahn modes for any nonnegative even relative angular momentum < N.

    Returns read-only matrices A_M[a,b], ordered by total orbital index a+b.
    Uses a Stieltjes u^2 recurrence + 2-pass Gram-Schmidt so higher relative
    angular momenta (V6, V8, V10, ...) remain orthonormal to machine precision.
    """
    n=_check_n(n)
    if isinstance(relative,bool) or not isinstance(relative,(int,np.integer)) or relative<0 or (relative%2)!=0 or relative>=n:
        raise ValueError("relative must be a nonnegative even integer less than N")
    relative=int(relative)
    result=[]
    for total in range(relative,2*n-1-relative):
        a=np.arange(max(0,total-n+1),min(n-1,total)+1)
        b=total-a
        w=np.array([contact_cg(n,int(i),int(j)) for i,j in zip(a,b)])
        w/=np.linalg.norm(w)
        modes=[w]
        u2=((a-b)/max(1.,float(n)))**2
        for _step in range(1,relative//2+1):
            candidate=u2*modes[-1]
            for _ in range(2):
                for old in modes:
                    candidate-=np.dot(old,candidate)*old
            norm=np.linalg.norm(candidate)
            if norm < 1e-14:
                raise ArithmeticError("pair mode cannot be resolved")
            modes.append(candidate/norm)
        q=modes[-1]
        if q[-1]<0:q=-q
        matrix=np.zeros((n,n),float)
        matrix[a,b]=q
        matrix.setflags(write=False)
        result.append(matrix)
    return tuple(result)


def resolve_singlet_relatives(n, relatives=None):
    """Resolve singlet relative angular momentum tuple for orbital count N.

    - relatives is None: historical (0, 2, 4) filtered by k < N
    - relatives == 'ir_auto': includes V0, V2, V4, V6 (for N>=7) plus scaled
      macroscopic chord modes 2*floor(N/4), 2*floor(3N/8) for large N
    - iterable of ints: validated strictly ascending nonnegative even ints < N
    """
    n=_check_n(n)
    if relatives is None:
        return tuple(k for k in (0,2,4) if k<n)
    if relatives=='ir_auto':
        cand={0,2,4,6,2*(n//4),2*((3*n)//8)}
        return tuple(sorted(k for k in cand if 0<=k<n and k%2==0))
    rels=tuple(int(k) for k in relatives)
    if not rels or len(set(rels))!=len(rels) or any(isinstance(k,bool) or k<0 or k%2!=0 or k>=n for k in relatives):
        raise ValueError("relatives must be unique nonnegative even integers < N")
    return rels


@lru_cache(maxsize=128)
def pair_antidiagonal_table(n, relatives=None):
    """Precomputed contiguous antidiagonal weights w_anti[group, s, a] for fast Wick kernels."""
    n=_check_n(n)
    rels=resolve_singlet_relatives(n,relatives)
    n_s=2*n-1
    w_anti=np.zeros((len(rels),n_s,n),dtype=np.float64)
    for g_idx,k in enumerate(rels):
        modes=pair_modes(n,k)
        for m_i,s in enumerate(range(k,2*n-1-k)):
            mat=modes[m_i]
            a_lo=max(0,s-n+1)
            a_hi=min(n-1,s)
            a_sub=np.arange(a_lo,a_hi+1)
            w_anti[g_idx,s,a_sub]=mat[a_sub,s-a_sub]
    rels_arr=np.asarray(rels,dtype=np.int64)
    w_anti.setflags(write=False)
    rels_arr.setflags(write=False)
    return rels,w_anti,rels_arr


def singlet_specs(n, *, relatives=None):
    rels=resolve_singlet_relatives(n,relatives)
    return tuple(OperatorSpec(f"V{k}",2,0,0.0,1,"sum_M P_M^dagger P_M")
                 for k in rels)


@lru_cache(maxsize=64)
def orbital_generators(n):
    """One-particle Lz,L+ in ascending m=-s,...,+s orbital convention."""
    n=_check_n(n)
    m=np.arange(n)-(n-1)/2
    plus=np.zeros((n,n),complex)
    for a in range(n-1):
        plus[a+1,a]=np.sqrt((n-1-a)*(a+1))
    lz=np.diag(m).astype(complex)
    lz.setflags(write=False);plus.setflags(write=False)
    return lz,plus


@lru_cache(maxsize=1)
def so5_fundamental_generators():
    """Hermitian sp(4) generators, Tr(T_a T_b)=delta_ab/2.

    The preserved antisymmetric pairing has Omega[0,3]=Omega[1,2]=1.
    Its normalization gives spinor Casimir sum_a T_a^2=5/4 I. This is
    only the fundamental representation, not a many-body C2 classifier.
    """
    sigma=(np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
    hermitian=[np.kron(a,b)/2 for a in sigma for b in sigma]
    omega=np.zeros((4,4),complex)
    omega[0,3]=omega[1,2]=1
    omega[3,0]=omega[2,1]=-1
    constraints=[]
    for h in hermitian:
        z=h@omega+omega@h.T
        constraints.append(np.concatenate((z.real.ravel(),z.imag.ravel())))
    _,singular,vh=np.linalg.svd(np.array(constraints).T,full_matrices=True)
    rank=np.count_nonzero(singular>1e-12)
    generators=np.array([sum(x*h for x,h in zip(row,hermitian))/np.sqrt(2)
                         for row in vh[rank:]])
    generators.setflags(write=False)
    return generators


@lru_cache(maxsize=256)
def spherical_harmonic(n,ell,m=0):
    """LLL Y_lm/Y_00 matrix for ell<=2, with standard ladder phases."""
    n=_check_n(n)
    if isinstance(ell,bool) or not isinstance(ell,int) or not 0<=ell<=min(2,n-1) or not isinstance(m,int) or abs(m)>ell:
        raise ValueError('require 0<=ell<=min(2,N-1), |m|<=ell')
    s=(n-1)/2;z=np.arange(n)-s
    if ell==0:w=np.ones(n)
    elif ell==1:w=np.sqrt(3)*z/(s+1)
    else:w=np.sqrt(5)*(3*z*z-s*(s+1))/((s+1)*(2*s+3))
    matrix=np.diag(w).astype(complex);_,lp=orbital_generators(n)
    for k in range(abs(m)):
        matrix=(lp@matrix-matrix@lp)/np.sqrt(ell*(ell+1)-k*(k+1))
    out=(-1)**abs(m)*matrix.conj().T if m<0 else matrix
    out.setflags(write=False)
    return out


def one_body_channel(n,name,*,m=0,spin_direction=1):
    """Single-particle 4N x 4N matrix; spin-flip names use a +/- component.

    Normalization is Y_lm/Y_00 and a unit coefficient for spin raising.
    The matrices are operator specifications; they do not certify correlators.
    """
    definitions={'phi_perp':(0,2,-1,'flip_z'), 'dphi':(1,2,-1,'flip_z'),
                 'ddphi':(2,2,-1,'flip_z'),'current_J':(1,3,1,'flip_id'),
                 'dJ':(2,3,1,'flip_id'),'phi_para':(0,2,-1,'diag_z'),
                 'dphi_para':(1,2,-1,'diag_z')}
    if name not in definitions:raise ValueError('unknown one-body channel')
    ell,c2,parity,kind=definitions[name]
    if spin_direction not in (-1,1):raise ValueError('spin direction must be +/-1')
    plus=np.array([[0,1],[0,0]],complex)
    spin=(plus if spin_direction==1 else plus.T) if kind.startswith('flip') else np.diag([1.,-1.])
    valley=np.eye(2) if kind=='flip_id' else np.diag([1.,-1.])
    mat=np.kron(spherical_harmonic(n,ell,m),np.kron(spin,valley))
    return OperatorSpec(name,1,ell,float(c2),parity,'Y_lm/Y_00, unit spin-flip'),mat


def sector_channel(n,name,*,spin_direction=1):
    """M=0 ED source-to-target map for one-body and T,dT channels."""
    from . import ed
    if spin_direction not in (-1,1):raise ValueError('spin direction must be +/-1')
    source=ed.sector_basis(n,0)
    if name in ('tensor_T','dT'):
        mid=ed.sector_basis(n,spin_direction);target=ed.sector_basis(n,2*spin_direction)
        _,phi0=one_body_channel(n,'phi_perp',spin_direction=spin_direction)
        _,early=one_body_channel(n,'phi_perp' if name=='tensor_T' else 'dphi',spin_direction=spin_direction)
        op=ed.one_body_matrix(mid,target,phi0)@ed.one_body_matrix(source,mid,early)
        return OperatorSpec(name,2,0 if name=='tensor_T' else 1,5.,1,'ordered spin-raising bilinear product'),op
    spec,mat=one_body_channel(n,name,spin_direction=spin_direction)
    delta=0 if name in ('phi_para','dphi_para') else spin_direction
    return spec,ed.one_body_matrix(source,ed.sector_basis(n,delta),mat)
