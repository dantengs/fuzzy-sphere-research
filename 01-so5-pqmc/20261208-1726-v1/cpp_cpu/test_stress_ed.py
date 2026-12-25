"""Interacting finite-projection ED rotation oracle for the pair-stress matrix.

All many-body operators are sparse fixed-(N_up,N_down,Q12,Lz) sector maps.
No dense many-body Hamiltonian or production result files are used.
"""
from itertools import combinations
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cpp_cpu.test_stress_wick import tensor_matrices
from so5_sphere_qmc.correlators import build_pair_wavefunctions
from so5_sphere_qmc.ed import _remove_pair
from so5_sphere_qmc.model import _max_spin_coefficient


def sector_basis(n, M):
    one_spin=[]
    for slots in combinations(range(2*n),n):
        one_spin.append((sum(s%2==0 for s in slots),sum(s//2 for s in slots),
            sum(1 << (4*(s//2)+s%2) for s in slots)))
    return tuple(sorted(u|(d<<2) for vu,lu,u in one_spin for vd,ld,d in one_spin
        if vu+vd==n and lu+ld==n*(n-1)+M))


def annihilator_data(states, terms, residuals):
    rows,cols,data=[],[],[]
    for i,j,weight in terms:
        occupied=(1<<i)|(1<<j)
        for column,bits in enumerate(states):
            if bits & occupied == occupied:
                residual,sign=_remove_pair(bits,i,j)
                rows.append(residuals.setdefault(residual,len(residuals)))
                cols.append(column)
                data.append(weight*sign)
    return rows,cols,data


def to_sparse(data, shape):
    rows,cols,weights=data
    return sparse.coo_matrix((weights,(rows,cols)),shape=shape).tocsr()


def interacting_hamiltonian(states,n,g):
    """Contact density minus g times symplectic pairing, without Lz=0 restriction."""
    dim=len(states)
    h=sparse.csr_matrix((dim,dim))
    for orbital_sum in range(2*n-1):
        residuals={}
        parts={}
        for f1,f2 in combinations(range(4),2):
            terms=[(4*a+f1,4*(orbital_sum-a)+f2,_max_spin_coefficient(n,a,orbital_sum-a))
                for a in range(max(0,orbital_sum-n+1),min(n-1,orbital_sum)+1)]
            parts[f1,f2]=annihilator_data(states,terms,residuals)
        pair=sparse.csr_matrix((len(residuals),dim))
        for flavors,data in parts.items():
            factor=to_sparse(data,pair.shape)
            h+=2*(factor.T@factor)
            if flavors in ((0,3),(1,2)):
                pair+=factor
        h-=g*(pair.T@pair)
    return h


class InteractingStressOracle:
    def __init__(self,n,g):
        self.n=n
        self.states={M:sector_basis(n,M) for M in range(-2,3)}
        self.h={M:interacting_hamiltonian(states,n,g) for M,states in self.states.items()}
        # Trial is an orbital singlet; use a common energy shift in every sector.
        bits=sum((1<<(4*m))|(1<<(4*m+3)) for m in range(n))
        self.trial=np.zeros(len(self.states[0]))
        self.trial[self.states[0].index(bits)]=1.
        shift=float(self.trial@(self.h[0]@self.trial))
        self.h={M:h-shift*sparse.eye(h.shape[0],format="csr") for M,h in self.h.items()}
        v0,v2,_,_=build_pair_wavefunctions(n)
        modes=(v0,v2) if n>=4 else (v0,)
        self.ops={M:[] for M in range(-2,3)}
        for k,radial_modes in enumerate(modes):
            residuals={}
            raw={}
            for M,states in self.states.items():
                raw[M]=[]
                for _,_,_,wave in radial_modes:
                    terms=[(4*int(a)+f1,4*int(b)+f2,float(wave[a,b]))
                        for a,b in zip(*np.nonzero(wave)) for f1,f2 in ((0,3),(1,2))]
                    raw[M].append(annihilator_data(states,terms,residuals))
            factors={M:[to_sparse(d,(len(residuals),len(self.states[M]))) for d in data]
                for M,data in raw.items()}
            for M,tensor in tensor_matrices(n-1-2*k).items():
                op=sparse.csr_matrix((len(self.states[M]),len(self.states[0])))
                for q,p in zip(*np.nonzero(tensor)):
                    op+=tensor[q,p]*(factors[M][q].T@factors[0][p])
                self.ops[M].append(op)

    def propagate(self,M,vector,time):
        return expm_multiply(-time*self.h[M],vector)

    def measure(self,theta,t1,t2):
        right=self.propagate(0,self.trial,t1)
        left=self.propagate(0,self.trial,theta-t2)
        denominator=float(self.trial@self.propagate(0,self.trial,theta))
        matrices={}
        one_points={}
        zero_index={bits:i for i,bits in enumerate(self.states[0])}
        for M,ops in self.ops.items():
            early=np.column_stack([op@right for op in ops])
            late=np.column_stack([op@left for op in ops])
            matrices[M]=late.T@self.propagate(M,early,t2-t1)/denominator
            one_points[M]=[]
            for time in (t1,t2):
                ket=self.propagate(0,self.trial,time)
                bra=self.propagate(0,self.trial,theta-time)
                # Exact overlap of sector bases: M != 0 vanishes by selection.
                projected_bra=np.array([bra[zero_index[b]] if b in zero_index else 0.
                    for b in self.states[M]])
                one_points[M].append([projected_bra@(op@ket)/denominator for op in ops])
        return matrices,one_points


class StressInteractingEDTests(unittest.TestCase):
    def test_finite_theta_each_m_matrix_and_zero_one_points(self):
        from so5_sphere_qmc.ed import _contact_terms
        for n in (2,3,4,5):
            g=.61+.03*n
            oracle=InteractingStressOracle(n,g)
            # Audit the independent arbitrary-M builder against established ED at M=0.
            states,den,pair=_contact_terms(n)
            self.assertEqual(tuple(states),oracle.states[0])
            expected=den-g*pair
            shift=float(oracle.trial@(expected@oracle.trial))
            diff=oracle.h[0]-(expected-shift*sparse.eye(len(states),format="csr"))
            self.assertLess(float(np.max(np.abs(diff.data),initial=0)),2e-13)
            self.assertGreater(np.linalg.norm(expected@oracle.trial-shift*oracle.trial),.01)
            for t1,t2 in ((.22,.48),(.11,.43)):
                with self.subTest(n=n,g=g,t1=t1,t2=t2):
                    matrices,means=oracle.measure(.70,t1,t2)
                    self.assertGreater(np.linalg.norm(matrices[0]),1e-6)
                    for M in range(-2,3):
                        np.testing.assert_allclose(matrices[M],matrices[0],rtol=0,atol=1e-12)
                        np.testing.assert_allclose(means[M],0,rtol=0,atol=1e-12)


if __name__=="__main__":
    unittest.main()
