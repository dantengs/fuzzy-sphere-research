"""Deterministic Gauss-Hermite test of the interacting HS transfer order."""
from itertools import combinations, product
import unittest
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.linalg import expm
from dqcp_v2 import ed, model, propagator


class GaussianTransferOrderTests(unittest.TestCase):
    def test_n2_gaussian_average_has_local_second_order_error(self):
        n=2
        up=(0,1,4,5); down=(2,3,6,7)
        full=tuple(sorted(sum(1<<i for i in a+b) for a in combinations(up,2) for b in combinations(down,2)))
        source,_,_=ed.contact_terms(n,0); where={b:i for i,b in enumerate(full)}
        indices=[where[b] for b in source]
        vertices=model.density_vertices(n)
        x,w=hermgauss(3);x=x*np.sqrt(2);w=w/np.sqrt(np.pi)
        nodes=np.array(list(product(range(3),repeat=4)))
        coords=x[nodes];weights=np.prod(w[nodes],axis=1)
        eigens={}
        for c in range(4):
            ops=[]
            for vertex in vertices:
                q=ed.one_body_matrix(full,full,np.kron(vertex,np.kron(np.eye(2),propagator.PAULI[c]))).toarray()
                if c==0:q=q-2*np.trace(vertex)*np.eye(len(full))
                ops.append(q)
            matrices=np.einsum('sa,aij->sij',coords,np.asarray(ops))
            eigens[c]=np.linalg.eigh(matrices)
        for g in (0.,1.):
            _,h=ed.hamiltonian(n,g)
            errors=[]
            for dt in (.008,.004,.002):
                p=propagator.Strang2Sym(n,g,dt);transfer=np.eye(len(full),dtype=complex)
                for c,stage_dt in zip(p.stages,p.stage_dt):
                    vals,vec=eigens[c];scale=np.sqrt(complex(-2*stage_dt*p.couplings[c]))
                    average=np.einsum('s,sik,sk,sjk->ij',weights,vec,np.exp(scale*vals),vec.conj(),optimize=True)
                    transfer=transfer@average
                reference=expm(-dt*(h.toarray()-6*np.eye(len(source))))
                errors.append(np.linalg.norm(transfer[np.ix_(indices,indices)]-reference))
            self.assertGreater(errors[-1],1e-8)
            for coarse,fine in zip(errors,errors[1:]):
                self.assertGreater(coarse/fine,3.6,(g,errors))
                self.assertLess(coarse/fine,4.5,(g,errors))


if __name__=='__main__':unittest.main()
