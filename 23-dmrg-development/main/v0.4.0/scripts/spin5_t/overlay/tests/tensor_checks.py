"""Small tensor identities for one-root Spin(5). No Hamiltonian diagonalization."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from spin_dmrg import charged_verify, checkpoint, davidson, sweep, truncate

STRESS = (0,0,0,-4)
CURRENT = (0,2,0,-2)


def reflected_fixture():
    """A product of local singlets. Moving two fermions by one orbital gives Lz=2."""
    occ = (0,4,2,2,2,2)
    assert sum(occ)==12 and sum((2*i-5)*a for i,a in enumerate(occ))==4
    frames = {}
    prev = STRESS
    for i in reversed(range(2,6)):
        q = (prev[0]+occ[i],0,0,prev[-1]+(2*i-5)*occ[i])
        _,dims = sweep.layout({prev:1},i,6,{q})
        assert dims[q]==1
        frames[i] = {q:np.ones((1,1))}
        prev = q
    return frames,{(0,0,0,0):np.ones((1,1,1))}


class TestSingle(unittest.TestCase):
    def test_charge(self):
        for q in (STRESS,CURRENT):
            b = sweep.boundary(q)
            self.assertEqual(b.dims,{q:1})
            np.testing.assert_equal(b.mat[q,q],np.ones((1,1,1)))
        with self.assertRaises(ValueError):
            sweep.boundary((1,1,0,0))

    def test_seed(self):
        for r in (1,2):
            v = np.asarray(davidson._initial(np.arange(9.),None,nroots=r))
            np.testing.assert_allclose(v@v.T,np.eye(r),atol=1.e-14)
        with self.assertRaises(ValueError):
            davidson._initial(np.arange(9.),np.zeros((2,9)),nroots=1)

    def test_residual_shape(self):
        x = np.zeros((1,3,3))
        b = np.zeros_like(x)
        x[0,0,0],b[0,1,1] = 1.,2.
        for roots in (1,2):
            X = {STRESS:np.repeat(x,roots,axis=0)}
            B = {STRESS:np.repeat(b,roots,axis=0)}
            left,right,info = truncate.select_pair(X,2,residual=B,extra=1)
            self.assertEqual(left[STRESS].shape,right[STRESS].shape)
            self.assertEqual(len(info["loss"]),roots)
            np.testing.assert_allclose(info["parts"],[[4.,0.,0.,0.]]*roots,atol=1.e-25)
        with self.assertRaises(ValueError):
            truncate.select({STRESS:x},2,residual={STRESS:np.repeat(b,2,axis=0)})

    def test_reflected_charge(self):
        frames,x = reflected_fixture()
        with patch.object(sweep.Sweeps,"sweep",side_effect=AssertionError):
            sites = sweep.end_sites(6,frames,x,True,boundary=STRESS)
            self.assertEqual([next(iter(s))[1] for s in sites],[2,2,2,2,4,0])
            states,target = charged_verify.state(6,frames,x,STRESS,reflect=True)
            self.assertEqual(target,(12,0,0,-4))
            self.assertEqual(len(states[0]),12)
            with self.assertRaises(ValueError):
                charged_verify.state(6,frames,x,CURRENT,reflect=True)

    def test_checkpoint(self):
        frames,x = reflected_fixture()
        ident = dict(N=6,nroots=1,single=list(STRESS))
        with TemporaryDirectory() as d:
            history = [dict(direction="left")]
            checkpoint.save(Path(d),ident,history,(False,frames,x))
            old,(rev,_,state) = checkpoint.restore(Path(d),ident,1)
            self.assertEqual(history,old)
            self.assertFalse(rev)
            for q in x:
                np.testing.assert_equal(x[q],state[q])
            with self.assertRaises(RuntimeError):
                checkpoint.restore(Path(d),dict(ident,single=list(CURRENT)),1)
            with self.assertRaises(ValueError):
                checkpoint._arrays(history,(False,frames,x),dict(ident,nroots=2))


if __name__=="__main__":
    unittest.main(verbosity=2)
