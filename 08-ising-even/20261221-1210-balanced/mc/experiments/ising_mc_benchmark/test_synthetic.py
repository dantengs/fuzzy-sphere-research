"""Synthetic exterior-algebra checks. No benchmark point or field draws."""
import unittest
from itertools import combinations
import numpy as np
from physics import measure


def wedge(x):
    n = x.shape[1]
    return {idx: np.linalg.det(x[list(idx)]) for idx in combinations(range(2*n), n)}


def annihilate(state, i):
    return {tuple(j for j in idx if j != i): (-1)**idx.index(i)*v
            for idx,v in state.items() if i in idx}


def inner(x, y):
    return sum(v.conjugate()*y.get(idx, 0) for idx,v in x.items())


def oracle(l, r, t, pairs):
    l, r = wedge(l), wedge(r)
    n = t.shape[0]//2
    def images(x):
        first = [annihilate(x,i) for i in range(2*n)]
        second = [[annihilate(first[2*i],2*j+1) for j in range(n)] for i in range(n)]
        return first, second
    a, aa = images(l)
    b, bb = images(r)
    k = sum(t[i,j]*inner(a[i],b[j]) for i,j in np.ndindex(t.shape))
    v = np.einsum('rab,rij->abij',pairs,pairs)
    k += sum(v[i,j,p,q]*inner(aa[i][j],bb[p][q]) for i,j,p,q in np.ndindex(v.shape))
    return inner(l,r), k


class Synthetic(unittest.TestCase):
    def compare(self,l,r,t,pairs,q):
        ref = np.empty((len(l),2,len(q),len(q)),complex)
        for b,i,j in np.ndindex(len(l),len(q),len(q)):
            ref[b,:,i,j] = oracle(l[b,i],r[b,j],t,pairs)
        np.testing.assert_allclose(measure(l,r,t,pairs,q), q.T@ref@q, rtol=2e-11,atol=2e-11)
        return ref

    def test_complex_batches(self):
        rng = np.random.default_rng(32016)
        for n in (2,3,4):
            def noise(shape):
                return (rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2*n)
            self.compare(noise((2,3,2*n,n)),noise((2,3,2*n,n)),noise((2*n,2*n)),
                         rng.normal(size=(3,n,n)),rng.normal(size=(3,2)))

    def test_singular_overlap(self):
        rng = np.random.default_rng(32017)
        l = np.eye(8)[:,[0,1,4,5]].astype(complex)
        r = np.stack([np.eye(8)[:,inds] for inds in
                      ([2,1,4,5],[2,3,4,5],[2,3,6,5],[2,3,6,7])]).astype(complex)
        ref = self.compare(np.tile(l,(4,1,1,1)), r[:,None],rng.normal(size=(8,8)),
                           rng.normal(size=(3,4,4)),np.eye(1))
        self.assertTrue(np.all(ref[:,0]==0))
        self.assertTrue(np.all(abs(ref[:2,1])>0))
        self.assertTrue(np.all(ref[2:,1]==0))


    def test_signed_random_tensor(self):
        # Unrelated exchange-symmetric two-mode tensor. Its trace direction
        # decouples and the traceless coordinate matrix has mixed signs.
        from physics import channels
        rng = np.random.default_rng(32018)
        a,b,c = rng.uniform(.1,.3,3)
        pairs = np.array([a*np.eye(2),b*np.diag([1.,-1.]),c*np.array([[0,1],[-1,0]])])
        u,v,scalar = channels(pairs)
        self.assertTrue(scalar>0)
        self.assertTrue(np.any(np.linalg.norm(u-v,axis=(1,2))>1e-8))

    def test_joint_errors_and_final_rows(self):
        import csv
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        import benchmark
        from estimates import analyze
        rng = np.random.default_rng(32019)
        blocks = np.zeros((64,2,4,4),complex)
        blocks[:,0] = np.eye(4)
        noise = rng.normal(size=(64,4))*.01
        noise[:,1] = 2*noise[:,0]
        blocks[:,1] = (noise+np.arange(4))[:,:,None]*np.eye(4)
        r = analyze(blocks,np.ones((64,4)))
        self.assertAlmostEqual(r['se'][5],noise[:,0].std(ddof=1)/8)
        self.assertAlmostEqual(r['cov'][0,1],2*r['cov'][0,0])
        with tempfile.TemporaryDirectory() as tmp, patch.multiple(
                benchmark,BATCH={4:2},inputs=lambda n,p:(n,p,0.,0.,0.),
                projectors=lambda *args:None,channels=lambda p:None,
                boundaries=lambda n:(None,None)), patch.object(
                benchmark,'sample',side_effect=[r,ArithmeticError(),r,r]):
            folder = Path(tmp)
            benchmark.point(4,0,folder,'synthetic')
            benchmark.combine(4,folder)
            with (folder/'levels.csv').open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows),9*4*4)
            self.assertEqual(rows[1]['gap_status'],'resolved')
            self.assertEqual(rows[4]['gap_status'],'unavailable')
            self.assertIn('ArithmeticError',rows[4]['mc_issues'])
            self.assertEqual(rows[-1]['mc_issues'],'no final row')
            with np.load(folder/'p0.npz') as z:
                np.testing.assert_allclose(z['g3_cov'],r['cov'])
                self.assertNotIn('g1_cov',z)


if __name__ == '__main__':
    unittest.main()
