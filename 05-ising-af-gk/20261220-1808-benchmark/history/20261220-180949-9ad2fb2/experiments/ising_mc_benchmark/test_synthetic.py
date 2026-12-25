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


if __name__ == '__main__':
    unittest.main()
