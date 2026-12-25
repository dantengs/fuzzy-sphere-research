"""Nonphysical algebra only. No model calls or path sampling."""
from unittest import TestCase, main
import numpy as np
from pqmc import reweight, ratios, estimate, inefficiency


class Synthetic(TestCase):
    def test_complex_change_of_measure(self):
        rng = np.random.default_rng(813)
        x = rng.normal(size=(7,2,4,4))+1j*rng.normal(size=(7,2,4,4))
        x[:,0] += 2*np.eye(4)
        x[0,0,0,0] = -1+2j
        base = np.arange(1.,8.)
        base /= base.sum()
        lw,y = zip(*(reweight(a,3.) for a in x))
        prob = base*np.exp(lw)
        z = prob.sum()
        prob /= z
        actual = np.einsum('a,aijk->ijk',prob,y)
        exact = np.einsum('a,aijk->ijk',base,x)
        np.testing.assert_allclose(z*actual,exact)
        mass = np.einsum('a,ai->i',base,abs(x[:,0].diagonal(axis1=1,axis2=2)))
        np.testing.assert_allclose(ratios(actual,mass/z),ratios(exact,mass))

    def test_block_ratios(self):
        rng = np.random.default_rng(814)
        x = rng.normal(size=(4096,2,4,4))+1j*rng.normal(size=(4096,2,4,4))
        x[:,0] += 2*np.eye(4)
        r = estimate(x,rng.normal(size=len(x)))
        self.assertAlmostEqual(r['value'][12:28].reshape(4,4).trace(),1)
        blocks = x.reshape(32,128,2,4,4).mean(1)
        loo = (blocks.sum(0)-blocks).real.diagonal(axis1=2,axis2=3)
        e = loo[:,1]/loo[:,0]
        self.assertAlmostEqual(r['se'][5],np.std(e[:,1]-e[:,0])*np.sqrt(31))

    def test_autocorrelation(self):
        rng = np.random.default_rng(815)
        y = rng.normal(size=4096)
        self.assertGreater(inefficiency(np.repeat(y[:512],8)[:,None])[0],
                           inefficiency(y[:,None])[0])


if __name__ == '__main__':
    main()
