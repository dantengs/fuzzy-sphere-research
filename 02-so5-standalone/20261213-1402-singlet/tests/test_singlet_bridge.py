import unittest
import numpy as np
from validation.singlet_bridge import band, centered, ratio
from validation.singlet_balance import balance


class SingletInfluence(unittest.TestCase):
    def test_low_high_keep_common_mean(self):
        rng = np.random.default_rng(102)
        w = rng.uniform(.01,1,(9,17))
        t,x,y = rng.normal(size=(3,9,17))+1j*rng.normal(size=(3,9,17))
        r = balance(w,t,x,y)
        samples = []
        for j in range(-1,9):
            use = np.arange(9)!=j
            a = w[use]
            u,_ = centered(a,t[use],x[use],y[use])
            samples.append([u.sum(),u[a<.5].sum(),u[a>=.5].sum()])
        np.testing.assert_allclose([r['c'],r['below'],r['above']],samples[0])
        np.testing.assert_allclose([r['se'],r['below_se'],r['above_se']],
                                   np.std(samples[1:],axis=0)*np.sqrt(8))

    def test_centered_signed_mass(self):
        rng = np.random.default_rng(123)
        w = rng.uniform(.1,1,(4,7))
        x,y,z = rng.normal(size=(3,4,7))+1j*rng.normal(size=(3,4,7))
        def est(a):
            def mean(v):
                return (a*v).sum()/a.sum()
            return (mean(z)-mean(x)*mean(y)).real
        mass,h = centered(w,z,x,y)
        self.assertAlmostEqual(mass.sum(),est(w))
        self.assertAlmostEqual(h.sum(),0)
        d = np.zeros_like(w)
        d[2,1] = 1.e-5
        self.assertAlmostEqual((est(w*(1+d))-est(w*(1-d)))/2.e-5,h[2,1],places=9)

    def test_reweight(self):
        w = np.array([.04,.1,.3,.9])
        h = np.array([-4.,1.,1.,2.])
        a = np.ones(4)/4
        for new in [0,.25,4]:
            q = a*(w+new/.25*(1-w))
            q /= q.sum()
            expected = (q*(a*h/q)**2).sum()/(a*h*h).sum()
            self.assertAlmostEqual(ratio(w,h,.25,new),expected)
        self.assertIsNone(ratio(w,h,0,4))
        np.testing.assert_array_equal(band(np.array([1.e-10,.001,.01,.1,.5,.9,1])),[0,1,2,3,4,5,5])
