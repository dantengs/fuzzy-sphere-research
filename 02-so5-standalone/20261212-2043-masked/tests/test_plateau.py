"""Manufactured weighted chains and known exponential decays."""
import json
import unittest

import numpy as np

from frontend import analysis, plateau
from tests import test_analysis


class CorrelatorTests(unittest.TestCase):
    def setUp(self):
        self.fixture = test_analysis.OfflineAnalysis()
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.pairs = [[3,5],[2,6],[1,7],[0,8]]

    @staticmethod
    def insert(data):
        for b in analysis.BLOCKS:
            w = data[b+"_weight"][0]
            u = data[b+"_energy"][0].real/w
            cuts = np.arange(8)
            p = np.zeros((8,8),complex)
            p[:,5] = u-2j*cuts
            data[b+"_spin_one"] = w*p
            data[b+"_spin"] += w*u
            data[b+"_singlet_one"] = w*np.column_stack((u+1j*cuts,2*u-1j*cuts))
            s = data[b+"_singlet_two"]
            s[:,0,0],s[:,1,1],s[:,1,0] = w*(10+u),w*(20+u),w*99j

    def chains(self):
        return [self.fixture.chain(c,edit=self.insert,pairs=self.pairs) for c in range(3)]

    def test_paired_deletions_and_complex_connected_subtraction(self):
        cfg,curves = plateau.series(reversed(self.chains()))
        self.assertEqual(cfg["chain_id"],0)
        spin = ["phi_perp","dphi","ddphi","current_J","dJ","phi_para","tensor_T","dT"]
        self.assertEqual(list(curves),spin+["singlet_0","singlet_2"])
        for x in curves.values():
            self.assertEqual(x.shape,(4,4))
            self.assertEqual(x.dtype,np.dtype("complex128"))
        # Three blocks per chain, means 2,3,5 and unequal total weights 1:2:4.
        for r,u in enumerate([4.,26/6,22/5,8/3]):
            for j,(a,b) in enumerate(self.pairs):
                late = b-1  # sorted cuts omit 4
                for k,name in enumerate(spin):
                    expected = 8*j+k+u
                    if name=="phi_para":
                        expected -= (u-2j*late)*(u-2j*a)
                    self.assertAlmostEqual(curves[name][r,j],expected)
                self.assertAlmostEqual(curves["singlet_0"][r,j],10+u-(u+1j*late)*(u+1j*a))
                self.assertAlmostEqual(curves["singlet_2"][r,j],20+u-(2*u-1j*late)*(2*u-1j*a))

    def test_streams_and_pair_geometry(self):
        folders = self.chains()
        with self.assertRaisesRegex(ValueError,"duplicate"):
            plateau.series(folders+[folders[0]])
        with self.assertRaisesRegex(ValueError,"three chains"):
            plateau.series(folders[:2])
        inputs = [analysis._load(f) for f in folders]
        for bad in ([[4,4]],[[2,4],[4,6]],self.pairs[::-1]):
            for meta,*_ in inputs:
                meta["config"]["pairs"] = bad
            with self.assertRaisesRegex(ValueError,"centred"):
                plateau.from_inputs(inputs)


class FitTests(unittest.TestCase):
    times = [.125,.375,.875,1.]
    rules = dict(z=2,min_snr=5,max_relative_se=.1)

    def setUp(self):
        self.curve = np.exp(np.outer([-1.,-1.01,-.99,-1.],self.times)).astype(complex)

    def check(self,status,curve=None,times=None,rules=None):
        result = plateau.fit(self.times if times is None else times,
                             self.curve if curve is None else curve,
                             self.rules if rules is None else rules)
        json.dumps(result,allow_nan=False)
        self.assertEqual(result["status"],status,result)
        if status!="PASS":
            self.assertIsNone(result["gap"])
            self.assertIsNone(result["se"])
        return result

    def test_nonuniform_intervals_and_paired_fit_error(self):
        slopes = np.array([1.,1.01,1.005])
        offsets = np.array([.01,.02,.015])
        all_slopes = slopes + np.outer([0,1,-1,0],offsets)
        x = self.curve.copy()
        x[:,1:] = x[:,:1]*np.exp(-np.cumsum(all_slopes*np.diff(self.times),axis=1))
        for scale in (1.,1e-200,1e200):
            out = self.check("PASS",scale*x)
            np.testing.assert_allclose(out["effective"],slopes)
            self.assertAlmostEqual(out["gap"],slopes.mean())
            self.assertAlmostEqual(out["se"],np.sqrt(4/3)*offsets.mean())

    def test_common_slope_noise_cancels_in_contrast(self):
        # Each slope is noisy, but their paired difference is nearly exact.
        x = self.curve.copy()
        x[:,-1] *= np.exp(-.01*(self.times[-1]-self.times[-2]))
        out = self.check("NONFLAT",x)
        self.assertLess(out["contrast"]["se"],1e-13)
        self.assertGreater(min(out["effective_se"]),.01)

    def test_signal_and_precision_gates(self):
        self.check("PASS")
        self.check("LOW_SNR",rules=dict(self.rules,min_snr=1000))
        self.check("IMAGINARY_SIGNAL",self.curve+1e-3j)
        self.check("UNRESOLVED_GAP",rules=dict(self.rules,z=100))
        self.check("LARGE_RELATIVE_SE",rules=dict(self.rules,max_relative_se=.001))
        self.check("UNRESOLVED_SIGNAL_SE",np.repeat(self.curve[:1],4,axis=0))
        amplitude = np.array([1.,1.01,.99,1.])[:,None]
        self.check("UNRESOLVED_GAP_SE",amplitude*self.curve[0])
        self.check("NONPOSITIVE_EFFECTIVE_GAP",self.curve[:,::-1])
        for row in (0,2):
            for value,reason in ((0,"NONPOSITIVE_CORRELATOR"),(-1,"NONPOSITIVE_CORRELATOR"),
                                 (np.nan,"NONFINITE_CURVE"),(np.inf*1j,"NONFINITE_CURVE")):
                x = self.curve.copy()
                x[row,2] = value
                self.check(reason,x)

    def test_insufficient_or_malformed_input(self):
        self.check("INSUFFICIENT_CHAINS",self.curve[:3])
        self.check("INSUFFICIENT_TIMES",self.curve[:,:2],self.times[:2])
        self.check("INVALID_CURVE",self.curve[0])
        self.check("INVALID_CURVE",self.curve[:,:3])
        for t in ([0,.2,.3,.4],[1,2,2,3],[1,2,4,3],[1,2,3,np.inf]):
            self.check("INVALID_TIMES",times=t)
        for bad in (0,-1,True,None,np.nan,np.inf):
            self.check("INVALID_RULES",rules=dict(self.rules,z=bad))
        self.check("INVALID_RULES",rules={})


if __name__=="__main__":
    unittest.main()
