"""Manufactured two-state matrices. These tests use no external spectrum."""
import json
import unittest

import numpy as np
from scipy.linalg import eigh

from frontend.variational import analyze


class VariationalTests(unittest.TestCase):
    times = np.array([.1,.2,.3,.5,.8,1.2])
    window = [1,2,3]

    def group(self, prefix, slopes):
        w = np.arange(1.,len(slopes)+1)
        # Off-diagonal phases make transposing the late and early legs visible.
        z = np.array([[1.,1.],[.5j,-2j]])
        decay = np.exp(-self.times[:,None]*[1.,3.])
        decay = decay * np.exp(-np.outer(slopes,self.times))[:,:,None]
        c = (z*decay[:,:,None,:]) @ z.conj().T
        return dict(numerator=w[:,None,None,None]*c,weight=w,
                    streams=[prefix+str(i) for i in range(len(w))])

    def setUp(self):
        self.a = self.group("train",[0.,.01,-.01,.005])
        self.b = self.group("held",[.003,-.002,.008,.004,.01])

    def run_analysis(self, **kwargs):
        out = analyze(self.a,self.b,self.times,0,2,self.window,**kwargs)
        json.dumps(out,allow_nan=False)
        return out

    def test_two_state_isolation_and_held_out_signal(self):
        self.a = self.group("train",[0,0,0])
        self.b = self.group("held",[0,0,0])
        self.b["numerator"] *= 1+.02j
        result = self.run_analysis()
        opt = result["optimized"]
        self.assertAlmostEqual(opt["original"]["value"],1.)
        self.assertAlmostEqual(opt["shift_drift"]["value"],0.)
        self.assertAlmostEqual(opt["tail"]["value"],1.)
        self.assertGreater(result["baseline"]["original"]["value"],1.4)
        np.testing.assert_allclose(opt["imag"],.02*np.array(opt["signal"]))
        self.assertEqual(result["reason"],"UNRESOLVED_ERROR")

    def test_separate_jackknives_with_retraining_and_paired_contrasts(self):
        # Vary the training overlap. Rotate held-out states so first order
        # changes of the learned vector matter for the held-out slope.
        self.a["numerator"][:,2,0,0] += [-.04,.04,.02,-.02]
        overlap = np.linspace(.5,.7,5)[:,None]
        self.b["numerator"][:,:,0,1] *= overlap
        self.b["numerator"][:,:,1,0] *= overlap

        def pool(group, drop):
            keep = np.arange(len(group["weight"]))!=drop
            return group["numerator"][keep].sum(axis=0)/group["weight"][keep].sum()

        def independent(train=-1, held=-1):
            a,b = pool(self.a,train),pool(self.b,held)
            v = eigh(a[2],a[0])[1][:,-1]
            def drift(signal):
                m = -np.diff(np.log(signal.real))/np.diff(self.times)
                return m[3]-m[1:3].mean()
            opt = drift(v.conj() @ b @ v)
            return np.array([opt,opt-drift(b[:,0,0])])

        def variance(rows):
            return (len(rows)-1)*np.var(rows,axis=0)
        train_var = variance([independent(train=i) for i in range(4)])
        held_var = variance([independent(held=i) for i in range(5)])
        self.assertGreater(min(train_var),1e-10)
        self.assertGreater(min(held_var),1e-15)
        result = self.run_analysis()
        for i,key in enumerate(("optimized","optimized_minus_baseline")):
            delta = result[key]["tail_drift"]
            self.assertAlmostEqual(delta["value"],independent()[i])
            self.assertAlmostEqual(delta["se"],np.sqrt(train_var[i]+held_var[i]))

    def test_metric_rank_and_degenerate_mode_veto(self):
        self.a["numerator"][:,2] = self.a["numerator"][:,0]
        self.assertEqual(self.run_analysis()["reason"],"UNRESOLVED_MODE")
        # The central metric has rank two but dropping the last chain
        # removes all support for the second operator.
        self.a["numerator"][:-1,0] = np.ones((2,2))
        out = self.run_analysis()
        self.assertEqual(out["reason"],"UNRESOLVED_METRIC")
        self.assertEqual(out["training"]["metric_rank"],2)
        self.assertEqual(out["training"]["min_rank"],1)
        self.assertIn("baseline",out)
        self.assertNotIn("optimized",out)

    def test_validation_gates_include_the_first_interval_after_the_window(self):
        rules = dict(min_snr=3,z=3,max_relative_se=.1)
        self.assertEqual(self.run_analysis()["status"],"DIAGNOSTIC")
        self.assertEqual(self.run_analysis(rules=rules)["status"],"CONSISTENT")
        self.b["numerator"][:,4] *= 1+.01j
        self.assertEqual(self.run_analysis(rules=rules)["reason"],"IMAGINARY_SIGNAL")
        self.b["numerator"][:,4] *= -1
        self.assertEqual(self.run_analysis()["reason"],"NONPOSITIVE_CORRELATOR")

    def test_anticorrelated_slopes_cannot_hide_a_resolved_tail_drift(self):
        times = np.arange(1,6)*.08

        def group(start, held=False):
            rows = []
            for u in np.linspace(-.25,.25,6):
                slopes = [1.14+1.02*u,1.06-u,1+.02*u,1+.02*u] if held else [1+u]*4
                c = np.exp(-.08*np.r_[1+u,np.cumsum(slopes)+1+u])
                rows.append([np.diag([x,y]) for x,y in zip(c,np.exp(-2*times))])
            return dict(numerator=np.stack(rows),weight=np.ones(6),streams=np.arange(start,start+6))

        result = analyze(group(0),group(20,True),times,0,1,[0,1,2],
                         rules=dict(z=2.5,min_snr=3,max_relative_se=.35))
        drift = result["optimized"]["tail_drift"]
        self.assertGreater(abs(drift["value"]),100*drift["se"])
        self.assertEqual(result["status"],"UNRESOLVED")
        self.assertEqual(result["reason"],"TAIL_DRIFT")

    def test_indefinite_metric_and_lost_projected_signal(self):
        # The late measurement contains only the state projected away.
        z = np.array([1.,-2j])
        self.b["numerator"][:,4] = np.outer(z,z.conj())
        self.assertEqual(self.run_analysis()["reason"],"CANCELLATION")
        self.a["numerator"][:,0] = [[1,2],[2,1]]
        out = self.run_analysis()
        self.assertEqual(out["training"]["metric_rank"],2)
        self.assertEqual(out["reason"],"INDEFINITE_METRIC")

    def test_reject_malformed_and_overlapping_streams(self):
        for win in ([1,3,4],[2,3,4,5],[0,1]):
            with self.assertRaises(ValueError):
                analyze(self.a,self.b,self.times,0,2,win)
        self.a["weight"][1] = 0
        with self.assertRaises(ValueError):
            self.run_analysis()
        self.a["weight"][1] = 2
        self.b["streams"][0] = self.a["streams"][2]
        with self.assertRaisesRegex(ValueError,"duplicate"):
            self.run_analysis()


if __name__=="__main__":
    unittest.main()
