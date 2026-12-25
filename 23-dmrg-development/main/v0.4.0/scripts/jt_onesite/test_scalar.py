"""Adversarial record checks. Uses archived DMRG means, never a solver."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from scalar_report import compare,compare_costs
from combined_report import verify_track
from policy import order


class Checks(unittest.TestCase):
    def setUp(self):
        self.means=dict(H=3.,P=4.,L2=6.,C2=0.)
        self.scalar=dict(before=1.,after=1.,slope=-4.,values=self.means.copy())
        self.old=dict(measured=self.means,rounds=[dict(final=dict(E=3.,slope=-4.,L2=6.,C2=0.))])

    def test_measurement_uses_physical_h_and_negative_slope(self):
        self.assertEqual(max(map(abs,compare(self.scalar,self.old).values())),0.)
        for update in (dict(before=.99),dict(after=float("nan")),dict(slope=4.),
                       dict(values=dict(self.means,L2=6.00001)),dict(values=dict(self.means,H=3.1))):
            with self.assertRaises(ValueError):
                compare(dict(self.scalar,**update),self.old)

    def test_old_qr_and_old_solver_separate(self):
        old=deepcopy(self.old)
        old["measured"]["C2"]=.1
        with self.assertRaises(ValueError):
            compare(self.scalar,old)
        old=deepcopy(self.old)
        old["rounds"][0]["final"]["slope"]=4.
        with self.assertRaises(ValueError):
            compare(self.scalar,old)

    def test_each_role_memory_and_speed(self):
        rows=[dict(N=10,run=run,full_s=50.,recombined_s=45.,qr_s=10.,read_s=5.,recombined_peak=2.,
                   full_peak=2.,max_error=0.) for run in order(10,"s1")]
        baseline,candidate=list(compare_costs(rows))
        self.assertTrue(candidate["material"])
        self.assertAlmostEqual(baseline["same_solver_saving"],.1)
        self.assertEqual(candidate["max_gib"],2.)
        rows[1]["recombined_peak"]=2.11
        self.assertFalse(list(compare_costs(rows))[1]["memory"])
        rows[1].update(recombined_peak=2.,read_s=10.)
        self.assertFalse(list(compare_costs(rows))[1]["material"])
        with self.assertRaises(ValueError):
            list(compare_costs(rows[::-1]))

    def test_no_qr_claim_for_scalar(self):
        x=dict(measured=self.means,read_error={"E":0.})
        self.assertTrue(verify_track("t22r",x,self.old)[1])
        with self.assertRaises(ValueError):
            verify_track("t22a",x,self.old)
        with self.assertRaises(ValueError):
            verify_track("t22r",dict(x,qr_error={}),self.old)
        excessive=dict(x,measured=dict(self.means,L2=6.002))
        self.assertFalse(verify_track("t22r",excessive,self.old)[1])


if __name__=="__main__":
    unittest.main()
