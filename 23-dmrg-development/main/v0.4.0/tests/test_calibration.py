"""Regression checks for postprocessing. No solver or checkpoint is needed."""
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE/"scripts"/"calibration"))
from budget import contributions, read, replay, root_budget
from match import interpolate, summary
from resources import load, summarize, trace, union_length
from scans import stages


class CalibrationTest(unittest.TestCase):
    def test_locked_n6(self):
        raw = HERE/"results_cluster"/"calibration_n6"/"raw"
        p, c = replay(raw)
        self.assertAlmostEqual(p["root"], 0.8614323948047946, places=12)
        self.assertAlmostEqual(c["final"]["Delta_S"], 2.936457900269406, places=12)
        self.assertLess(abs(c["final"]["R"]), 1e-12)
        jobs = load(raw)
        self.assertEqual(len(jobs), 15)
        cost = summarize(jobs)
        self.assertEqual(cost["max_active_worker_cores"], 8)
        self.assertEqual(cost["slurm_active_union_s"], 66)
        self.assertAlmostEqual(cost["concurrent_sample_gib"], 0.77143096923828125)

    def test_no_extrapolation_or_turning_curve(self):
        lo = dict(g=0.,F=1.,dF=-1.)
        for hi in (dict(g=1.,F=.2,dF=-1.), dict(g=1.,F=-.2,dF=1.),
                   dict(g=1.,F=0.,dF=-1.), dict(g=0.,F=-1.,dF=-1.)):
            with self.subTest(hi=hi), self.assertRaises(ValueError):
                interpolate([lo,hi])

    def test_known_root_and_attribution(self):
        # Synthetic monotone quadratic. The approximate calculation has a
        # constant energy shift and perturbed slopes at fixed endpoints.
        ed = [dict(g=x,F=.8-x-x*x,dF=-1-2*x) for x in (0.,1.)]
        dm = [dict(g=x["g"],F=x["F"]+1e-4,dF=x["dF"]+.002) for x in ed]
        star = (4.2**.5-1.)/2
        b = root_budget(dm,ed,star)
        self.assertAlmostEqual(b["g_ed_hermite"], star, places=13)
        self.assertAlmostEqual(b["g_dm_energy_ed_slope"], (4.2004**.5-1.)/2, places=13)
        self.assertAlmostEqual(b["total"], b["energy_change"]+b["slope_change"], places=13)

    def test_common_vacuum_and_energy_offset(self):
        e = [11., 13., 14., 13.875]
        f = lambda g, values: summary(g,values,[0.]*4)
        ref = f(.5,e)
        offset = f(.5,[x+5. for x in e])
        for r in contributions("common_shift",offset,ref):
            self.assertEqual(r["signed_error"], 0.)
            self.assertGreater(r["sum_abs"], 0.)
        shifted = f(.5,[11.001,13.002,14.003,13.876])
        r = contributions("perturbed",shifted,ref)[-1]
        self.assertAlmostEqual(r["vacuum"], .001*(ref["Delta_S"]-2)/2.001)
        self.assertAlmostEqual(r["signed_error"], shifted["Delta_S"]-ref["Delta_S"])
        with self.assertRaises(ValueError):
            contributions("mismatched_g",f(.6,e),ref)

    def test_locked_n10(self):
        root = HERE/"results_cluster/calibration_n10"
        raw = root/"dmrg"
        proposal,cold = replay(raw)
        comp = read(raw/"comparison.json")
        self.assertEqual(comp["ED_star"]["g"],read(root/"root_budget.json")["g_ed_measured"])
        self.assertAlmostEqual(proposal["root"],.9435890550052864,places=12)
        self.assertTrue(proposal["sign_stability"])
        self.assertLessEqual(proposal["final"]["width"],.001+1e-14)
        self.assertTrue(all(x>.95 for x in comp["min_overlap"].values()))
        q = cold["final"]
        self.assertEqual(q["g"],proposal["root"])
        self.assertEqual(abs(q["R"])<=1e-4,cold["spectral_match"])
        self.assertEqual(cold["spectral_match"],comp["cold_spectral_pass"])
        self.assertAlmostEqual(q["Delta_S"]-comp["ED_star"]["Delta_S"],
                               comp["DELTAS_calibration"]+comp["dDelta_S_same"],places=12)
        self.assertEqual(q["g"],cold["wider"]["g"])
        self.assertTrue(all(cold["wider"]["energy"][name]==q["energy"][name]
                            for name in ("current","stress")))
        jobs = load(raw)+load(root/"reference")+load(root/"qa6")
        cost = read(root/"cost.json")
        by_id = {int(x[0]["job"]):x for x in jobs}
        self.assertEqual(set(by_id),set(cost["all"]["jobs"]))
        for key in ("all","three_points","matching_and_checks","reference_10"):
            scope = cost[key]
            self.assertEqual(summarize([by_id[i] for i in scope["jobs"]]),scope)
            self.assertLessEqual(scope["concurrent_sample_gib"],scope["concurrent_stage_bound_gib"])
        measured = []
        for p in ("lo","hi","confirm"):
            for role in ("current","stress"):
                log, = (raw/"logs").glob(f"g10-{p}-{role}-*.out")
                records = list(stages(raw/p/f"N10-{role}"/"result.json",log,p))
                self.assertEqual(sum(r["sweeps"] for r in records),50)
                measured.extend(records)
        self.assertEqual(sum(r["sweeps"] for r in measured),300)

    def test_independent_historical_sweeps(self):
        raw = HERE/"results_cluster"/"n10_jt"
        records = [r for job,role in ((44194,"current"),(44195,"stress"))
                   for r in stages(raw/f"N10-{role}"/"result.json",
                                   raw/"logs"/f"jt10-{role}-{job}.out","prior")]
        self.assertEqual(sum(s["sweeps"] for s in records), 100)
        self.assertEqual(sum(s["ndav"] for s in records), 36473)
        self.assertAlmostEqual(sum(s["Teig_s"] for s in records), 4105.53, places=5)
        self.assertAlmostEqual(sum(s["central_three_Tdav_s"] for s in records), 3109.54, places=5)

    def test_concurrent_workers(self):
        self.assertEqual(union_length([(4,5),(0,2),(1,3)]), 4)
        def worker(t0,t1,m):
            return dict(start=t0, finish=t1, peak_kib=m, cores=1, samples=[(t0,m,m)])
        stages = [worker(0.,2.,20),worker(1.,4.,30),worker(3.,4.,25)]
        events = list(trace(stages))
        self.assertEqual(max(t[1] for t in events),55)
        self.assertEqual(events[-1], (4.,0,0,0))


if __name__ == "__main__":
    unittest.main()
