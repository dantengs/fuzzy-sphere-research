"""Integrity and selection-bias checks on the small stress-tensor comparisons."""
import csv
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/"scripts/t_angular"))
from score import checks,cold,review,read

DATA = HERE/"results_cluster"


class Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (DATA/"small_convergence/reference.csv").open() as f:
            refs = {int(x["N"]):(float(x["g"]),float(x["E_stress"])) for x in csv.DictReader(f)}
        cls.rounds,cls.runs,cls.jobs = review(DATA/"t_angular",refs)
        cls.cold_rounds,cls.cold,cls.cold_jobs = cold(DATA/"t_angular",refs)

    def test_all_arms(self):
        self.assertEqual(len(self.rounds+self.cold_rounds),78)
        self.assertEqual(len(self.jobs+self.cold_jobs),8)
        self.assertEqual({x["N"] for x in self.runs},{6,8})
        self.assertEqual({x["lam"] for x in self.cold},{.5,1.,2.,8.})

    def test_comparable_inputs(self):
        for n in (6,8):
            subset = [x for x in self.cold if x["N"]==n]
            self.assertEqual(len({x["hash"] for x in subset}),1)
            baseline, = [x for x in subset if x["lam"]==8.]
            source, = [x for x in self.rounds if x["N"]==n and x["variant"]=="start"]
            self.assertLess(abs(baseline["dE2"]-source["dE"]),1e-6)
            self.assertLess(abs(baseline["L2_2"]-source["L2"]),1e-6)

    def test_selection_failure(self):
        six = {x["lam"]:x for x in self.cold if x["N"]==6}
        self.assertGreater(six[.5]["C2_2"],1.)
        self.assertLess(six[.5]["L2_4"],six[8.]["L2_4"])
        self.assertLess(six[.5]["dE4"],0.)

    def test_reject_bad_aux(self):
        record = read(DATA/"t_angular/pilot/trial-44532/base.json")["rows"][0]
        with self.assertRaises(ValueError):
            checks(6,dict(record,aux=record["aux"]+.5),0.)


if __name__=="__main__":
    unittest.main()
