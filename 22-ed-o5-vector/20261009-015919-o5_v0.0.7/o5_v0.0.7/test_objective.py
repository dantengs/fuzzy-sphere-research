import json
import math
from pathlib import Path
import tomllib
import unittest
from objective import objective,key,next_batch,best,boundary

class FitTests(unittest.TestCase):
    def test_history_exact_units(self):
        path=Path(__file__).resolve().parents[1]/'o5_locked_tuning_20261005/results/scan_n6.toml'
        if not path.exists():self.skipTest('historical fixture only on development host')
        data=tomllib.loads(path.read_text())
        for row in data['points']:
            score=objective(row['energies'])
            for k in ('Q_protected','cost_full_target_informed','alpha_protected'):
                self.assertAlmostEqual(score[k],row[k],places=12)
    def test_synthetic_local_search(self):
        rows=[]
        for _ in range(40):
            points,status=next_batch(rows)
            if not points:break
            for u,h in points:
                rows.append({'id':key((u,h)),'U1':u,'h1':h,
                             'objective':{'Q_protected':(u-.167)**2+4*(h+.09)**2}})
        self.assertLessEqual(len(rows),27)
        self.assertLess(best(rows)['objective']['Q_protected'],1e-5)
        self.assertIn(status['reason'],('resolution_reached','point_budget'))
    def test_invalid_gaps_cannot_score(self):
        with self.assertRaises(ValueError):objective({k:0. for k in ('vacuum','S','phi','T2','J','stress','dphi','dS','dT2','ddphi')})
    def test_boundary_not_interior(self):
        self.assertTrue(boundary((.12,-.09)))
        self.assertFalse(boundary((.16,-.09)))

if __name__=='__main__':unittest.main()
