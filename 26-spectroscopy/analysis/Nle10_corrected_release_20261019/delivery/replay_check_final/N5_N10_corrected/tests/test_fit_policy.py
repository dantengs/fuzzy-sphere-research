import sys,unittest,math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from fit_policy import fit_model,extrapolate_policy

class FitPolicyTests(unittest.TestCase):
    def test_exact_linear(self):
        f=extrapolate_policy({n:2+3/n for n in range(5,11)})
        self.assertAlmostEqual(f['lambda_3j_inf'],2,places=13);self.assertLess(f['SE'],1e-12)
    def test_exact_quadratic(self):
        f=fit_model(range(6,11),[2+3/n+4/n**2 for n in range(6,11)],'quadratic')
        self.assertAlmostEqual(f['value'],2,places=12)
    def test_same_model_windows(self):
        v={n:1+.7/n+.3/n**2 for n in range(5,11)};f=extrapolate_policy(v)
        self.assertEqual(f['fit_Ns'],f['quadratic_Ns']);self.assertEqual(f['fit_Ns'],f['sqrt_Ns'])
        v[5]+=100;g=extrapolate_policy(v)
        self.assertEqual(f['model_diff'],g['model_diff']);self.assertNotEqual(f['err_main'],g['err_main'])
    def test_main_error_definition(self):
        f=extrapolate_policy({n:2+3/n+4/n**2 for n in range(5,11)})
        self.assertAlmostEqual(f['err_main'],math.hypot(f['SE'],f['sys_window']),places=15)
    def test_missing_not_zero(self):
        f=extrapolate_policy({6:1,7:1.1,8:float('nan'),9:1.2,10:1.3})
        self.assertEqual(f['fit_Ns'],'6;7;9;10');self.assertFalse(f['main_window_complete'])
        self.assertEqual(f['fit_Ns'],f['quadratic_Ns'])
    def test_empty(self):self.assertEqual(extrapolate_policy({})['fit_status'],'insufficient_points')
    def test_duplicate_rejected(self):
        with self.assertRaises(ValueError):fit_model([5,5,6,7],[1,2,3,4])
    def test_invalid_window(self):
        with self.assertRaises(ValueError):extrapolate_policy({},dict(sizes=[5,6],main_sizes=[7]))
    def test_nonfinite_rejected(self):
        with self.assertRaises(ValueError):fit_model([5,6,7,8],[1,2,float('inf'),4])
    def test_statistical_precision_not_inferred(self):
        f=extrapolate_policy({n:2+.7+3/n for n in range(5,11)})
        self.assertAlmostEqual(f['lambda_3j_inf'],2.7,places=13);self.assertLess(f['SE'],1e-12)

if __name__=='__main__':unittest.main(verbosity=2)
