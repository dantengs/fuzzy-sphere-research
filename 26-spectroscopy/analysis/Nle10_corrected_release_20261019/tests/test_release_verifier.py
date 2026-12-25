import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from verify_release import independent_fit,close,require,normalization_target

class IndependentVerifierTests(unittest.TestCase):
    def test_linear_oracle(self):
        a,se=independent_fit(range(6,11),[2+3/n for n in range(6,11)])
        self.assertAlmostEqual(a,2,places=12);self.assertLess(se,1e-12)
    def test_quadratic_oracle(self):
        a,_=independent_fit(range(6,11),[2+3/n+4/n**2 for n in range(6,11)],quadratic=True)
        self.assertAlmostEqual(a,2,places=12)
    def test_missing_is_not_numeric_zero(self):self.assertFalse(close(float('nan'),0))
    def test_error_gate_is_failclosed(self):
        with self.assertRaises(ValueError):require(False,'Bad certificate')
    def test_relative_tolerance(self):self.assertTrue(close(1e6,1e6+1e-5));self.assertFalse(close(1e6,1e6+.001))
    def test_blocked_diagnostic_checked(self):
        r=dict(lambda_3j=float('nan'),lambda_3j_diagnostic=.122,status='symmetry_gate_failed',physical_publication_allowed=False,physical_lambda_3j=float('nan'))
        self.assertEqual(normalization_target(r),(.122,'retained_blocked_diagnostic'))
    def test_lost_diagnostic_rejected(self):
        with self.assertRaises(ValueError):normalization_target(dict(lambda_3j=float('nan'),status='symmetry_gate_failed',physical_publication_allowed=False))
    def test_unexplained_blank_rejected(self):
        with self.assertRaises(ValueError):normalization_target(dict(lambda_3j=float('nan'),lambda_3j_diagnostic=.122,status='ok',physical_publication_allowed=False))

if __name__=='__main__':unittest.main(verbosity=2)
