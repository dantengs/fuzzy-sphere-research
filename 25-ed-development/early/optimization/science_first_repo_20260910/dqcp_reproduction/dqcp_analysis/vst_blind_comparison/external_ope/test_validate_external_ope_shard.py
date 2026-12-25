import unittest
import validate_external_ope_shard as v
class T(unittest.TestCase):
 def test_validator_requires_independent_receipt_and_success_inputs(self):
  self.assertIn('SHARD_READY',v.REQUIRED)
  self.assertIn('SHA256SUMS',v.REQUIRED)
  self.assertIn('provenance.json',v.REQUIRED)
  self.assertEqual(v.OPE,{'lambda_VVT','lambda_SSS','lambda_STT','lambda_TTT_trace','lambda_TTT_isometric'})
if __name__=='__main__':unittest.main()
