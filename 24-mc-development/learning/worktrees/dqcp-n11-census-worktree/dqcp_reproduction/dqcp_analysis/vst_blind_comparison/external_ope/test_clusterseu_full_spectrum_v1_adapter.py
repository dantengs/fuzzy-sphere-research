from pathlib import Path
import re
import unittest

ROOT=Path(__file__).parent
SOURCE=(ROOT/'clusterseu_full_spectrum_v1_adapter.jl').read_text(encoding='utf-8')

class TestAdapterSource(unittest.TestCase):
    def test_v1_payload_and_exact_basis_are_required(self):
        self.assertIn('p.schema_version==1',SOURCE)
        self.assertIn('Confs(4nm,[2nm,0,0,0],dqcp_qnd(nm))',SOURCE)
        self.assertIn('Basis(cfs,collect(labels),dqcp_qnf(nm))',SOURCE)
        self.assertIn('open(deserialize,path)',SOURCE)
    def test_signed_coefficients_not_abs_squared(self):
        self.assertIn('coefficient_real',SOURCE); self.assertIn('coefficient_imag',SOURCE)
        self.assertIn('ComplexF64',SOURCE); self.assertNotIn('abs2.(coefficient)',SOURCE)
    def test_component_blocker_is_explicit_for_both_sizes(self):
        self.assertIn('BLOCKED_TENSOR_COMPONENTS',SOURCE)
        for name in ('n9_full_spectrum_v1_template.toml','n10_full_spectrum_v1_template.toml'):
            text=(ROOT/name).read_text(encoding='utf-8')
            self.assertEqual(text.count('[[cache_files]]'),4)
            self.assertEqual(len(re.findall(r'\nsha256 = "[0-9a-f]{64}"',text)),4)
            self.assertIn('tensor_components = ["tensor_g"]',text)
            self.assertIn('blocker =',text)

if __name__=='__main__': unittest.main()
