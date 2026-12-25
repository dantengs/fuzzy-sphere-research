import unittest, tomllib
from pathlib import Path
import charged_fg_minimal_plan as p

class TestPlan(unittest.TestCase):
 def test_plan_has_exact_charged_pair_and_no_target_selector(self):
  rows=[r for n in range(6,11) for r in p.records(n)]
  self.assertEqual({str(n) for n in range(6,11)},{str(x['nm']) for x in rows})
  n10=[x for x in rows if x['nm']==10 and x['role']=='F_source'][0]
  self.assertEqual(n10['cache_sha256'],'e23ee7cdb7aef1e51c48471c7f2a12b83e12b9b548d6334c4682760deb66b1c0')
  allowed={'K2_then_energy_ordinal_within_fixed_SO5_spin','K2_then_energy_ordinal_within_C2_5_spin0','K2_then_energy_ordinal_within_C2_2_spin0','fixed_SO5_labels_then_energy_ordinal','projected_state_ids_only; no_target_proximity'}
  self.assertTrue(all(x['selected_by'] in allowed for x in rows))
 def test_n10_legacy_weight11_counts_are_not_full_spectrum_counts(self):
  m=tomllib.loads((Path(__file__).parent/'n10_charged_fg_locked_inputs.toml').read_text())
  c={x['role']:x for x in m['endpoint_caches']}
  self.assertEqual(c['F_source']['state_count'],50); self.assertEqual(c['F_K_target']['state_count'],50)
  self.assertEqual(c['zero_0_S_stress']['state_count'],72); self.assertEqual(c['T_G']['state_count'],72)
 def test_n9_zero_cache_reuse_does_not_substitute_phi_endpoints(self):
  rows={row['role']:row for row in p.records(9)}
  self.assertEqual(rows['V_source']['endpoint_pair'],'V_07_08')
  self.assertEqual(rows['V_K_target']['task_kind'],'compute_weight11_cache')
  self.assertEqual(rows['phi00']['endpoint_pair'],'pair_13_14')
  self.assertEqual(rows['phi00']['task_kind'],'reuse_full_spectrum_kk')
  self.assertEqual(rows['phi00']['cache_sha256'],'52aace71f2d063a79887341f6b64b76d2ff2159457f7c605e13d1cd87d539b5e')
if __name__=='__main__': unittest.main()
