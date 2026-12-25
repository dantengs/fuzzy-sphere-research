from pathlib import Path
import unittest
ROOT=Path(__file__).parent
class TestDispatch(unittest.TestCase):
 def test_worker_dispatches_by_leg_and_never_reuses_vacuum_vector(self):
  text=(ROOT/'external_ope_cache_worker.jl').read_text()
  self.assertIn('singlet_candidate_apply_for_leg',text)
  self.assertIn('singlet_candidate_vacuum_expectation_for_leg',text)
  self.assertIn('centered_for(leg)',text)
  self.assertNotIn('centered_diagonal(isolated_apply',text)
 def test_target_blind_plan_schema_has_only_registered_selector(self):
  import charged_fg_minimal_plan as plan
  rows=plan.records(6)
  allowed={'nm','task_kind','endpoint_pair','role','labels','source_count','target_count','operator_mapping','selected_by','cache_path','cache_sha256','metadata_sha256'}
  self.assertTrue(all(set(r)<=allowed for r in rows))
  self.assertTrue(all(r['selected_by']=='K2_then_energy_ordinal_within_fixed_SO5_spin' or
                      r['selected_by']=='K2_then_energy_ordinal_within_C2_5_spin0' or
                      r['selected_by']=='projected_state_ids_only; no_target_proximity' or
                      r['selected_by']=='K2_then_energy_ordinal_within_C2_2_spin0' or
                      r['selected_by']=='fixed_SO5_labels_then_energy_ordinal' for r in rows))
if __name__=='__main__': unittest.main()
