import csv,importlib.util,json,os,tempfile,unittest
from pathlib import Path
HERE=Path(__file__).parent;TMP=Path(os.environ.get("N10_BUNDLE_TEST_TMP",HERE));sp=importlib.util.spec_from_file_location("b",HERE/"n10_bundle.py");b=importlib.util.module_from_spec(sp);sp.loader.exec_module(b)
def put(p,x):
 p.parent.mkdir(parents=True,exist_ok=True)
 if p.suffix=='.json':p.write_text('{}');return
 with p.open('w',newline='') as f:w=csv.DictWriter(f,list(x[0]));w.writeheader();w.writerows(x)
class T(unittest.TestCase):
 def fixture(self,d):
  roots={k:d/k for k in b.DEFAULTS};[p.mkdir() for p in roots.values()]
  head={k:'1' for k in b.HEAD};head['energy_variance_tprime_projected']='0.1';inp=[dict(nm=str(n),**head) for n in range(6,11)]
  lev=[dict(nm='10',rank=str(i+1),level_id='n10_level_%04d'%(i+1),delta=str(1+i/100),energy=str(2+i/100),spin='0',so5_rep='[0,0]',parity='+',exact_sector='sector_0',analysis_window='inside_Delta_le_5p5' if i<206 else 'retained_outside_fit_window',max_h_residual='1e-13') for i in range(703)]
  raw=[dict(nm='10',operator=x,raw_field='raw',projected_field='projected',raw_value='1',projected_value='1',projected_minus_raw='0',relative_difference='0',raw_partner='',raw_subspace_norm='',comparison_status='same_named') for x in ('S','J','T','stress','Tprime')]
  kd=[dict(nm='10',status='PASS',cutoff_closed='true',eigensolver_cutoff_sensitive='false',nested50_missing_source_count='0') for _ in range(61)]
  ids=['n10_ch_%04d'%i for i in range(6)]+['n10_ch_0012','n10_ch_0022','n10_ch_0030'];ts=[dict(channel_id=x,threshold_robustness_status='WARN' if x in ids[-3:] else 'PASS') for x in ids]
  projected={k:v for k,v in head.items() if k!='f_s_over_f_t_projected'}
  special={'level_inventory':lev,'ope_input_snapshot':inp,'raw_vs_projected':raw,'projected_ope':[dict(nm='10',**projected)],'kk_channel_diagnostics':kd,'kk_k2_modes':[dict(nm='10',x='1')],'kk_coverage':[dict(nm='10',x=str(i)) for i in range(703)],'threshold_summary':ts,'threshold_scan':[dict(channel_id=x,x=str(i)) for x in ids for i in range(23)],'exact_sector_census':[dict(agreement='true') for _ in range(20)],'exact_pair_census':[dict(agreement='true') for _ in range(10)],'structural_estimates':[dict(dimension='1') for _ in range(10)],'ope_continuum':[dict(x='1') for _ in range(12)],'ope_finite_fits':[dict(x='1') for _ in range(108)],'spectrum_continuum':[dict(x='1') for _ in range(207)],'spectrum_fits':[dict(x='1') for _ in range(1510)],'trajectory_membership':[dict(x='1') for _ in range(1061)]}
  ten=261354458;special.update({'ope_summary':[dict(nm='10',generator_fit_rank='2',generator_fit_condition='4585',generator_fit_calibration_residual='4e-16',generator_fit_accepted='true',generator_holdout_gate='true',generator_nonregression_gate='true',generator_condition_gate='true',status='dqcp_cached_generator_and_projection_validated')],'kk_summary':[dict(nm='10',all_disposition_count='703',saved_spin0_4_count='151',kk_evidence_count='151',bootstrap_comparable_count='77',status='PASS')],'exact_sector_census':[dict(sector_index=str(i),generating_function_dimension=str(1 if i<19 else ten-19),character_burnside_dimension=str(1 if i<19 else ten-19),reference_dimension=str(1 if i<19 else ten-19),agreement='true') for i in range(20)],'exact_pair_census':[dict(pair_index=str(i),shard_id=str(i),sector_index_plus=str(2*i),sector_index_minus=str(2*i+1),pair_basis_dimension_sum=str(1 if i<9 else ten-9)) for i in range(10)],'structural_estimates':[dict(shard_id=str(i),diagonal_configuration_count='348468960',pair_basis_dimension_sum=str(1 if i<9 else ten-9)) for i in range(10)]})
  for k,(root,rel) in b.P.items():
   p=roots[root]/rel;p.parent.mkdir(parents=True,exist_ok=True)
   if k=='full_validation':p.write_text(json.dumps({'status':'PASS','checks':[{'id':x,'status':'PASS'} for x in ['inventory_complete','analysis_window_complete','membership_partition','fit_inputs_minimum_three_sizes','bootstrap_even_parity_only','bootstrap_many_to_many_unassigned','no_state_identity_overclaim']]}))
   elif k=='ope_validation':p.write_text(json.dumps({'status':'PASS','checks':[{'id':x,'status':'PASS'} for x in ['exact_N6_N10_coverage','all_source_quality_gates','fit_row_count','one_continuum_summary_per_observable','individual_OPE_lambda_eff_comparison_forbidden','Tprime_raw_identity_not_overclaimed']]}))
   elif k=='threshold_merge':p.write_text(json.dumps({'nm':10,'channel_count':9,'pass_count':6,'warn_count':3,'fail_count':0,'status':'PASS_WITH_WARNINGS','heavy_ed_required':False,'cgroup_oom_kill_events':0}))
   elif k=='census_summary':p.write_text(json.dumps({'nm':10,'pair_count':10,'sector_count':20,'diagonal_configuration_count':348468960,'fixed_particle_hilbert_dimension':137846528820,'ten_pair_dimension_sum':ten,'all_group_traces_agree':True,'all_sector_dimensions_agree':True,'registered_diagonal_reference_checked':True,'registered_sector_reference_checked':True,'review_required':False,'architecture_stop':False}))
   elif k=='v4_run_meta':p.write_text('status=RUNNING\n')
   elif k=='v4_exit_meta':p.write_text('exit_code=0\n')
   elif k=='v4_success':p.write_text('status=PASS\n')
   else:put(p,special.get(k,[dict(x='1')]))
  return roots
 def args(self,d,roots,out='out'):return type('A',(),dict(output=d/out,builder_git_revision='0'*40,testing_allow_unpinned=True,**{k:str(v) for k,v in roots.items()}))
 def test_real_schema_happy_and_deterministic(self):
  with tempfile.TemporaryDirectory(dir=TMP) as z:
   d=Path(z);r=self.fixture(d);b.build(self.args(d,r));self.assertTrue(b.validate(d/'out')['valid']);h={x['observable']:x for x in b.rows(d/'out'/'n10_headline_observables.csv')};self.assertEqual(h['delta_j']['claim_class'],'calibration');self.assertEqual(h['delta_stress']['claim_class'],'calibration');self.assertIn('delta_s_bootstrap_tension',{x['item'] for x in b.rows(d/'out'/'systematics_and_claim_limits.csv')});b.build(self.args(d,r,'out2'));self.assertEqual(b.sha(d/'out'/'artifact_manifest.json'),b.sha(d/'out2'/'artifact_manifest.json'))
 def test_headline_kk_and_warn_fail_closed(self):
  with tempfile.TemporaryDirectory(dir=TMP) as z:
   d=Path(z);r=self.fixture(d);p=r['ope10']/b.P['projected_ope'][1];x=b.rows(p);x[0]['delta_phi']='2';put(p,x)
   with self.assertRaises(ValueError):b.build(self.args(d,r))
   x[0]['delta_phi']='1';put(p,x);b.build(self.args(d,r));p=d/'out'/'n10_threshold_summary.csv';x=b.rows(p);x[-1]['threshold_robustness_status']='PASS';put(p,x);m=json.loads((d/'out'/'artifact_manifest.json').read_text());m['scientific_files'][p.name]=b.sha(p);(d/'out'/'artifact_manifest.json').write_text(json.dumps(m));
   with self.assertRaises(ValueError):b.validate(d/'out')
 def test_validation_check_objects_fail_closed(self):
  with tempfile.TemporaryDirectory(dir=TMP) as z:
   d=Path(z);r=self.fixture(d);p=r['v4']/b.P['full_validation'][1];x=json.loads(p.read_text());x['checks'][0]['status']='FAIL';p.write_text(json.dumps(x))
   with self.assertRaisesRegex(ValueError,'failed check'):b.build(self.args(d,r))
if __name__=='__main__':unittest.main()
