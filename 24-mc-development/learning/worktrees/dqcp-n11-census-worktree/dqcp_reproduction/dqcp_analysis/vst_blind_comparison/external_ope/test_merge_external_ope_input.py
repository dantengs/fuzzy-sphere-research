import csv, hashlib, json, math, tempfile, unittest
from pathlib import Path
import merge_external_ope_input as subject

class MergeTests(unittest.TestCase):
 def setUp(self): self.temp=tempfile.TemporaryDirectory(); self.root=Path(self.temp.name)
 def tearDown(self): self.temp.cleanup()
 def put(self,root,name,text): (root/name).write_text(text,encoding='utf8')
 def shard(self,n):
  root=self.root/f'n{n}'; root.mkdir()
  fields=['protocol_id','nm','observable_id','value','ratio_to_lambda_VVT','convention','status']; rows=[]
  for key,value in [('lambda_VVT',2.),('lambda_SSS',4.),('lambda_STT',6.),('lambda_TTT_trace',8.),('lambda_TTT_isometric',8*math.sqrt(27/20))]: rows.append(dict(protocol_id='dqcp-vst-blind-comparison/v1',nm=n,observable_id=key,value=value,ratio_to_lambda_VVT=value/2,convention='test',status='PASS'))
  with (root/'finite_n_ope.csv').open('w',newline='',encoding='utf8') as h: w=csv.DictWriter(h,fieldnames=fields);w.writeheader();w.writerows(rows)
  self.put(root,'finite_n_proxy_estimators.csv','observable_id,estimator_id,value,status\nlambda_STT,OS_diagonal_primary,6,PRIMARY_PREBLIND\nlambda_STT,OT_cross_permutation,5,CONTINUUM_DIAGNOSTIC\nlambda_SSS,density_squared_normalized,4.1,CONTINUUM_DIAGNOSTIC\nlambda_SSS,symplectic_pair_squared_normalized,3.9,CONTINUUM_DIAGNOSTIC\n')
  self.put(root,'singlet_isolation.csv','candidate,stress_amp,singlet_amp,action_norm,beta,normalized_condition,stress_residual,Zs,vacuum_expectation,common_phase_leakage,hamiltonian_stress,rescaling_replay_error\na,0,1,1,1,1,0,1,0,0,1,0\nb,0,1,1,1,1,0,1,0,0,1,0\n')
  self.put(root,'component_matrix_elements.csv','channel_id,probe_id,operator_sha256,cg_convention,value,normalized_value,status\nTTT_GGG,GGG_trace,'+'a'*64+',trace,8,9,PASS\nTTT_FGF,FGF_trace,'+'b'*64+',trace,8,9,PASS\n')
  leg='role,state_id,source_cache_sha256,basis_hash,channel_id,mode_index,k2,energy_variance,coefficient_real,coefficient_imag\n'
  for i,role in enumerate(('vacuum','S','stress','T_G','T_F','V'),1): leg+=f'{role},{role}{i},'+'c'*64+','+'d'*64+f',ch{i},1,0,0,1.0,0.0\n'
  self.put(root,'external_state_ledger.csv',leg)
  self.put(root,'cache_audit.csv','cache_path,cache_sha256,basis_sha256,status\n/a,'+'e'*64+','+'f'*64+',PASS\n')
  checks=[(x,'DEFERRED_CONTINUUM_GATE' if x=='STT_cross_proxy' else 'PASS') for x in ('SSS','STT_G','STT_F','STT_permutation_G','STT_permutation_F','STT_cross_proxy','TTT_GGG','TTT_FGF')]
  self.put(root,'channel_checks.csv','channel_id,status\n'+'\n'.join(f'{x},{s}' for x,s in checks)+'\n')
  self.put(root,'forbidden_controls.csv','channel_id,value,normalized_solver_residual,status\n'+'\n'.join(f'{x},0,1e-12,PASS' for x in ('lambda_VVV','lambda_VSS','lambda_VST','lambda_VTT','lambda_SST'))+'\n')
  self.put(root,'time-v.txt','Maximum resident set size (kbytes): 100\n'); self.put(root,'pilot_admission.json','{"status":"PASS","pilot_nm":6,"cpu_percent":99,"peak_rss_kb":100,"peak_swap_kb":0,"elapsed_seconds":1,"admit_parallelism":1}\n')
  tv=hashlib.sha256((root/'time-v.txt').read_bytes()).hexdigest(); pa=hashlib.sha256((root/'pilot_admission.json').read_bytes()).hexdigest()
  self.put(root,'resource_telemetry.json',json.dumps(dict(threads=1,julia_child_pid=1,peak_rss_kb=100,peak_swap_kb=0,elapsed_seconds=1,cpu_percent=99,time_v_sha256=tv,pilot_admission_sha256=pa)))
  self.put(root,'provenance.json','{}\n')
  names=subject.PRODUCER_FILES-{'SHA256SUMS','SHARD_READY'}
  self.put(root,'SHA256SUMS','\n'.join(f'{name},{hashlib.sha256((root/name).read_bytes()).hexdigest()}' for name in sorted(names))+'\n'); self.put(root,'SHARD_READY','PASS\n')
  validation=self.root/f'v{n}'; validation.mkdir(); self.put(validation,'SUCCESS','PASS\n'); self.put(validation,'validation.json',json.dumps(dict(shard_receipt_sha256=hashlib.sha256((root/'SHA256SUMS').read_bytes()).hexdigest(),validated_files=sorted(subject.PRODUCER_FILES))))
  return root,validation
 def test_exact_validated_set_merges(self):
  args=[]
  for n in (6,7,8,9,10):
   shard,validation=self.shard(n); args.extend(['--shard-root',f'{n}={shard}','--validation-root',f'{n}={validation}'])
  out,receipt=self.root/'fit.csv',self.root/'receipt.json'; self.assertEqual(subject.main(args+['--output-csv',str(out),'--receipt-json',str(receipt)]),0)
  with out.open() as handle: self.assertEqual(len(list(csv.DictReader(handle))),5)
 def test_missing_independent_success_is_rejected(self):
  args=[]
  for n in (6,7,8,9,10):
   shard,_=self.shard(n); args.extend(['--shard-root',f'{n}={shard}','--validation-root',f'{n}={self.root/f"missing{n}"}'])
  self.assertEqual(subject.main(args+['--output-csv',str(self.root/'fit.csv'),'--receipt-json',str(self.root/'receipt.json')]),2)

if __name__=='__main__': unittest.main()
