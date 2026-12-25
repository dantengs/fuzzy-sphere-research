import csv,hashlib,importlib.util,json,os,shutil,subprocess,sys
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('verify',base/'verify_extended.py');v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
original=base/'tests/N6';dest=base/('tests/negative_'+v.digest(base/'verify_extended.py')[:12]);dest.mkdir(exist_ok=True)
source=(base/'../../../n12_gstar_20261008/code/spectrum_tests/N6_final').resolve()
# Resolve workspace sibling robustly from the extension root.
old_task=base.parent.parent/'n12_gstar_20261008'
source=old_task/'code/spectrum_tests/N6_final';old=old_task/'code/post_tests/N6_final_v2_post'

def write_matrix(path,M):
 with path.open('w',encoding='utf-8',newline='') as f:
  w=csv.writer(f);w.writerow(['row','column','real','imag'])
  for j in range(M.shape[1]):
   for i in range(M.shape[0]):w.writerow([i+1,j+1,float(M[i,j]),0.])
def mutate_table(path,fn):
 rows=v.table(path);fn(rows)
 with path.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def case(name,change,expected):
 root=dest/name;shutil.copytree(original,root)
 change(root);env=os.environ.copy();env['EXT_OPE_VERIFICATION_NAME']='negative_probe.json';env['OPENBLAS_NUM_THREADS']='1';env['EXT_OPE_REQUIRE_RANK2']='1'
 p=subprocess.run([sys.executable,str(base/'verify_extended.py'),str(root),str(source),str(old),'--allow-low-n'],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf-8',errors='replace')
 assert p.returncode!=0 and expected in p.stdout,(name,p.returncode,p.stdout)
 return {'case':name,'rejected':True,'expected_guard':expected,'output_tail':p.stdout.splitlines()[-1]}
def high(root):
 for d in sorted((root/'projections/threshold_0.05').glob('C2_*')):
  K=v.matrix(d/'K2.csv');Q=v.matrix(d/'Q.csv')
  if 0<Q.shape[1]<K.shape[0] and np.linalg.eigvalsh(K).max()>.05:
   vals,V=np.linalg.eigh(K);write_matrix(d/'Q.csv',V[:,-Q.shape[1]:]);return
 raise AssertionError('No suitable negative Q case')
def wrongglobal(root):
 d=root/'projections/threshold_0.25';Q=v.matrix(d/'Q_full.csv');Q[:,0]*=-1
 M=v.matrix(root/'exports/gamma2_L0_L0/candidate1.csv');write_matrix(d/'Q_full.csv',Q);write_matrix(d/'QGammaQ.csv',Q.T@M@Q)
def wrongrank2(root):
 def change(rows):
  r=rows[0];amp=float(r['signed_amplitude'])+.1;r['signed_amplitude']=str(amp);r['reverse_div_sqrt5']=str(amp)
  r['finite_N_magnitude']=str(float(r['factor'])*abs(amp)/float(r['normalization']))
 mutate_table(root/'phi_phi_spin2_singlet_tower_raw.csv',change)
def wrongabsolute(root):
 mutate_table(root/'phi_phi_scalar_tower.csv',lambda rows:rows[0].update(absolute_amplitude='123.0'))
def indexzero(root):
 mutate_table(root/'exports/gamma2_L0_L0/candidate1.csv',lambda rows:rows[0].update(row='0'))
r=[case('high_K_invariant_subspace',high,'not the low-K2 subspace'),case('global_Q_not_embedded',wrongglobal,'Q_full column not embedded channel Q'),case('coherent_fake_rank2_amplitude',wrongrank2,'Rank2 tower row not tied'),case('zero_matrix_index',indexzero,'Matrix coordinate out of bounds'),case('wrong_absolute_amplitude',wrongabsolute,'Raw absolute amplitude differs'),case('missing_required_rank2',lambda root:(root/'phi_phi_spin2_singlet_tower_raw.csv').unlink(),'Required rank2 tower is missing')]
proof=json.loads((original/'independent_verification_frozen.json').read_text(encoding='utf-8'))
assert all(v.digest(original/k)==h for k,h in proof['artifact_sha256'].items())
changed=dest/'global_Q_not_embedded'
assert any(v.digest(changed/k)!=h for k,h in proof['artifact_sha256'].items())
result={'status':'passed','verifier_sha256':v.digest(base/'verify_extended.py'),'negative_cases':r,'post_verification_artifact_change_detectable':True}
(base/'tests/negative_results.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8');print(json.dumps(result))
