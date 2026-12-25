#!/usr/bin/env python3
"""Independent full-array ABBA verifier. No eigensolver or Julia deserialization.
compare_share.py BASE_A SHARED_B SHARED_B2 BASE_A2 OUTPUT.json
"""
import csv,hashlib,json,sys,tomllib
from pathlib import Path
import numpy as np
CHUNK=131072

def need(x,msg):
 if not x:raise AssertionError(msg)
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def load(p):return tomllib.loads(Path(p).read_text(encoding='utf-8-sig'))
class Run:
 def __init__(self,path):
  self.path=Path(path);self.i=load(self.path/'identity.toml');self.r=load(self.path/'result.toml');self.spec=load(self.path/'arrays.toml')['arrays'];self.a={}
  need(self.r['status']=='passed_internal_gates','Internal failure')
  for k,s in self.spec.items():
   p=self.path/s['file'];need(sha(p)==s['sha256'] and p.stat().st_size==8*np.prod(s['shape']),'Raw SHA/size failure')
   need(s['dtype']=='<f8' and s['order']=='F','Wrong binary encoding')
   self.a[k]=np.memmap(p,dtype='<f8',mode='r',shape=tuple(s['shape']),order='F')
 def __getitem__(self,k):return self.a[k]

def diff(a,b):
 need(a.shape==b.shape,'Shape mismatch');num=den=0.
 for j in range(0,a.shape[0],CHUNK):
  x=a[j:j+CHUNK];y=b[j:j+CHUNK];need(np.all(np.isfinite(x)) and np.all(np.isfinite(y)),'Nonfinite array');num+=float(np.sum((x-y)**2));den+=float(np.sum(x*x))
 return (num/max(1.,den))**.5

def multiply(A,B):
 need(A.shape[0]==B.shape[0],'Coordinate space mismatch');C=np.zeros((A.shape[1],B.shape[1]))
 for i in range(0,A.shape[0],CHUNK):C+=A[i:i+CHUNK].T@B[i:i+CHUNK]
 return C

def certify(r):
 checks={}
 for tag in ('cold','warm'):
  for direction,src,tgt in (('01',0,1),('10',1,0)):
   B=r[f'projection_basis{tgt}'];X=r[f'X{src}'];Y=[r[f'{tag}_{direction}_Y{p}'] for p in (1,2)];G=r[f'{tag}_{direction}_Gram']
   need(np.linalg.norm(multiply(B,B)-np.eye(B.shape[1]))<=1e-6,'Target frame not orthonormal')
   for p in range(2):
    M=multiply(B,Y[p]);need(diff(M,r[f'{tag}_{direction}_M{p+1}'])<=1e-10,'Projection replay')
    C=multiply(r[f'X{tgt}'],Y[p]);need(diff(C,r[f'{tag}_{direction}_cross{p+1}'])<=1e-10,'Cross-projection replay')
    for q in range(2):
     g=np.diag(multiply(Y[p],Y[q]));need(np.max(abs(g-G[p,q,:]))<=1e-10*max(1,np.max(abs(g))),'Full image Gram replay')
   record=r.r['passes'][tag]['directions'][direction]
   need(record['SG_readonly_verified'] and record['input_unchanged'] and record['output_preserved'],'Mutation gate absent')
  cg=max(np.linalg.norm(r[f'{tag}_10_cross{p}']+np.sqrt(3)*r[f'{tag}_01_cross{p}'].T) for p in (1,2));need(cg<=1e-8,'Signed CG reverse failure');checks[tag+'_CG_error']=float(cg)
  need(r.r['passes'][tag]['SG_build_calls']==(2 if r.i['mode']=='shared' else 4),'Wrong SG construction count')
 for direction in ('01','10'):
  for suffix in ('Y1','Y2','M1','M2','cross1','cross2','Gram'):
   need(diff(r[f'cold_{direction}_{suffix}'],r[f'warm_{direction}_{suffix}'])<=1e-10,'Cold/warm physical outputs differ')
 status=r.r['OPE'].get('status','passed_saved_physical_anchors')
 if status.startswith('skipped_'):
  need(r.i['N']>6 and not any(k.startswith('Gamma0_') for k in r.a),'Invalid skipped OPE');checks['OPE_status']=status;return checks
 need(status=='passed_saved_physical_anchors','Unknown OPE status')
 M=multiply(r['Gamma0_V'],r['Gamma0_Y']);need(diff(M,r['Gamma0_M'])<=1e-10,'Gamma0 matrix replay')
 need(np.linalg.norm(M-M.T)<=1e-8,'Gamma0 Hermiticity')
 den=abs(M[1,0]);fS=abs(M[1,2])/den;fT=np.sqrt(5)/2*abs(M[1,3])/den
 for key,value in [('normalization',den),('f_phi_phi_S',fS),('f_phi_phi_T14',fT)]:need(abs(value-r.r['OPE'][key])<=1e-10,'OPE replay '+key)
 checks.update(normalization=float(den),f_phi_phi_S=float(fS),f_phi_phi_T14=float(fT));return checks

def paired(a,b):
 for key in ('N','g','package_sha','comp_sha','segment_sha','basis_sha','source_run_sha','julia_version','julia_threads','native_threads','blas_threads','action_threads','random_count','script_sha','generator_sha','projection_targets','cpu_name','machine','architecture','blas_config'):
  need(a.i[key]==b.i[key],'Unmatched A/B identity '+key)
 need(set(a.spec)==set(b.spec),'Raw coverage differs')
 for key in ('X0','X1','projection_basis0','projection_basis1'):
  need(a.spec[key]['sha256']==b.spec[key]['sha256'],'Nonidentical matched input '+key)
 err=max(diff(a[k],b[k]) for k in a.a);need(err<=1e-10,'A/B full output discrepancy')
 cancellation={}
 # Deliberately large opposite coefficients: numerical stress only, NOT an N-dependent physical calibration.
 coefficients=(-831.8,842.4)
 for tag in ('cold','warm'):
  for direction in ('01','10'):
   num=den=0.;A=[a[f'{tag}_{direction}_Y{p}'] for p in (1,2)];B=[b[f'{tag}_{direction}_Y{p}'] for p in (1,2)]
   for i in range(0,A[0].shape[0],CHUNK):
    x=coefficients[0]*A[0][i:i+CHUNK]+coefficients[1]*A[1][i:i+CHUNK];y=coefficients[0]*B[0][i:i+CHUNK]+coefficients[1]*B[1][i:i+CHUNK]
    num+=float(np.sum((x-y)**2));den+=float(np.sum(x*x))
   e=(num/max(1.,den))**.5;need(e<=1e-10,'Large opposite-coefficient full-image discrepancy');cancellation[tag+'_'+direction]=e
 def timing(r,tag):
  ps=[p for p in r.r['phases'] if p['label'].startswith(tag+'_')]
  cats={}
  for cat in ('terms_generation','BuildSegOperators','BuildCompOperator','action','projection','Gramdot'):
   selected=[p for p in ps if cat in p['label'] and 'cross_random' not in p['label'] and 'validation' not in p['label']]
   cats[cat]=sum(p['wall_seconds'] for p in selected)
  cats['matched_core_total']=sum(cats.values())
  cats['explicit_cleanup_GC']=sum(p['wall_seconds'] for p in ps if p['label'].endswith('_GC'))
  cats['matched_core_plus_cleanup_GC']=cats['matched_core_total']+cats['explicit_cleanup_GC'];return cats
 rates={}
 for tag in ('cold','warm'):
  x=timing(a,tag);y=timing(b,tag)
  rates[tag]={k:{'baseline_wall':x[k],'shared_wall':y[k],'speedup':x[k]/y[k] if y[k]>0 else None} for k in x}
 return {'maximum_full_array_scaled_error':err,'numerical_cancellation_stress':{'coefficients':coefficients,'interpretation':'Numerical stress only; not physical N8/N10 calibration','scaled_full_image_errors':cancellation},'timings':rates}

def main(argv):
 need(len(argv)==5,'BASE_A SHARED_B SHARED_B2 BASE_A2 OUTPUT.json')
 a,b,c,d=[Run(p) for p in argv[:4]];need([r.i['mode'] for r in (a,b,c,d)]==['baseline','shared','shared','baseline'],'ABBA mode order')
 checks={str(r.path):certify(r) for r in (a,b,c,d)};forward=paired(a,b);reverse=paired(d,c);paired(a,c);paired(d,b)
 result={'status':'passed_full_array_SG_sharing_ABBA','N':a.i['N'],'g':a.i['g'],'checks':checks,'forward':forward,'reverse':reverse,'input_identity':a.i,
  'scope':'Only matched same-policy core phases are speedup evidence. Checksums, loading, export, GC and OPE validation separately reported; no eigensolve. No cross-hardware ratio implied.'}
 out=Path(argv[4]);need(not out.exists(),'No overwrite');out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
 print(json.dumps({'status':result['status'],'N':result['N'],'error':max(forward['maximum_full_array_scaled_error'],reverse['maximum_full_array_scaled_error']),'cold_speedups':[forward['timings']['cold']['matched_core_total']['speedup'],reverse['timings']['cold']['matched_core_total']['speedup']],'warm_speedups':[forward['timings']['warm']['matched_core_total']['speedup'],reverse['timings']['warm']['matched_core_total']['speedup']]}))
if __name__=='__main__':main(sys.argv[1:])
