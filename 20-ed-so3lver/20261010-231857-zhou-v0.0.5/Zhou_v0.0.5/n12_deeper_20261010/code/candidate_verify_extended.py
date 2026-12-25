#!/usr/bin/env python3
"""Independent small-matrix replay of extended scalar KK and phi towers.
Usage: verify_extended.py OUTPUT SPECTRUM_ROOT OLD_FULL_POST [--allow-low-n]
"""
import csv,hashlib,json,sys,tomllib,os
from functools import lru_cache
from pathlib import Path
import numpy as np

def require(test,msg):
 if not test:raise AssertionError(msg)
def digest(p):
 p=Path(p).resolve();st=p.stat();return _digest_cached(str(p),st.st_size,st.st_mtime_ns)
@lru_cache(maxsize=256)
def _digest_cached(p,size,mtime):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()
def table(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def toml(p):return tomllib.loads(Path(p).read_text(encoding='utf-8-sig'))
def matrix(p,shape=None):
 rows=table(p)
 if shape is None:shape=(max((int(r['row']) for r in rows),default=0),max((int(r['column']) for r in rows),default=0))
 A=np.zeros(shape,dtype=complex);seen=set()
 for r in rows:
  ij=(int(r['row'])-1,int(r['column'])-1);require(0<=ij[0]<shape[0] and 0<=ij[1]<shape[1],'Matrix coordinate out of bounds');require(ij not in seen,'Duplicate matrix entry');seen.add(ij);A[ij]=float(r['real'])+1j*float(r['imag'])
 require(len(seen)==shape[0]*shape[1],f'Incomplete matrix {p}')
 require(np.max(np.abs(A.imag),initial=0)<1e-12,'Unexpected complex component');require(np.all(np.isfinite(A)),'Nonfinite matrix')
 return A.real

def edge(out,name,root):
 d=out/'exports'/name;i=toml(d/'identity.toml');s=table(d/'source_states.csv');t=table(d/'target_states.csv')
 se=np.array([float(r['energy']) for r in s]);te=np.array([float(r['energy']) for r in t]);sc=np.array([float(r['C2']) for r in s]);tc=np.array([float(r['C2']) for r in t])
 require(i['source_selected_indices']==list(range(1,len(s)+1)) and i['target_selected_indices']==list(range(1,len(t)+1)),'Not full contiguous saved windows')
 require(all(np.all(np.isfinite(x)) for x in (se,te,sc,tc)),'Nonfinite states')
 require(np.all(np.diff(se)>=0) and np.all(np.diff(te)>=0),'Unsorted energies')
 for side,L,sha in [('source',i['source_L'],i['source_sha']),('target',i['target_L'],i['target_sha'])]:
  require(digest(root/'blocks'/f's0_s0_L{L}'/'eig.ckpt/payload.jls')==sha,'Wavefunction payload changed')
  require(digest(root/'blocks'/f's0_s0_L{L}'/'result_h.ckpt/payload.jls')==i[side+'_diagnostic_sha'],'Diagnostic payload changed')
  require(0<=i[side+'_max_h']<=1e-6 and 0<=i[side+'_max_c2']<=1e-6,'Input residual gate')
  entries=s if side=='source' else t;energies=se if side=='source' else te
  complete=len(entries)==i[side+'_dim'];require(i[side+'_complete']==complete,'Forged complete-Hilbert flag')
  gap=np.inf if complete else energies[-1]-energies[-2]
  require(complete or gap>max(1e-6,10*i[side+'_max_h']),'Open saved window')
  require((np.isinf(gap) and np.isinf(i[side+'_terminal_gap'])) or abs(gap-i[side+'_terminal_gap'])<=1e-9,'Terminal gap differs from saved energies')
  for j,r in enumerate(entries):require(int(r['index'])==j+1 and int(r['original_index'])==j+1 and r['state_key']==i[side+'_sha']+':'+str(j+1),'State row identity mismatch')
 for j,r in enumerate(s):require(r['state_key']==i['source_sha']+':'+str(j+1),'State key mismatch')
 M=[matrix(p,(len(t),len(s))) for p in sorted(d.glob('candidate*.csv'))]
 G=np.full((len(M),len(M),len(s)),np.nan)
 seen=set()
 for r in table(d/'image_gram.csv'):
  ij=(int(r['candidate_p'])-1,int(r['candidate_q'])-1,int(r['source_index'])-1)
  require(0<=ij[0]<len(M) and 0<=ij[1]<len(M) and 0<=ij[2]<len(s) and ij not in seen,'Invalid/duplicate Gram coordinates');seen.add(ij);G[ij]=float(r['value'])
 require(np.all(np.isfinite(G)),'Incomplete image Gram')
 for j in range(len(s)):
  require(np.linalg.norm(G[:,:,j]-G[:,:,j].T)<1e-7,'Gram not symmetric')
  require(np.linalg.eigvalsh(G[:,:,j]).min()>=-1e-7*max(1,np.linalg.norm(G[:,:,j])),'Gram not PSD')
  for p in range(len(M)):require(np.sum(M[p][:,j]**2)<=G[p,p,j]+1e-7*max(1,G[p,p,j]),'Captured norm exceeds full image')
 if name.startswith('kk'):
  mask=np.abs(tc[:,None]-sc[None,:])>1e-5
  for m in M:require(np.linalg.norm(m*mask)<=1e-6*max(1,np.linalg.norm(m)),'Singlet generator changes Casimir')
 return {'i':i,'se':se,'te':te,'sc':sc,'tc':tc,'M':M,'G':G}

def main(argv):
 require(len(argv) in (3,4),'OUTPUT SPECTRUM_ROOT OLD_FULL_POST [--allow-low-n]')
 out,root,old=map(Path,argv[:3]);summary=toml(out/'summary.toml');N=summary['N'];g=summary['g']
 require((N==12 and g==1.0092383457693275) or (len(argv)==4 and argv[3]=='--allow-low-n' and N in (4,6,8) and g==.95),'Wrong approved N/g')
 cal=toml(out/'calibration.toml');oldcal=toml(old/'calibration.toml');norm=toml(old/'normalization.toml')
 require(cal==oldcal,'Calibration changed');require(digest(old/'calibration.toml')==summary['calibration_receipt_sha'],'Calibration SHA')
 require(digest(old/'normalization.toml')==summary['normalization_receipt_sha'],'Normalization SHA')
 runsha=digest(root/'run.ckpt/payload.jls');require(cal['source_run_sha']==norm['source_run_sha']==summary['source_run_sha']==runsha,'Run identity mismatch')
 require(cal['N']==norm['N']==N and cal['g']==norm['g']==g and norm['radius_squared']==N,'Calibration N/g/R2')
 f=edge(out,'kk_L0_L1',root);b=edge(out,'kk_L1_L0',root);z=edge(out,'gamma2_L0_L0',root)
 require(summary['package_sha']=='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1','Package identity')
 require(summary['script_sha']==digest(Path(__file__).with_name('candidate_extended_ope.jl')),'Producer script differs')
 for e in (f,b,z):require(e['i']['N']==N and e['i']['g']==g and e['i']['source_run_sha']==runsha and e['i']['script_sha']==summary['script_sha'] and e['i']['generator_sha']==summary['generator_sha'],'Edge identity')
 require(summary['L0_payload_sha']==f['i']['source_sha']==z['i']['source_sha'] and summary['L1_payload_sha']==f['i']['target_sha'],'Summary wavefunction identities')
 legacy_bound={}
 for L,name,side,e in ((0,'gamma2_L0_L0','source',z),(1,'kk_L0_L1','target',f)):
  olddir=old/'exports'/name;oi=toml(olddir/'identity.toml');full=table(olddir/(side+'_full_states.csv'))
  require(oi[side+'_sha']==e['i'][side+'_sha'],'Legacy full-state reference payload differs')
  expected_e=e['se'] if side=='source' else e['te'];expected_c=e['sc'] if side=='source' else e['tc']
  require(len(full)==len(expected_e) and np.max(abs(np.array([float(r['energy']) for r in full])-expected_e))<=1e-9 and np.max(abs(np.array([float(r['C2']) for r in full])-expected_c))<=1e-9,'Full saved state energies/C2 differ from original verified export')
  for pp in (olddir/'identity.toml',olddir/(side+'_full_states.csv')):legacy_bound[pp.relative_to(old).as_posix()]=digest(pp)
 rev=max(np.linalg.norm(bm+np.sqrt(3)*fm.T) for bm,fm in zip(b['M'],f['M']));require(rev<=1e-7*max(1,*[np.linalg.norm(m) for m in f['M']]),'Signed KK reverse relation')
 M=z['M'][0];require(np.linalg.norm(M-M.T)<=1e-7*max(1,np.linalg.norm(M)),'Gamma0 Hermiticity')
 phi=np.flatnonzero(abs(z['sc']-2)<1e-5)[0];vac=np.flatnonzero(abs(z['sc'])<1e-5)[0]
 den=abs(M[phi,vac]);require(abs(den-norm['density_normalization'])<=1e-8,'Raw normalization replay')
 rows=table(out/'phi_phi_scalar_tower.csv');raw=[r for r in rows if r['context']=='raw_full_saved']
 expected=np.flatnonzero((abs(z['sc'])<1e-5)|(abs(z['sc']-5)<1e-5));require(len(raw)==len(expected),'Dropped raw scalar/tensor state')
 for r,j in zip(raw,expected):
  require(r['state_key']==z['i']['source_sha']+':'+str(j+1),'Raw state key')
  factor=1 if abs(z['sc'][j])<1e-5 else np.sqrt(5)/2
  require(abs(float(r['signed_amplitude_stored_gauge'])-M[phi,j])<=1e-8,'Raw Gamma amplitude')
  require(abs(float(r['absolute_amplitude'])-abs(M[phi,j]))<=1e-8,'Raw absolute amplitude differs')
  require(int(r['C2'])==round(z['sc'][j]) and abs(float(r['energy'])-z['se'][j])<=1e-8 and abs(float(r['energy_mixing_residual']))<=1e-12 and abs(float(r['normalization'])-den)<=1e-8,'Raw tower state/normalization fields differ')
  require(abs(float(r['factor'])-factor)<=1e-12 and abs(float(r['finite_N_magnitude'])-factor*abs(M[phi,j])/den)<=1e-8,'Raw factor/ratio')
  require("unassigned" in r['identity_status'],'Unsupported primary identity claim')
 coef=np.asarray(cal['coefficients']);A=coef[0]*f['M'][0]+coef[1]*f['M'][1]
 tol=max(1e-8,10*(f['i']['source_max_h']+f['i']['target_max_h']));front=np.inf if f['i']['target_complete'] else max(f['te'])-tol
 audited=0
 for threshold in (.05,.1,.25,.5):
  base=out/'projections'/f'threshold_{threshold}';states=table(base/'states_full.csv');Qfull=matrix(base/'Q_full.csv',(len(f['se']),len(states)))
  require(np.linalg.norm(Qfull.T@Qfull-np.eye(len(states)))<=1e-7,'Global projected orthogonality')
  require(np.linalg.norm(matrix(base/'QGammaQ.csv')-Qfull.T@M@Qfull)<=1e-7,'Q Gamma Q contraction')
  embedded={}
  for c in (0,2,5):
   d=base/f'C2_{c}';identity=toml(d/'identity.toml');src=np.array(identity['source_original_indices'],int)-1;ti=np.flatnonzero(abs(f['tc']-c)<1e-5)
   expected_src=np.flatnonzero((abs(f['sc']-c)<1e-5)&(f['se']<front));require(np.array_equal(src,expected_src),'Wrong guarded source selection')
   if not len(src):continue
   K=A[np.ix_(ti,src)]*(f['te'][ti,None]<f['se'][None,src]-tol);K2=3*K.T@K
   require(np.linalg.norm(matrix(d/'K2.csv')-K2)<=1e-7*max(1,np.linalg.norm(K2)),'K2 replay')
   require(np.linalg.norm(matrix(d/'K_lower.csv',(len(ti),len(src)))-K)<=1e-8,'Lowering matrix replay')
   vals=np.linalg.eigvalsh(K2)
   published=np.array([float(r['K2']) for r in table(d/'k2_values.csv')]);require(published.shape==vals.shape and np.max(abs(published-vals),initial=0)<=1e-7*max(1,np.linalg.norm(K2)),'Published K2 spectrum differs')
   kept=(vals<=threshold).sum();rs=table(d/'states.csv');Q=matrix(d/'Q.csv',(len(src),len(rs)))
   require(kept==len(rs),'KK threshold mode count')
   require(np.linalg.eigvalsh(Q.T@K2@Q).max(initial=-np.inf)<=threshold+1e-7,'Selected invariant subspace is not the low-K2 subspace')
   require(np.linalg.norm(Q.T@Q-np.eye(kept))<=1e-7,'Channel Q orthogonality')
   require(np.linalg.norm(K2@Q-Q@(Q.T@K2@Q))<=1e-7*max(1,np.linalg.norm(K2)),'Q is not retained invariant subspace')
   energy=np.array([float(r['energy']) for r in rs]);H=f['se'][src]
   require(np.linalg.norm(Q.T@(H[:,None]*Q)-np.diag(energy))<=1e-7,'Projected H diagonalization')
   residual=np.linalg.norm(H[:,None]*Q-Q*energy,axis=0)
   require(np.max(np.abs(residual-[float(r['energy_mixing_residual']) for r in rs]),initial=0)<=1e-7,'Energy mixing residual')
   for j,r in enumerate(rs):
    v=np.zeros(len(f['se']));v[src]=Q[:,j];key=f'KK_t{threshold}_C2_{c}_mode{j+1}'
    embedded[key]=(v,float(energy[j]),float(residual[j]),float(Q[:,j]@K2@Q[:,j]),c)
   audited+=len(rs)
  require(set(embedded)=={s['state_key'] for s in states},'Global/channel Q state sets differ')
  for j,state in enumerate(states):
   v,en,er,k2,c=embedded[state['state_key']]
   require(np.linalg.norm(Qfull[:,j]-v)<=1e-8,'Q_full column not embedded channel Q')
   require(int(state['C2'])==c and abs(float(state['energy'])-en)<=1e-7 and abs(float(state['energy_mixing_residual'])-er)<=1e-7 and abs(float(state['K2_expectation'])-k2)<=1e-7,'Global projected state metadata differs')
  pi=next(i for i,s in enumerate(states) if int(s['C2'])==2);vi=next(i for i,s in enumerate(states) if int(s['C2'])==0)
  pn=abs(Qfull[:,pi]@M@Qfull[:,vi]);nm=toml(base/'normalization.toml');require(abs(pn-nm['normalization'])<=1e-8,'Projected normalization')
  rr=[r for r in rows if r['context']==f'KK_threshold_{threshold}'];targets=[(i,s) for i,s in enumerate(states) if int(s['C2']) in (0,5)]
  require(len(rr)==len(targets),'Missing projected tower row')
  for r,(j,s) in zip(rr,targets):
   amp=Qfull[:,pi]@M@Qfull[:,j];factor=1 if int(s['C2'])==0 else np.sqrt(5)/2
   require(r['state_key']==s['state_key'] and abs(float(r['signed_amplitude_stored_gauge'])-amp)<=1e-8,'Projected signed amplitude')
   require(abs(float(r['absolute_amplitude'])-abs(amp))<=1e-8,'Projected absolute amplitude differs')
   require(int(r['C2'])==int(s['C2']) and abs(float(r['energy'])-float(s['energy']))<=1e-8 and abs(float(r['energy_mixing_residual'])-float(s['energy_mixing_residual']))<=1e-8 and abs(float(r['normalization'])-pn)<=1e-8 and abs(float(r['factor'])-factor)<=1e-12,'Projected tower state/factor/normalization fields differ')
   require(abs(float(r['finite_N_magnitude'])-factor*abs(amp)/pn)<=1e-8,'Projected OPE replay')
 rank2=out/'phi_phi_spin2_singlet_tower_raw.csv'
 require(not (N==12 or os.environ.get('EXT_OPE_REQUIRE_RANK2','0')=='1') or rank2.exists(),'Required rank2 tower is missing')
 if rank2.exists():
  ri=toml(out/'rank2_identity.toml');require(digest(root/'blocks/s0_s0_L2/eig.ckpt/payload.jls')==ri['target_sha'],'Rank2 payload mismatch')
  require(ri['source_sha']==z['i']['source_sha'] and ri['phi_original_index']==phi+1 and ri['rank']==2,'Rank2 source/phi/rank identity')
  amps=table(out/'rank2_phi_full_target_amplitudes.csv');require(len(amps)==ri['target_count'] and [int(r['target_original_index']) for r in amps]==list(range(1,len(amps)+1)),'Rank2 full target coverage')
  require(sum(float(x['amplitude'])**2 for x in amps)<=ri['full_image_norm2']+1e-7*max(1,ri['full_image_norm2']),'Rank2 capture')
  olddir=old/'exports/gamma2_L0_L2';oldid=toml(olddir/'identity.toml');fullold=table(olddir/'target_full_states.csv')
  require(oldid['target_sha']==ri['target_sha'] and len(fullold)==len(amps),'Rank2 old full target identity')
  require(all(abs(float(a['energy'])-float(b['energy']))<=1e-9 and abs(float(a['C2'])-float(b['C2']))<=1e-9 for a,b in zip(amps,fullold)),'Rank2 full target energy/C2 differs')
  legacy_bound['exports/gamma2_L0_L2/identity.toml']=digest(olddir/'identity.toml');legacy_bound['exports/gamma2_L0_L2/target_full_states.csv']=digest(olddir/'target_full_states.csv')
  r2rows=table(rank2);expected2=[int(r['target_original_index']) for r in amps if abs(float(r['C2']))<1e-5]
  require([int(r['target_original_index']) for r in r2rows]==expected2,'Missing/duplicated raw spin2 singlets')
  for r in r2rows:
   j=int(r['target_original_index'])-1;full=amps[j];amp=float(r['signed_amplitude'])
   require(r['state_key']==ri['target_sha']+':'+str(j+1) and abs(float(r['energy'])-float(full['energy']))<=1e-8 and abs(float(r['C2'])-float(full['C2']))<=1e-8 and abs(amp-float(full['amplitude']))<=1e-8,'Rank2 tower row not tied to full amplitude row')
   require(abs(amp-float(r['reverse_div_sqrt5']))<=1e-7,'Rank2 signed reverse')
   require(abs(float(r['factor'])-np.sqrt(15/8))<1e-12 and abs(float(r['finite_N_magnitude'])-np.sqrt(15/8)*abs(amp)/den)<=1e-8,'Rank2 factor/normalization')
 # Explicit legacy leading-channel regression, read from the immutable completed output.
 oldrows={r['channel']:r for r in table(old/'ope_raw.csv')};regression={}
 for name,cas in (('phi_phi_S',0),('phi_phi_T14',5)):
  candidates=[r for r in raw if int(r['C2'])==cas and (cas!=0 or float(r['energy'])>z['se'][vac]+1e-6)]
  r=min(candidates,key=lambda r:float(r['energy']));value=float(r['finite_N_magnitude']);expected_value=float(oldrows[name]['finite_N_estimate'])
  require(abs(value-expected_value)<=1e-8*max(1,abs(expected_value)),f'Old leading OPE regression {name}')
  regression[name]={'new':value,'old':expected_value,'absolute_difference':abs(value-expected_value)}
 if rank2.exists():
  r=min(table(rank2),key=lambda r:float(r['energy']));value=float(r['finite_N_magnitude']);expected_value=float(oldrows['phi_phi_stress']['finite_N_estimate'])
  require(abs(value-expected_value)<=1e-8*max(1,abs(expected_value)),'Old leading stress OPE regression')
  regression['phi_phi_stress']={'new':value,'old':expected_value,'absolute_difference':abs(value-expected_value)}
 counts={'scalar_singlets_including_vacuum':sum(int(r['C2'])==0 for r in raw),'scalar_tensor14':sum(int(r['C2'])==5 for r in raw),'spin2_singlets':len(table(rank2)) if rank2.exists() else 0}
 counts['nonvacuum_raw_ratios']=len(raw)-1+counts['spin2_singlets'];counts['new_raw_ratios_beyond_old_leading']=counts['nonvacuum_raw_ratios']-len(regression)
 receipt={'status':'passed_independent_extended_matrix_replay','N':N,'g':g,'source_run_sha':runsha,'artifact_sha256':{p.relative_to(out).as_posix():digest(p) for p in sorted(out.rglob('*')) if p.is_file() and p.suffix in ('.csv','.toml') and p.name!='phases.toml'},'legacy_reference_sha256':legacy_bound,'raw_counts':counts,'leading_OPE_regression':regression,'audited_projection_modes':int(audited),'raw_scalar_tensor_rows':len(raw),'kk_signed_reverse_error':float(rev),'summary_sha256':digest(out/'summary.toml'),'verifier_sha256':digest(__file__),'interpretation':'Finite-N matrices verified; no automatic S-prime/S-double-prime or parity assignment.'}
 receipt_name=os.environ.get('EXT_OPE_VERIFICATION_NAME','independent_verification.json');require(Path(receipt_name).name==receipt_name,'Receipt must be a filename');p=out/receipt_name;require(not p.exists(),'No overwrite verifier receipt');p.write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8');print(json.dumps(receipt))
if __name__=='__main__':main(sys.argv[1:])
