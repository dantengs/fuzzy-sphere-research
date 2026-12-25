"""Frozen N10 primary-space analysis. Raw P gate, projected modes, and parity-independent bounds.

No new ED/matvec, no modification of frozen code, no claim of a fresh independent blind experiment.
"""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
from collections import Counter
import copy,csv,hashlib,json,re,shutil,sys,time
import numpy as np
import pandas as pd

R=Path(__file__).resolve().parent
ROOT=R.parent
FROZEN=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline_v0.5.0_20261025')
OLD=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/inputs')
OUT=R/(sys.argv[1] if len(sys.argv)>1 else 'primary_run')
OUT.mkdir(exist_ok=True)
THR=0.042169650342858224
GATE=.90
DMAX=6.25
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def dump(name,x):
 (OUT/name).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=lambda x:float(x) if isinstance(x,np.number) else str(x))+'\n',encoding='utf8')
def csvout(name,rows):
 with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

checks=[]
for line in (FROZEN/'CODE_MANIFEST_v0.5.0.sha256').read_text(encoding='utf-8-sig').splitlines():
 if not line.strip() or line.startswith('#'):continue
 h,rel=line.split(None,1);p=FROZEN/rel.strip();ok=sha(p)==h;checks.append(dict(file=str(p),pass_sha=ok));assert ok,p
snapshot=R/'frozen_code'
if not snapshot.exists():
 shutil.copytree(FROZEN/'blindpd',snapshot/'blindpd',ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
for p in (FROZEN/'blindpd').glob('*.py'):assert sha(p)==sha(snapshot/'blindpd'/p.name)
sys.path.insert(0,str(snapshot))
from blindpd.io import SizeData
from blindpd.kk import block_kk,primary_modes

protocol=dict(analysis='frozen-rule primary-space reanalysis on already-seen candidate data; not a new independent blind validation',
 threshold=THR,raw_weight_gate=GATE,Delta_max=DMAX,threshold_variants={'lo':THR/3,'mid':THR,'hi':3*THR},
 physics_and_generator='N10 g=0.9437; original complete-precision coefficients, alpha and E0',
 parity_anchor='same N,g,pair,L,C2,X; unique old physical-P match within 1e-8 energy, opposite-P separation recorded',
 parity_propagation='KdagK preserves exact physical P and X. Connected components of entries >max(1e-8,100*known opposite-P noise) inherit old physical-P anchors; contradictions reject; no unanchored component assigned a guessed P.',
 numerical_propagation_tolerance_stability=[.1,1.,10.],
 conservative_bound='For each channel and X, any P-resolved retained eigenmode has lambda<=2*kappa_thr*max(Delta_source). Its primary span is contained in this larger spectral space, giving a raw-weight upper bound without assigning high-source P.',
 not_computed=['full microscopic cross-window overlap','coherent full P image','complete new descendant-family classification','final strict plotting admission'])
dump('PROTOCOL.json',protocol);dump('frozen_code_verification.json',checks)
parpath=OLD/'physics_Nle11_20261023/N10/parity.csv'
par=rd(parpath)
cal=json.loads((OLD/'kk_export_20261021/export/N10/meta.json').read_text(encoding='utf8'))['calibration']
class SD:
 def __init__(self,meta,edir):
  self.N=10;self.meta=meta;self.blocks=meta['blocks'];self.edges={(e['a'],e['b'],e['li'],e['lf']):e for e in meta['edges']};self.coeff=np.array(cal['coefficients']);self.alpha=cal['alpha'];self.E0=cal['E0'];self.export_dir=edir;self.parity={};self._cache={}
 def delta(self,E):return self.alpha*(np.asarray(E)-self.E0)
 def edge_arrays(self,a,b,li,lf):
  key=(a,b,li,lf)
  if key not in self._cache:
   e=self.edges[key];p=self.export_dir/e['bin'];assert sha(p)==e['bin_sha256'];nt,ns=e['nt'],e['ns'];r=np.fromfile(p,dtype='<f8');assert len(r)==2*nt*ns+4*ns
   A=r[:nt*ns].reshape(nt,ns,order='F');B=r[nt*ns:2*nt*ns].reshape(nt,ns,order='F');G=r[2*nt*ns:].reshape(2,2,ns,order='F')
   self._cache[key]=dict(M=self.coeff[0]*A+self.coeff[1]*B,full=np.einsum('i,ijs,j->s',self.coeff,G,self.coeff),sE=np.array(e['source_E']),tE=np.array(e['target_E']),sC2=np.array(e['source_C2']),tC2=np.array(e['target_C2']),
    frontier=np.inf if e['target_frontier'] is None else e['target_frontier'],atol=e['energy_atol'],status=e['target_status'],li=li,lf=lf)
  return self._cache[key]

parity_records=[];prop_checks=[];coverage=[];mode_rows=[];raw_rows=[];all_arrays={}
def prepare_sd(tag):
 m=json.loads((R/'exports'/tag/'N10/meta.json').read_text(encoding='utf8'));sd=SD(m,R/'exports'/tag/'N10');assert np.array_equal(np.array(m['calibration']['coefficients']),sd.coeff)
 anchors={}
 for key,b in sd.blocks.items():
  a,bb,L=map(int,re.findall(r'\d+',key));ref=[x for x in par if int(x['sA'])==a and int(x['sB'])==bb and int(x['L'])==L];P=np.zeros(len(b['energy']),int)
  for i,(E,C,X) in enumerate(zip(b['energy'],b['c2'],b['x'])):
   near=[x for x in ref if abs(float(x['energy'])-E)<1e-8 and abs(float(x['C2'])-C)<1e-5 and int(x['X'])==X];labels={int(x['P']) for x in near}
   if len(labels)==1:P[i]=next(iter(labels))
   gap=min((abs(float(x['energy'])-E) for x in ref if abs(float(x['C2'])-C)<1e-5 and int(x['X'])==X and P[i] and int(x['P'])!=P[i]),default=float('inf'))
   if P[i]:assert gap>1e-7,(tag,key,i,gap)
  anchors[key]=P.copy();sd.parity[key]=P
 for key,b in sd.blocks.items():
  a,bb,L=map(int,re.findall(r'\d+',key));blk=block_kk(sd,a,bb,L);P=sd.parity[key]
  for ch in blk['channels']:
   if not len(ch['guarded']):continue
   g=ch['guarded'];A=ch['K2'];pp=anchors[key][g];xx=np.array(b['x'])[g];known=pp!=0
   mask=known[:,None]&known[None,:]&(pp[:,None]!=pp[None,:]);noise=float(np.max(abs(A[mask]),initial=0));tol=max(1e-8,100*noise)
   assert noise<max(1e-7,1e-8*float(np.max(abs(A),initial=0))), (tag,key,ch['C2'],noise)
   versions=[]
   for scale in [.1,1.,10.]:
    adj=(abs(A)>tol*scale)&(xx[:,None]==xx[None,:]);seen=set();out=pp.copy();contradictions=0
    for i in range(len(g)):
     if i in seen:continue
     comp={i};stack=[i];seen.add(i)
     while stack:
      k=stack.pop()
      for jj in np.where(adj[k])[0]:
       j=int(jj)
       if j not in seen:seen.add(j);comp.add(j);stack.append(j)
     vals=set(pp[list(comp)])-{0}
     if len(vals)>1:contradictions+=1
     elif len(vals)==1:out[list(comp)]=next(iter(vals))
    assert contradictions==0,(tag,key,ch['C2'],scale)
    versions.append(out)
   # Only labels stable at all three numerical graph tolerances are adopted.
   agree=(versions[0]==versions[1])&(versions[1]==versions[2]);chosen=np.where(agree,versions[1],0)
   P[g]=chosen
   prop_checks.append(dict(setting=tag,block=key,C2=ch['C2'],guarded=len(g),direct_anchors=int(known.sum()),derived_labels=int(np.sum((chosen!=0)&~known)),unknown=int(np.sum(chosen==0)),known_cross_P_noise=noise,tolerance=tol,three_tolerance_labels_identical=bool(np.all(agree))))
  sd.parity[key]=P
  for i,p in enumerate(P):parity_records.append(dict(setting=tag,block=key,index=i+1,energy=b['energy'][i],C2=b['c2'][i],X=b['x'][i],P=int(p),source='old isolated physical-parity level' if anchors[key][i] else ('exact KdagK symmetry propagation; not new PH matvec' if p else 'unknown; not guessed')))
 return sd

def analyse_primary(sd,tag):
 rows=[];mrows=[]
 for key,b in sd.blocks.items():
  a,bb,L=map(int,re.findall(r'\d+',key));blk=block_kk(sd,a,bb,L);E=np.array(b['energy']);Dl=sd.delta(E)
  for ch in blk['channels']:
   g=ch['guarded'];score={lab:np.zeros(len(E)) for lab in ['lo','mid','hi']};upper={lab:np.zeros(len(E)) for lab in ['lo','mid','hi']}
   for sec in ch['sectors']:
    for lab,t in [('lo',THR/3),('mid',THR),('hi',3*THR)]:
     modes,Q=primary_modes(sd,blk,sec,t);score[lab][sec['ids']]=np.sum(Q*Q,axis=1)
     all_arrays[f'{tag}_{key}_C{ch["C2"]}_X{sec["X"]}_P{sec["P"]}_{lab}_ids']=sec['ids'];all_arrays[f'{tag}_{key}_C{ch["C2"]}_X{sec["X"]}_P{sec["P"]}_{lab}_Q']=Q
     if lab=='mid':
      for num,m in enumerate(modes):
       if m['Delta']>DMAX:continue
       row={k:m[k] for k in ['energy','Delta','sigma_Delta','K2','kappa','dominant_index','dominant_weight']};row.update(setting=tag,block=key,L=L,C2=ch['C2'],X=sec['X'],P=sec['P'],mode=num,source_count=len(sec['ids']),parity_known=sec['P']!=0)
       mrows.append(row);all_arrays[f'{tag}_{key}_C{ch["C2"]}_X{sec["X"]}_P{sec["P"]}_m{num}_q']=m['vec']
   if len(g):
    for x in sorted(set(np.array(b['x'])[g])):
     sel=np.where(np.array(b['x'])[g]==x)[0];gx=g[sel];A=ch['K2'][np.ix_(sel,sel)];w,U=np.linalg.eigh(A);maxD=max(float(np.max(Dl[gx])),0)
     for lab,t in [('lo',THR/3),('mid',THR),('hi',3*THR)]:
      keep=w<=2*t*maxD;upper[lab][gx]=np.sum(U[:,keep]**2,axis=1)
   for i in ch['all_ids']:
    if Dl[i]>DMAX:continue
    p=int(sd.parity[key][i]);guard=bool(i in g);robust=bool(min(score[k][i] for k in score)>=GATE)
    rows.append(dict(setting=tag,block=key,L=L,C2=ch['C2'],X=int(b['x'][i]),P=p,index=i+1,energy=float(E[i]),Delta=float(Dl[i]),guarded=guard,
      w_primary=float(score['mid'][i]),w_primary_thr_lo=float(score['lo'][i]),w_primary_thr_hi=float(score['hi'][i]),
      conservative_upper_lo=float(upper['lo'][i]),conservative_upper_mid=float(upper['mid'][i]),conservative_upper_hi=float(upper['hi'][i]),
      weight_gate_all3_pass=robust,primary_gate_status='unknown_physical_parity' if not p else ('insufficient_lowering_coverage' if not guard else ('weight_pass_pending_family_and_window_review' if robust else 'fails_primary_weight_gate')),
      phys_level_key=f'N10:C{ch["C2"]}:L{L}:P{p:+d}:{E[i]:.7f}'))
   coverage.append(dict(setting=tag,block=key,L=L,C2=ch['C2'],all_source_count=len(ch['all_ids']),guarded=len(g),excluded=len(ch['excluded']),missing_L=';'.join(map(str,blk['missing_L'])),sector_coupling_max=ch.get('sector_coupling_max','')))
 return rows,mrows

t0=time.monotonic()
oldsd=SizeData(str(OLD/'kk_export_20261021/export/N10'),str(OLD/'physics_Nle11_20261023/N10'),10)
oldrows,oldmodes=analyse_primary(oldsd,'OLD_FULL')
formal=rd(ROOT/'manuscript_merge_20261030/data/N10_N11_formal_low_spin_spectrum.csv')
oldlookup={(x['block'].rsplit('_L',1)[0],x['phys_level_key']):x for x in oldrows}
reg=[]
for x in formal:
 if int(float(x['N']))!=10:continue
 y=oldlookup.get((x['block'],x['phys_level_key']))
 if y:
  reg.append(dict(key=x['phys_level_key'],block=x['block'],max_weight_error=max(abs(float(x[k])-y[k]) for k in ['w_primary','w_primary_thr_lo','w_primary_thr_hi'])))
csvout('old_baseline_primary_regression.csv',reg)
if not reg or max(x['max_weight_error'] for x in reg)>=1e-9:
 print('BASELINE_REGRESSION_DIAGNOSTIC',sorted(reg,key=lambda x:x['max_weight_error'],reverse=True)[:10],flush=True)
 raise RuntimeError('Baseline primary regression mismatch; new windows not run')
dump('old_baseline_primary_regression.json',dict(rows=len(reg),max_weight_error=max(x['max_weight_error'] for x in reg),pass_regression=True))
raw_rows+=oldrows;mode_rows+=oldmodes
for tag in ['S0','T2','W1','W2']:
 sd=prepare_sd(tag);rr,mm=analyse_primary(sd,tag);raw_rows+=rr;mode_rows+=mm
 print(tag,'raw',len(rr),'modes',len(mm),'weight-pass',sum(x['weight_gate_all3_pass'] and x['P']!=0 for x in rr),flush=True)

targets=[('rep14_L1',5,1,1,5.9,6.25),('rep30_L2',9,2,-1,4.2,4.8),('rep55_L2',14,2,1,5.5,6.0)]
selected=[];mselected=[]
for label,c,L,P,lo,hi in targets:
 for x in raw_rows:
  if x['C2']==c and x['L']==L and x['P']==P and lo<x['Delta']<hi:
   selected.append(dict(candidate=label,**x))
 for x in mode_rows:
  if x['C2']==c and x['L']==L and x['P']==P and lo<x['Delta']<hi:
   mselected.append(dict(candidate=label,**x))
summary=[]
common_blocks={x['block'] for x in raw_rows if x['setting']=='S0'}
for label,*_ in targets:
 for tag in ['OLD_FULL','S0','T2','W1','W2']:
  rr=[x for x in selected if x['candidate']==label and x['setting']==tag and x['block'] in common_blocks]
  if not rr:continue
  # Select only for summary after every raw weight was computed; no parameter is changed.
  best=max(rr,key=lambda x:x['w_primary']);summary.append(dict(candidate=label,setting=tag,max_raw_primary_weight=best['w_primary'],corresponding_raw_Delta=best['Delta'],block=best['block'],
   w_primary_thr_lo=best['w_primary_thr_lo'],w_primary_thr_hi=best['w_primary_thr_hi'],conservative_upper_mid=best['conservative_upper_mid'],conservative_upper_hi=best['conservative_upper_hi'],
   any_robust_weight_pass=any(x['weight_gate_all3_pass'] for x in rr),n_raw_records=len(rr),comparison_scope='same new-run source blocks; old s2_s2 copy excluded from summary',
   max_conservative_upper_mid_over_raw_records=max(x['conservative_upper_mid'] for x in rr),max_conservative_upper_hi_over_raw_records=max(x['conservative_upper_hi'] for x in rr)))
channel_summary=[]
for label,c,L,P,*_ in targets:
 for tag in ['OLD_FULL','S0','T2','W1','W2']:
  rr=[x for x in raw_rows if x['setting']==tag and x['C2']==c and x['L']==L and x['P']==P and x['block'] in common_blocks]
  channel_summary.append(dict(candidate=label,setting=tag,Delta_max=DMAX,n_raw_copy_records=len(rr),max_w_primary=max(x['w_primary'] for x in rr),
   max_conservative_upper_mid=max(x['conservative_upper_mid'] for x in rr),max_conservative_upper_hi=max(x['conservative_upper_hi'] for x in rr),n_weight_gate_all3_pass=sum(x['weight_gate_all3_pass'] for x in rr)))
csvout('raw_primary_weights_all_copies.csv',raw_rows);csvout('projected_primary_modes.csv',mode_rows);csvout('target_raw_weights.csv',selected);csvout('target_projected_modes.csv',mselected);csvout('three_channel_summary.csv',summary)
csvout('physical_parity_input_provenance.csv',parity_records);csvout('parity_propagation_checks.csv',prop_checks);csvout('channel_coverage.csv',coverage)
csvout('entire_target_channel_summary.csv',channel_summary)
np.savez_compressed(OUT/'primary_subspaces_and_modes.npz',**all_arrays)
assert all(x['w_primary']<=x['conservative_upper_mid']+1e-7 for x in raw_rows if x['guarded'] and x['P']!=0)
dump('MANIFEST.json',dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,threshold=THR,raw_gate=GATE,elapsed_seconds=time.monotonic()-t0,
 source_code_manifest=sha(FROZEN/'CODE_MANIFEST_v0.5.0.sha256'),code_files={p.name:sha(p) for p in (snapshot/'blindpd').glob('*.py')},
 export_meta_sha={tag:sha(R/'exports'/tag/'N10/meta.json') for tag in ['S0','T2','W1','W2']},old_parity_sha=sha(parpath),
 script_sha=sha(Path(__file__)),new_eigen_solves=0,new_cluster_jobs=0,full_new_family_classification=False,physical_parity_measurement='old measured anchors + exact-symmetry propagation; no new PH matvec'))
print(json.dumps(summary,ensure_ascii=False),flush=True)
