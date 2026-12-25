import json,sys,traceback
from pathlib import Path
import numpy as np,pandas as pd
repo=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_manuscript_validation_20261106/Tcc_v0.0.1')
sys.path.insert(0,str(repo/'analysis/hardgate_v052'))
from blindpd.io import SizeData,READ_LOG
from blindpd.spectrum import Basis,analyse_size,conj_factor
root=Path(r'E:/CodeXFiles/fuzzy sphere计算事务/Tcc_manuscript_validation_20261106')
out=root/'astra'
cfg=json.loads((root/'blind_base_v051_N5_N12/run/MANIFEST.json').read_text(encoding='utf-8'))['config']
thr=json.loads((root/'blind_base_v051_N5_N12/run/gates.json').read_text())['kappa_threshold']
N=11
sd=SizeData(str(Path(cfg['kk_export'])/f'N{N}'),str(Path(cfg['physics'])/f'N{N}'),N)
par=pd.read_csv(Path(cfg['physics'])/f'N{N}'/'parity.csv')
bases={L:Basis(sd,0,0,L,par) for L in range(5)}
for _ in range(4):
 for L,b in bases.items(): b.fix_signs(sd,0,0,L,bases)
report={'N':N,'threshold':thr,'windows':{},'unresolved':[]}
for L,b in bases.items():
 report['windows'][str(L)]=b.fix_signs(sd,0,0,L,bases)
 for j in np.flatnonzero((b.to_blk>=0)&np.isnan(b.sign)):
  i=int(b.to_blk[j]); row={'L':L,'target_index':int(j)+1,'block_index':i+1,'energy':float(b.E[j]),'Delta':float(sd.delta(b.E[j])),'C2':float(b.C2[j]),'X':int(b.X[j]),'P':int(b.P[j]),'sha_evidence':[],'reciprocal':[]}
  for k,e in sd.edges.items():
   if k[:2]!=(0,0) or k[3]!=L:continue
   source_edges=[ee for kk,ee in sd.edges.items() if kk[:3]==(0,0,L)]
   for se in source_edges[:1]:
    row['sha_evidence'].append({'edge':e['key'],'target_sha':e['identity']['target_sha'] if 'identity' in e else e.get('target_sha'),'target_colsha':e.get('target_colsha',[None]*len(b.E))[j],'source_colsha':se.get('source_colsha',[None]*len(b.blockE))[i],'equal':bool(e.get('target_colsha') is not None and se.get('source_colsha') is not None and e['target_colsha'][j]==se['source_colsha'][i])})
   Lx=k[2]
   if Lx==L or (0,0,L,Lx) not in sd.edges:continue
   f=sd.edge_arrays(*k); re=sd.edge_arrays(0,0,L,Lx)
   if re['status'] in ('reused_run_window','block_top_frontier'):revb=re['M']
   else:
    bx=bases[Lx];revb=np.zeros((len(bx.blockE),re['M'].shape[1]));ok=(bx.to_blk>=0)&~np.isnan(bx.sign);revb[bx.to_blk[ok]]=bx.sign[ok,None]*re['M'][ok]
   fr=f['M'][j];rv=revb[:,i]/conj_factor(Lx,L)
   valid=(np.abs(fr)>=1e-6)&(np.abs(rv*conj_factor(Lx,L))>=1e-6)
   u=int(np.argmax(np.abs(fr)))
   row['reciprocal'].append({'partner_L':Lx,'max_fwd':float(np.max(abs(fr))),'argmax_block_index':u+1,'rev_at_argmax':float(revb[u,i]),'eligible_pairs':int(valid.sum()),'ratios_eligible':(rv[valid]/fr[valid]).tolist()})
  report['unresolved'].append(row)
orig=Basis.to_block
fail=[]
def trace_map(self,V,nblock):
 try:return orig(self,V,nblock)
 except ValueError:
  m=(self.to_blk>=0)&np.isnan(self.sign)
  active=np.any(V!=0,axis=tuple(range(1,V.ndim))) if V.ndim>1 else V!=0
  fail.append({'basis':self.key,'unresolved_active_target_indices':(np.flatnonzero(m&active)+1).tolist(),'amplitudes':V[m&active].tolist(),'traceback':traceback.format_exc()})
  raise
Basis.to_block=trace_map
try:analyse_size(sd,cfg,thr,par)
except ValueError as e:report['analysis_failure']=str(e)
report['active_failure']=fail
report['inputs_read_sha256']=READ_LOG
(out/'N11_phase_trace.json').write_text(json.dumps(report,indent=2,ensure_ascii=False),encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k!='inputs_read_sha256'},indent=2))
