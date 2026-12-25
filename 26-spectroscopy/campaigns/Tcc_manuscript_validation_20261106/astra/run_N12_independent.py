import sys,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
repo=Path(r'E:/CodeXFiles/fuzzy sphere计算优化/.agent-worktrees/Tcc_manuscript_validation_20261106/Tcc_v0.0.1')
sys.path.insert(0,str(repo/'analysis/hardgate_v052'))
from blindpd.io import SizeData,READ_LOG,tree_hashes
from blindpd.spectrum import analyse_size
from blindpd.kk import block_kk
from blindpd.thresholds import valley_threshold
root=Path(r'E:/CodeXFiles/fuzzy sphere计算事务/Tcc_manuscript_validation_20261106');out=root/'astra/v052_N12_independent';out.mkdir(exist_ok=False)
cfg=json.loads((root/'astra/config/original_N5_N12.json').read_text())
freeze=json.loads((repo/'analysis/hardgate_v052/freeze.json').read_text())
for p,h in freeze['files_sha256'].items():assert hashlib.sha256((repo/'analysis/hardgate_v052'/p).read_bytes()).hexdigest()==h
pool=[]
for N in cfg['kappa_rule']['pool_sizes']:
 sd=SizeData(str(Path(cfg['kk_export'])/f'N{N}'),str(Path(cfg['physics'])/f'N{N}'),N)
 for key in sd.blocks:
  a,b,L=int(key[1]),int(key[4]),int(key.split('L')[1])
  if L>cfg['L_max']:continue
  for ch in block_kk(sd,a,b,L)['channels']:
   for s in ch['sectors']:pool+=list(s['kappa'][s['Delta_bar']<=cfg['Delta_max']])
thr,info=valley_threshold(pool,tuple(cfg['kappa_rule']['search_range']))
N=12;sd=SizeData(str(Path(cfg['kk_export'])/'N12'),str(Path(cfg['physics'])/'N12'),N);par=pd.read_csv(Path(cfg['physics'])/'N12/parity.csv')
start=tree_hashes([str(Path(cfg['kk_export'])/'N12'),str(Path(cfg['physics'])/'N12')])
pr,rw,fm,g,mv=analyse_size(sd,cfg,thr,par)
end=tree_hashes([str(Path(cfg['kk_export'])/'N12'),str(Path(cfg['physics'])/'N12')]);assert start==end
for name,rows in [('primary_modes',pr),('raw_levels',rw),('family_spans',fm)]:pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
def encode(x):
 if isinstance(x,np.ndarray):return x.tolist()
 if isinstance(x,np.generic):return x.item()
 raise TypeError(type(x).__name__)
np.savez_compressed(out/'mode_vectors.npz',**{str(m['pid']):m['vec'] for m in mv if m is not None})
(out/'gates.json').write_text(json.dumps(g,default=encode,indent=2),encoding='utf-8')
base=pd.read_csv(root/'blind_base_v051_N5_N12/run/raw_levels_all_copies.csv');base=base[base.N==12].reset_index(drop=True);now=pd.DataFrame(rw)
keys=['N','block','L','C2','X','P','basis_index']
comp=now.merge(base,on=keys,suffixes=('_new','_old'),validate='one_to_one',indicator=True)
changes=comp[(comp.cls_new!=comp.cls_old)|(abs(comp.w_primary_new-comp.w_primary_old)>1e-10)|(abs(comp.w_descendant_new-comp.w_descendant_old)>1e-10)]
changes.to_csv(out/'baseline_changes.csv',index=False)
receipt={'status':'complete_for_frozen_v052_N12_integer_analysis','not_a_pass_for_N11':True,'N':12,'primary_modes':len(pr),'raw_levels':len(rw),'family_spans':len(fm),'threshold':thr,'threshold_pool_sizes':cfg['kappa_rule']['pool_sizes'],'threshold_pool_modes':len(pool),'source_meta_sha256':sd.input_hashes['meta.json'],'source_scope':'current local audit input N12 main-chain export; no stageB substitution, no threshold retuning','comparison_rows':len(comp),'baseline_rows':len(base),'changed_rows':len(changes),'inputs_start_end_identical':True,'inputs_sha256':start,'binaries_read_sha256':READ_LOG,'freeze_sha256':hashlib.sha256((repo/'analysis/hardgate_v052/freeze.json').read_bytes()).hexdigest()}
(out/'RECEIPT.json').write_text(json.dumps(receipt,indent=2),encoding='utf-8');print(json.dumps({k:v for k,v in receipt.items() if 'sha256' not in k},indent=2))
