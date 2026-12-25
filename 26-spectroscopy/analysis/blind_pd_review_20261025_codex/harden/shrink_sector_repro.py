import sys,pathlib,json
import numpy as np
root=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.4.0_hardening_20261025')
sys.path.insert(0,str(root))
from blindpd.io import SizeData
from blindpd.harden import ShrunkSizeData
from blindpd.kk import block_kk,primary_modes
cfg=json.loads(pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\config\gate090.json').read_text(encoding='utf8'))
thr=.042169650342858224
rows=[]
for N,a,b,L,C,X,P in [(5,2,2,0,20,-1,-1),(6,0,1,2,15,0,-1)]:
 sd=SizeData(str(pathlib.Path(cfg['kk_export'])/f'N{N}'),str(pathlib.Path(cfg['physics'])/f'N{N}'),N)
 for dd in [0,.25,.5]:
  ss=sd if dd==0 else ShrunkSizeData(sd,dd)
  key=f's{a}_s{b}_L{L}'
  if key not in ss.blocks:
   print(N,dd,'BLOCK ABSENT');continue
  blk=block_kk(ss,a,b,L)
  ids=(abs(blk['C2']-C)<1e-5)&(blk['X']==X)&(blk['P']==P)
  ch=next((ch for ch in blk['channels'] if ch['C2']==C),{'sectors':[]})
  sec=next((s for s in ch['sectors'] if s['X']==X and s['P']==P),None)
  row=dict(N=N,dDelta=dd,block=key,sector_states=int(ids.sum()),guarded_sector_states=0 if sec is None else len(sec['ids']),selected_modes=0 if sec is None else len(primary_modes(ss,blk,sec,thr)[0]))
  rows.append(row);print(row)
pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\harden\shrink_sector_repro.json').write_text(json.dumps(rows,indent=2),encoding='utf8')

