import sys,pathlib,json
import numpy as np,pandas as pd
root=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.4.0_hardening_20261025')
sys.path.insert(0,str(root))
from blindpd.io import SizeData
from blindpd.harden import ShrunkSizeData
from blindpd.kk import block_kk,primary_modes
cfg=json.loads(pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\config\gate090.json').read_text(encoding='utf8'))
m=pd.read_csv(root/'results/harden_v1_on_gate090/T7_primary_modes_status.csv');w=pd.read_csv(root/'results/harden_v1_on_gate090/T3_window_shrink_modes.csv')
w=w.merge(m[['N','pid','block','L','C2','X','P','mode_status']],on=['N','pid']);w=w[(~w.sector_present)&(w.Delta<=6.25)]
rows=[]
for N,wn in w.groupby('N'):
 sd=SizeData(str(pathlib.Path(cfg['kk_export'])/f'N{N}'),str(pathlib.Path(cfg['physics'])/f'N{N}'),int(N))
 for dd,wdd in wn.groupby('dDelta'):
  ss=ShrunkSizeData(sd,dd)
  for r in wdd.itertuples():
   key=f'{r.block}_L{r.L}'
   if key not in ss.blocks:continue
   blk=block_kk(ss,int(r.block[1]),int(r.block[4]),r.L)
   ids=(abs(blk['C2']-r.C2)<1e-5)&(blk['X']==r.X)&(blk['P']==r.P)
   if ids.any():
    ch=next((ch for ch in blk['channels'] if ch['C2']==r.C2),{'sectors':[]})
    sec=next((s for s in ch['sectors'] if s['X']==r.X and s['P']==r.P),None)
    rows.append(dict(N=int(N),pid=r.pid,dDelta=dd,block=key,C2=r.C2,X=r.X,P=r.P,Delta=r.Delta,mode_status=r.mode_status,sector_states=int(ids.sum()),guarded_sector_states=0 if sec is None else len(sec['ids']),selected_modes=0 if sec is None else len(primary_modes(ss,blk,sec,.042169650342858224)[0])))
print(json.dumps(rows,indent=2));pd.DataFrame(rows).to_csv(pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\harden')/'surviving_sectors_no_primary.csv',index=False)
