import sys, json, hashlib, copy
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis')
BRANCH = ROOT/'blind_pd_pipeline_v0.4.0_hardening_20261025'
RUN = Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090')
OUT = Path(__file__).parent
sys.path.insert(0, str(BRANCH))
from blindpd.spectrum import analyse_size, _orth
from blindpd.io import SizeData
from blindpd.kk import primary_modes

cfg = json.loads((RUN.parent.parent/'config/gate090.json').read_text(encoding='utf-8'))
thr = json.loads((RUN/'gates.json').read_text())['kappa_threshold']
hr = BRANCH/'results/harden_v1_on_gate090'
raw = pd.read_csv(RUN/'raw_levels_all_copies.csv')
prim = pd.read_csv(RUN/'primary_modes_all_copies.csv')
t1 = pd.read_csv(hr/'T1_raw_copies_dual_pass.csv')
span = pd.read_csv(hr/'T1_span_overlap_by_sector.csv')
hist = pd.read_csv(hr/'T4_threshold_rule_variants.csv')
dual = raw[raw.guarded & (raw.w_primary>=.9) & (raw.w_descendant>=.9)]
res = {'dual_count': len(dual), 'dual_by_N': dual.groupby('N').size().to_dict(),
       'dual_labels':dual.cls.value_counts().to_dict(), 'dual_phys': t1[t1.dual_pass].phys_level_key.nunique(),
       'overcomplete': int(span.triage.eq('overcomplete').sum()),
       'hist_range': [hist.threshold.min(),hist.threshold.max()], 'valley_counts': [int(hist.valley_count.min()),int(hist.valley_count.max())],
       'rotated_kappa_over_threshold':int((prim.kappa>thr+1e-12).sum()),
       'rotated_kappa_max':float(prim.kappa.max())}
res['dual_overcomplete'] = int(dual.merge(span,on=['N','block','L','C2','X','P']).triage.eq('overcomplete').sum())
rows=[]; pool=[]; null_ignored={}; basis_issues=[]; near_examples=[]
for N in cfg['sizes']:
    sd=SizeData(str(Path(cfg['kk_export'])/f'N{N}'),str(Path(cfg['physics'])/f'N{N}'),N)
    par=pd.read_csv(Path(cfg['physics'])/f'N{N}'/'parity.csv')
    ex={}
    pr,rw,fm,g,mv=analyse_size(sd,cfg,thr,par,ex)
    for (a,b,L),v in ex.items():
        bs=v['basis']
        mapped=bs.to_blk[bs.to_blk>=0]
        if len(set(mapped))!=len(mapped) or np.isnan(bs.sign[bs.to_blk>=0]).any():
            basis_issues.append([N,a,b,L,'duplicate_or_unresolved'])
        for ch in v['blk']['channels']:
            for sec in ch['sectors']:
                if N in cfg['kappa_rule']['pool_sizes'] and L<=cfg['L_max']:
                    pool.extend(sec['kappa'][sec['Delta_bar']<=cfg['Delta_max']])
        for s in span[(span.N==N)&(span.block==f's{a}_s{b}')&(span.L==L)].itertuples():
            ids=np.where((abs(bs.C2-s.C2)<1e-5)&(bs.X==s.X)&(bs.P==s.P))[0]
            # Include only family columns with substantial support in this sector, avoiding cross-sector roundoff.
            cols=[]
            for _,_,B in v['fam']:
                cols += [B[ids,j] for j in range(B.shape[1]) if np.linalg.norm(B[ids,j])>.5]
            if not cols: continue
            vals=np.linalg.svd(np.array(cols).T,compute_uv=False)
            keep=vals>max(1e-6,1e-6*vals[0]); weak=keep&(vals<=.5)
            rows.append(dict(N=N,block=f's{a}_s{b}',L=L,C2=s.C2,X=s.X,P=s.P,triage=s.triage,ncols=len(cols),rank=int(keep.sum()),strong=int((vals>.5).sum()),weak=int(weak.sum()),smin=float(vals[keep].min()),sector_dim=s.sector_dim,primary_dim=s.primary_dim))
    if N==5:
        alt=copy.deepcopy(cfg); alt['family_rule']['null_singular_value']=1000; alt['L_max']=0
        ap,ar,af,ag,am=analyse_size(sd,alt,thr,par,{})
        null_ignored={'baseline_family_rows':len(fm),'altered_family_rows':len(af),'same_raw_classes':all(x['cls']==y['cls'] for x,y in zip(rw,ar)), 'same_wD':max(abs(x['w_descendant']-y['w_descendant']) for x,y in zip(rw,ar))==0,'max_L_with_cfg_zero':max(x['L'] for x in ar)}
    print(f'audited N{N}',flush=True)
df=pd.DataFrame(rows); df.to_csv(OUT/'family_singular_audit.csv',index=False)
res['near_duplicate']={str(k):{'sectors':len(g),'sectors_with_weak':int(g.weak.gt(0).sum()),'weak_directions':int(g.weak.sum()),'ncols':int(g.ncols.sum()),'kept':int(g['rank'].sum()),'strong':int(g.strong.sum())} for k,g in df.groupby(df.triage.eq('overcomplete'))}
res['basis_issues']=basis_issues
res['ignored_config_reproduction']=null_ignored
from blindpd.thresholds import valley_threshold
res['recomputed_threshold'],res['threshold_info']=valley_threshold(pool,tuple(cfg['kappa_rule']['search_range']),cfg['kappa_rule']['bin_width_log10'])
# A near-redundant pair is promoted into the complete 2D descendant space.
A=np.array([[1,1],[0,.01]],float); A[:,1]/=np.linalg.norm(A[:,1]); Q=_orth(A)
res['synthetic_allD']={'singular_values':np.linalg.svd(A,compute_uv=False).tolist(),'rank':Q.shape[1],'wD_second_state':float(np.sum(Q[1]**2)),'max_single_family_weight_second_state':float(np.max(A[1]**2))}
json.dump(res,open(OUT/'review_core_results.json','w',encoding='utf-8'),indent=2,ensure_ascii=False,default=lambda x:x.item())
print(json.dumps(res,indent=2,ensure_ascii=False,default=lambda x:x.item()))
