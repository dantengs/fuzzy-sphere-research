exec(compile((__import__('pathlib').Path(__file__).parent/'review_core.py').read_text(encoding='utf-8').split('rows=[];')[0], 'setup', 'exec'))
from blindpd.spectrum import Basis
details={}
details['dual_triage_rows']=dual.merge(span,on=['N','block','L','C2','X','P'])[['N','block','L','C2','X','P','Delta','triage','w_primary','w_descendant']].to_dict('records')
sd=SizeData(str(Path(cfg['kk_export'])/'N11'),str(Path(cfg['physics'])/'N11'),11)
par=pd.read_csv(Path(cfg['physics'])/'N11'/'parity.csv'); ex={}
pr,rw,fm,g,mv=analyse_size(sd,cfg,thr,par,ex)
bs=ex[(0,0,2)]['basis']; ids=np.where((bs.to_blk>=0)&np.isnan(bs.sign))[0]
details['N11_L2_unresolved']=[dict(basis_index=int(i+1),block_index=int(bs.to_blk[i]+1),Delta=float(sd.delta(bs.E[i])),C2=float(bs.C2[i]),X=int(bs.X[i]),P=int(bs.P[i])) for i in ids]
details['N11_L2_duplicate_map']=len(bs.to_blk[bs.to_blk>=0])-len(set(bs.to_blk[bs.to_blk>=0]))
details['N11_gates']=[x for x in g['windows'] if x['key']=='s0_s0_L2']
# Reversing only unspecified relative gauges probes whether those placeholders influence exported in-window observables.
orig=Basis.fix_signs
def neg_unknown(self,*args,**kwargs):
    out=orig(self,*args,**kwargs)
    self.sign[np.isnan(self.sign)&(self.to_blk>=0)]=-1
    return out
Basis.fix_signs=neg_unknown
try:
    ap,ar,af,ag,am=analyse_size(sd,cfg,thr,par,{})
    details['unknown_sign_flipped']={'raw_class_changes':sum(x['cls']!=y['cls'] for x,y in zip(rw,ar)), 'wD_maxdiff':max(abs(x['w_descendant']-y['w_descendant']) for x,y in zip(rw,ar)), 'pnorm_maxdiff':max(abs(x['Pnorm_ratio']-y['Pnorm_ratio']) for x,y in zip(pr,ap) if np.isfinite(x['Pnorm_ratio']))}
except Exception as e:
    details['unknown_sign_flipped']={'exception':str(e)}
finally:
    Basis.fix_signs=orig
alg=pd.read_csv(hr/'T2_algebra_raw_states.csv')
algm=pd.read_csv(hr/'T2_algebra_primary_modes.csv')
valid=alg[(alg.coverage=='K_complete')&(alg.Delta>.1)]
details['pnorm']={'raw_window_fraction_min':valid.P_window_fraction.min(),'raw_window_fraction_median':valid.P_window_fraction.median(),'raw_under_90pct':int(valid.P_window_fraction.lt(.9).sum()),'raw_K_complete':len(valid),'primary_pnorm_above_1':int(prim.Pnorm_ratio.gt(1).sum()),'scalar_residual_quantiles':valid.rel_residual.abs().quantile([.5,.9,.99]).to_dict()}
df=pd.read_csv(OUT/'family_singular_audit.csv')
details['weak_by_triage']=df.groupby('triage').agg(sectors=('weak',lambda s:int(s.gt(0).sum())),directions=('weak','sum')).to_dict('index')
details['manifest_checks']={}
for root,manifest in [(ROOT/'blind_pd_pipeline','CODE_MANIFEST_v0.3.5.sha256'),(BRANCH,'CODE_MANIFEST_v0.4.0.sha256')]:
    for ln in (root/manifest).read_text().splitlines():
        h,f=ln.split(None,1);f=f.strip()
        if f in ['blindpd/spectrum.py','blindpd/kk.py','blindpd/thresholds.py','blindpd/harden.py']:
            details['manifest_checks'][str(root/f)]=hashlib.sha256((root/f).read_bytes()).hexdigest()==h
json.dump(details,open(OUT/'review_details_results.json','w',encoding='utf-8'),indent=2,ensure_ascii=False,default=lambda x:x.item())
print(json.dumps(details,indent=2,ensure_ascii=False,default=lambda x:x.item()))
