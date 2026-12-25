import pathlib,json,sys
import pandas as pd
import numpy as np
out=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_review_20261025_codex\harden')
b=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline_v0.4.0_hardening_20261025\results\harden_v1_on_gate090')
base=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\runs\gate090')
m=pd.read_csv(b/'T7_primary_modes_status.csv'); r=pd.read_csv(b/'T7_levels_revised.csv'); t=pd.read_csv(b/'T5_track_status.csv'); rep=pd.read_csv(base/'primaries_per_N.csv'); tr=pd.read_csv(base/'primary_tracks.csv');o=pd.read_csv(b/'T7_ope_rows_identity_status.csv',low_memory=False)
order=['conflict_mode_in_descendant_span','uncertain_near_short_descendant','uncertain_window','kappa_sensitive','no_flag']
phys=m.groupby('phys_id').mode_status.agg(lambda s:min(s,key=order.index))
first=m.drop_duplicates('phys_id').set_index('phys_id').mode_status
bad=first[first!=phys.reindex(first.index)]
print('first vs worst phys',len(bad));print(pd.concat([bad.rename('first'),phys.reindex(bad.index).rename('worst')],axis=1).to_string())
# recompute exact T5 but replace first with all-copy aggregation
rep=rep.merge(m.drop_duplicates('phys_id')[['phys_id','mode_status','window_status','near_short_consistent']],on='phys_id',how='left')
rep['worst']=rep.phys_id.map(phys)
lvl=r[r.primary_mode_phys_id.notna()].groupby('primary_mode_phys_id').revised_class.agg(lambda s:'|'.join(sorted(set(s))))
rep['dom']=rep.phys_id.map(lvl)
rows=[]
for x in tr.itertuples():
 g=rep[rep.track_id==x.track_id]
 conflict=(g.worst.eq(order[0]).any() or g.dom.fillna('').str.contains('ambiguous').any())
 st=('insufficient_points' if x.nN<3 else 'identity_ambiguous' if x.any_ambiguous else 'conflict' if conflict else 'near_short_candidate' if g.worst.eq(order[1]).any() else 'window_sensitive' if g.worst.eq(order[2]).any() else 'kappa_sensitive' if g.worst.eq(order[3]).any() else 'no_flag')
 old=t[t.track_id==x.track_id].iloc[0].track_status
 if st!=old: rows.append(dict(track_id=x.track_id,old=old,corrected=st))
print('changed tracks',rows);pd.DataFrame(rows).to_csv(out/'t5_changed_tracks.csv',index=False)
pd.concat([bad.rename('first'),phys.reindex(bad.index).rename('worst')],axis=1).to_csv(out/'t5_lost_copy_flags.csv')
print('rob false stable true',m[(m.robust_vector_x3==False)&m.stable_kappa_x3].mode_status.value_counts().to_dict())
print('null robust',m[m.robust_vector_x3.isna()].mode_status.value_counts().to_dict())
r['parent_mode_status']=r.parent_phys_id.map(phys)
p=r[r.cls.eq('descendant')&r.parent_mode_status.ne('no_flag')&r.parent_mode_status.notna()]
print('desc with flagged parent',len(p),p.groupby(['parent_mode_status','revised_class']).size().to_dict());p.to_csv(out/'descendants_flagged_parent.csv',index=False)
print('sector absent',m[m.window_status.eq('sector_absent')].groupby(['mode_status']).size().to_dict())
print('primary no mode map',r[r.cls.eq('primary')&r.primary_mode_status.isna()].shape)
print('OPE ok ambiguous tracks',o.columns.tolist())
print('manifest keys',json.loads((base/'MANIFEST.json').read_text(encoding='utf8')).keys())
