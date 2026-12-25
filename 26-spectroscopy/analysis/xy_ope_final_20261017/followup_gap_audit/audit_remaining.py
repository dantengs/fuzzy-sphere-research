"""Read-only clarification of numerical gaps; does not submit any jobs."""
from pathlib import Path
import pandas as pd
import re,json,hashlib

BASE=Path(__file__).resolve().parent
RELEASE=BASE.parent
ep=RELEASE/'tables/expected_channels.csv'
mp=RELEASE/'combined_tables/missing_channels.csv'
e=pd.read_csv(ep,low_memory=False)
m=pd.read_csv(mp,low_memory=False)
known=m.groupby(['N','channel_key']).coefficient_available_any_protocol.max().to_dict()
e['available_current_or_historical_value']=[bool(r.channel_available_any_route) or bool(known.get((r.N,r.channel_key),False)) for r in e.itertuples()]
def parity(key):return int(re.search(r'\|P([+-]1)\|',key)[1])
e['X_parity']=[parity(k) for k in e.X_operator_key]
e['Z_parity']=[parity(k) for k in e.Z_operator_key]
e['insertion_parity']=e.route.map({'phi':-1,'T':1,'S':1})
e['parity_forbidden']=e.X_parity*e.Z_parity*e.insertion_parity==-1
q=e[(e.status=='missing')&~e.available_current_or_historical_value&~e.parity_forbidden].copy()
classes={
 'eligible_component_matrix_not_extracted':'saved_eligible_sector_but_candidate_contraction_not_extracted',
 'no_shared_saved_sector_component':'no_shared_saved_candidate_component; inspect_half_or_other_flavour_components',
 'shared_component_not_in_extraction_scope':'S_insertion_not_applied_in_non00_sector'}
q['work_class']=q.reason.map(classes)
q['interpretation']='candidate numerical value unavailable; not necessarily nonzero or a new eigensolve'
q=q.sort_values(['N','reason','route','channel'])
q.to_csv(BASE/'remaining_candidate_values.csv',index=False)
counts=q.groupby(['N','reason']).size().unstack(fill_value=0)
counts['total']=counts.sum(axis=1)
counts.to_csv(BASE/'counts_by_N.csv')
u=e[(e.status=='measured_unusable')&~e.available_current_or_historical_value&~e.parity_forbidden].copy()
u.to_csv(BASE/'already_measured_but_unusable.csv',index=False)
legacy=m[m.legacy_profile_missing_size.fillna(False)].copy()
legacy.to_csv(BASE/'legacy_N5_missing_points.csv',index=False)
summary=dict(date='2026-10-17 Asia/Shanghai',actions='local_read_only_analysis_no_jobs',
 scope='catalogue scalar source Delta<=5,target Delta<=6.6,spin<=4,phi/S_even/T14 insertion; KK candidate identities',
 unavailable_candidate_size_records=len(q),cross_N_candidate_channel_keys=int(q.channel_key.nunique()),
 by_reason=q.reason.value_counts().to_dict(),by_N=counts.to_dict('index'),
 already_measured_unusable_records=len(u),already_measured_unusable_by_reason=u.reason.value_counts().to_dict(),
 legacy_missing_N5_records=len(legacy),
 cautions=['Counts describe candidate-channel/size records, not distinct known nonzero CFT OPEs or job counts',
 'no_shared_saved_sector_component can require basis-component transport or identity work, not necessarily a fresh matrix action',
 'eligible_component rows may be skipped because projected source support fails the Delta5/tail-weight rule; inspect cached columns before new action',
 'Historical missing N5 records do not prove that a corresponding finite-N state exists',
 'No existing release tables are modified; group/Bose forbidden and parity-forbidden entries excluded here'],
 input_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in (ep,mp)})
(BASE/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps(summary,ensure_ascii=True,indent=2))
