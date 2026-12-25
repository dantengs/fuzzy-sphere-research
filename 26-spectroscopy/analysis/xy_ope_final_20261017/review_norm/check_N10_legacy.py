import pandas as pd,json,math
from pathlib import Path
B=Path(__file__).resolve().parent.parent
c=pd.read_csv(B/'legacy_inputs/N10_cached_rows.csv');a=pd.read_csv(B/'tables/per_N_rows.csv',low_memory=False)
out=[];repc={'1':0,'5':2,'14':5,'30':9,'55':14}
for r in c.to_dict('records'):
    xl=f"kk_C2_{repc[str(r['X_rep'])]}_m{r['X_mode']}";zl=f"kk_C2_{repc[str(r['Y_rep'])]}_m{r['Y_mode']}"
    q=a[(a.N==10)&(a.sector=='s0_s0')&(a.insertion=='gamma2')&(a['rank']==4)&(a.X_label==xl)&(a.Z_label==zl)]
    expected=r['c_l']*abs(r['matrix_element'])/abs(r['normalization'])/r['CG']
    out.append({'x':xl,'y':zl,'target_Delta':r['Y_Delta'],'direct_replay_error':abs(expected-r['lambda']),
      'new_matching_rows':len(q),'same_profile_difference':float(abs(q.iloc[0]['lambda_trace']-r['lambda'])) if len(q) and pd.notna(q.iloc[0]['lambda_trace']) else None})
assert len(out)==13
assert max(r['direct_replay_error'] for r in out)<1e-12
assert sum(r['new_matching_rows']==1 for r in out)==10
assert max(r['same_profile_difference'] or 0 for r in out)<1e-10
(B/'review_norm/N10_cached_legacy_checks.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
