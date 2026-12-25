"""List signed diagonal tensor components that require a signed internal CG.

No production value is overwritten. No absolute value is taken after fitting.
"""
import csv
import json
import math
from oracle import HERE, fixture_suite

ROOT=HERE.parents[1]/'Nle10_stable_release_20261019/results/kk_update_20261019/ope'

def main():
    fixture_suite()
    with (ROOT/'per_N_selected.csv').open(encoding='utf-8-sig',newline='') as f:
        selected={r['raw_row_id'] for r in csv.DictReader(f)}
    rows=[]
    # Signs of the explicit invariant v_i G_ij v_j and tr(V^dag G V).
    signs={('5','s0_s0'):1,('5','half'):-1,
           ('14','s0_s0'):1,('14','half'):1,('14','s1_s1'):-1}
    with (ROOT/'per_N_rows.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            if r.get('route')!='T' or r.get('signed')!='True' or r.get('cg_status')!='supported':continue
            if not r.get('lambda_3j'):continue
            v=float(r['lambda_3j'])
            if not math.isfinite(v):continue
            sign=signs.get((r['X_rep'],r['sector']))
            rows.append({'raw_row_id':r['raw_row_id'],'N':r['N'],'namespace':r['namespace'],'sector':r['sector'],
              'source_file':r['source_file'],'source_csv_row':r['raw_row_id'].rsplit('row',1)[-1],
              'X_label':r['X_label'],'Z_label':r['Z_label'],'X_name':r['X_name'],'Z_name':r['Z_name'],
              'X_rep':r['X_rep'],'rank':r['rank'],'directed_route_key':r['directed_route_key'],
              'selected_for_route_fit':r['raw_row_id'] in selected,
              'component_me':r['me'],'normalization_Z':r['normalization_Z'],
              'cg_magnitude':r['cg_iso'],'reported_signed_lambda3j':v,
              'abs_finiteN_component_reduction':abs(v),
              'independent_signed_CG_sign':sign,
              'signed_invariant_lambda3j_if_phase_anchor_used':v/sign if sign else None,
              'verdict':'需限定','required_label':'signed_component_until_signed_invariant_CG_certified',
              'safe_handling':'retain component sign and magnitude at each N; signed invariant requires signed CG; do not abs a negative fitted intercept'})
    with (HERE/'affected_signed_tensor_components.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    summary={'rows':len(rows),'selected_rows':sum(r['selected_for_route_fit'] for r in rows),
      'rows_with_independent_lower_CG_sign':sum(r['independent_signed_CG_sign'] is not None for r in rows),
      'rows_with_proved_negative_CG_sign':sum(r['independent_signed_CG_sign']==-1 for r in rows),
      'N10_TTT_examples':[r for r in rows if r['N']=='10' and r['X_name']==r['Z_name']=='T']}
    (HERE/'component_sign_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(summary,ensure_ascii=False))

if __name__=='__main__':main()
