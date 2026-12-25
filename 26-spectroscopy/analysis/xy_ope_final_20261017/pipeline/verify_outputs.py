"""Independent arithmetic and scientific bookkeeping checks of merged tables.

Uses closed-form centered linear regression rather than the producer's least
squares design matrix. Run after merge: python verify_outputs.py TABLE_DIRECTORY
"""
import json
import math
from pathlib import Path
import sys
import numpy as np
import pandas as pd

def independent_fit(ns,ys):
    if len(ns)<4: return (math.nan,math.nan)
    x=1/np.array(ns,float); y=np.array(ys,float)
    xbar=x.mean(); ybar=y.mean(); sxx=np.dot(x-xbar,x-xbar)
    slope=np.dot(x-xbar,y-ybar)/sxx; intercept=ybar-slope*xbar
    resid=y-intercept-slope*x
    se=math.sqrt(np.dot(resid,resid)/(len(y)-2)*(1/len(y)+xbar*xbar/sxx))
    return intercept,se

def verify(folder):
    rows=pd.read_csv(folder/'per_N_rows.csv'); selected=pd.read_csv(folder/'per_N_selected.csv')
    routes=pd.read_csv(folder/'routes.csv'); final=pd.read_csv(folder/'final.csv')
    catalog=pd.read_csv(folder/'operator_catalog.csv'); missing=pd.read_csv(folder/'missing_channels.csv',low_memory=False)
    expected_table=pd.read_csv(folder/'expected_channels.csv')
    selection_channels=set(expected_table.loc[expected_table.status=='selection_forbidden','channel_key'])
    summary=json.loads((folder/'summary.json').read_text(encoding='utf-8'))
    cgpath=Path(summary['cg_evidence']['path'])
    products=json.loads(cgpath.read_text(encoding='utf-8')).get('tensor_products',{})
    errors=[]; maxdiff=0.; fitted=0
    def check(condition,message):
        if not condition: errors.append(message)
    check(rows.raw_row_id.is_unique,'raw input row IDs are not unique')
    check(catalog.kk_row_id.is_unique,'KK evidence row IDs are not unique')
    check(not selected.duplicated(['N','channel_key','route']).any(),'selected fit rows duplicate size/channel/route')
    check(set(selected.raw_row_id)<=set(rows.raw_row_id),'selected rows lose raw provenance')
    check(not rows.value_status.eq('exactly_zero').any(),'numeric exact-zero classification found')
    dims={'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'35p':35,'55':55,'81':81}
    for label,table in [('routes',routes),('final',final)]:
        required=[f'lambda_{conv}_{error}' for conv in ['iso','trace'] for error in ['err_main','route_diff','err_with_route','quadratic_sensitivity']]
        present=all(c in table for c in required)
        check(present,f'{label} missing normalization-specific error columns')
        if not present: continue
        for r in table.to_dict('records'):
            iso=1/math.sqrt(dims[str(r['C_rep'])]); k=r.get('trace_K',math.nan)
            for conv,scale in [('iso',iso),('trace',1/k if pd.notna(k) and k else math.nan)]:
                for field in ['err_main','route_diff','err_with_route','quadratic_sensitivity']:
                    value=r.get(field,math.nan); scaled=r[f'lambda_{conv}_{field}']
                    expected=value*abs(scale)
                    if math.isfinite(expected): check(math.isclose(scaled,expected,rel_tol=1e-10,abs_tol=1e-12),f'{label} {conv} {field} scale mismatch')
                    else: check(pd.isna(scaled),f'{label} undefined {conv} {field} populated')
    if 'operator_projection_factor' in rows:
        proj=rows[rows.operator_projection_factor.notna()]
        for r in proj.to_dict('records'):
            check(r['X_parity_eigenstate_verified'] and r['Z_parity_eigenstate_verified'],'projection used uncertified parity eigenstate')
            check(math.isclose(r['me'],r['operator_projection_factor']*r['me_unprojected'],rel_tol=1e-12,abs_tol=1e-12),'projected matrix element mismatch')
            if pd.notna(r['lambda_3j']) and pd.notna(r['lambda_3j_diagnostic']):
                check(math.isclose(r['lambda_3j'],r['operator_projection_factor']*r['lambda_3j_diagnostic'],rel_tol=1e-12,abs_tol=1e-12),'projected normalized value mismatch')
            if r['operator_projection_factor']==0:
                check(r['value_status']=='explicit_parity_projected_operator_zero','projected zero not explicitly identified')
    if len(final):
        check(not ((final.state_flags.fillna('')!='') & final.quality.eq('A')).any(),'unqualified A on flagged state')
        negative=(final.sign_convention=='magnitude_phase_not_fixed')&(final.lambda_3j_inf<0)
        check(final.loc[negative,'extrapolation_flags'].fillna('').str.contains('negative_intercept_of_magnitude_fit').all(),'negative magnitude-fit intercept lacks validity flag')
        check(final.loc[negative,'quality'].eq('unphysical_extrapolation').all(),'negative magnitude fit has healthy displayed quality')
        for convention in ['3j','iso','trace']:
            check(final.loc[negative,f'physical_lambda_{convention}_inf'].isna().all(),'negative magnitude fit has a physical OPE intercept')
        for f in final.itertuples():
            g=routes[routes.channel_key==f.channel_key]
            expected=min(g.route,key={'phi':0,'T':1,'S':2}.get)
            check(f.route==expected,f'route preference mismatch {f.channel_key}')
            if pd.notna(f.err_with_route):
                check(pd.notna(f.route_diff) and math.isclose(f.err_with_route,math.hypot(f.err_main,f.route_diff),rel_tol=1e-10,abs_tol=1e-12),f'route error mismatch {f.channel_key}')
            diffs=[]
            for alt in json.loads(f.alternative_routes):
                m=selected[(selected.channel_key==f.channel_key)&(selected.route==f.route)]
                a=selected[(selected.channel_key==f.channel_key)&(selected.route==alt['route'])]
                vm=dict(zip(m.N.astype(int),m.lambda_3j)); va=dict(zip(a.N.astype(int),a.lambda_3j))
                common=sorted(set(vm)&set(va)&set(range(6,12)))
                check(list(map(int,alt['common_Ns']))==common,f'route common size mismatch {f.channel_key}')
                if len(common)>=4:
                    mi,_=independent_fit(common,[vm[n] for n in common]); ai,_=independent_fit(common,[va[n] for n in common])
                    diffs.append(abs(abs(mi)-abs(ai)))
            if diffs: check(math.isclose(f.route_diff,max(diffs),rel_tol=2e-9,abs_tol=2e-10),f'common-size route difference mismatch {f.channel_key}')
            else: check(pd.isna(f.route_diff),f'fabricated absent-route difference {f.channel_key}')
    for r in routes.to_dict('records'):
        g=selected[(selected.channel_key==r['channel_key'])&(selected.route==r['route'])]
        vals=dict(zip(g.N.astype(int),g.lambda_3j))
        def w(lo,hi):
            ns=sorted(n for n in vals if lo<=n<=hi)
            return independent_fit(ns,[vals[n] for n in ns]),ns
        (intercept,se),ns=w(6,11); (lo,_),_=w(5,10); (hi,_),_=w(7,11)
        recorded='' if pd.isna(r['fit_Ns']) else str(r['fit_Ns'])
        check(recorded==';'.join(map(str,ns)),f'fit size list mismatch {r["channel_key"]}')
        for name,value in [('lambda_3j_inf',intercept),('SE',se)]:
            got=r[name]
            if math.isfinite(value):
                diff=abs(got-value); maxdiff=max(maxdiff,diff)
                check(math.isclose(got,value,rel_tol=2e-9,abs_tol=2e-10),f'{name} mismatch {r["channel_key"]}')
            else: check(pd.isna(got),f'unspecified fallback fit {r["channel_key"]}')
        if math.isfinite(intercept): fitted+=1
        alts=[abs(v-intercept) for v in (lo,hi) if math.isfinite(v) and math.isfinite(intercept)]
        expected=math.hypot(se,max(alts)) if alts and math.isfinite(se) else math.nan
        if math.isfinite(expected): check(math.isclose(r['err_main'],expected,rel_tol=2e-9,abs_tol=2e-10),f'err_main mismatch {r["channel_key"]}')
        else: check(pd.isna(r['err_main']),f'fabricated main error {r["channel_key"]}')
    # Every observed route/channel needs an explicit missing record for every unusable N.
    mset=set(zip(missing.channel_key,missing.route,missing.N.astype(int))) if len(missing) else set()
    for (ch,route),g in rows.groupby(['channel_key','route']):
        if 'channel_scope' in g and (g.channel_scope=='vacuum_normalization').any(): continue
        usable=set(g.loc[g.status=='ok','N'].astype(int))
        unresolved=ch.startswith('unresolved:')
        product_statuses={products.get(key.rsplit('|',1)[0],{}).get('status') for key in g.cg_key.dropna()}
        if product_statuses=={'representation_forbidden'}: continue
        if not unresolved and ch in selection_channels and not (g.zero_gate_status=='symmetry_gate_failed').any(): continue
        statuses=set(g.cg_status.dropna())
        if not unresolved and 'CG_representation_forbidden' in statuses and statuses<={'CG_representation_forbidden','CG_sector_component_absent_or_nonunique'}: continue
        if not unresolved and g.symmetry_proof.notna().any(): continue
        sizes=set(g.N.astype(int)) if unresolved else range(5,12)
        check(all((ch,route,n) in mset for n in sizes if n not in usable),f'missing accounting gap {ch}/{route}')
    near=catalog[(catalog.rep.astype(str)=='1')&(catalog.L==0)&(catalog.N==11)]
    if len(near):
        neg=near[(near.P==-1)&((near.Delta-5.3211886606).abs()<0.01)]
        pos=near[(near.P==1)&((near.Delta-5.888748).abs()<0.01)]
        if len(neg): check(neg.name.eq('S_minus').all(),'negative singlet incorrectly named')
        if len(pos): check(pos.name.eq('S_prime').all(),'positive high singlet incorrectly named')
    report=dict(status='pass' if not errors else 'fail',independently_replayed_routes=fitted,
                route_rows=len(routes),raw_rows=len(rows),maximum_linear_replay_difference=maxdiff,errors=errors)
    (folder/'verification.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2)); return not errors

if __name__=='__main__': raise SystemExit(0 if verify(Path(sys.argv[1])) else 1)
