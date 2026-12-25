"""Independent safety and arithmetic review of the historical OPE addon.

No producing pipeline imports; writes only its own review JSON.
"""
from pathlib import Path
import json,hashlib,math,re
from collections import Counter
import numpy as np
import pandas as pd
H=Path(__file__).resolve().parent;B=H.parent;O=B/'combined_tables'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def finite(v):
    try:return math.isfinite(float(v))
    except (ValueError,TypeError):return False
def fit(vals,lo,hi):
    ns=sorted(n for n,v in vals.items() if lo<=n<=hi and finite(v))
    if len(ns)<4:return math.nan,math.nan,ns
    x=1/np.array(ns,float);y=np.array([vals[n] for n in ns]);xm=x.mean();ym=y.mean();ss=sum((x-xm)**2)
    b=sum((x-xm)*(y-ym))/ss;a=ym-b*xm;r=y-a-b*x
    se=math.sqrt(sum(r*r)/(len(ns)-2)*(1/len(ns)+xm*xm/ss))
    return a,se,ns
def main():
    errors=[];counts=Counter();maxima={}
    def ck(ok,msg):
        counts['assertions']+=1
        if not ok and len(errors)<100:errors.append(msg)
    def cmp(a,b,tag,msg):
        if finite(a) and finite(b):
            diff=abs(float(a)-float(b));maxima[tag]=max(maxima.get(tag,0.),diff)
            ck(math.isclose(float(a),float(b),rel_tol=3e-9,abs_tol=3e-10),msg)
        else:ck(pd.isna(a) and pd.isna(b),msg+' definedness')
    new=pd.read_csv(B/'tables/final.csv',low_memory=False);master=pd.read_csv(O/'final.csv',low_memory=False)
    per=pd.read_csv(O/'legacy_per_N.csv',low_memory=False);routes=pd.read_csv(O/'legacy_routes.csv',low_memory=False)
    addition=pd.read_csv(O/'legacy_only_appended.csv',low_memory=False);ref=pd.read_csv(O/'legacy_route_map.csv',low_memory=False)
    old=pd.read_csv(B/'legacy_inputs/xy_ope_extrap_N5-11.csv');raw=pd.read_csv(B/'legacy_inputs/xy_ope_raw_N5-11.csv')
    cached=pd.read_csv(B/'legacy_inputs/N10_cached_rows.csv');cg=json.loads((H/'cg_factors.json').read_text())
    summary=json.loads((O/'summary.json').read_text());cat=pd.read_csv(B/'tables/operator_catalog.csv')
    for name in ['xy_ope_raw_N5-11.csv','xy_ope_extrap_N5-11.csv']:
        ck(sha(B/'legacy_inputs'/name)==sha(B.parent/'xy_ope_20261016'/name),f'original archive not byte-identical: {name}')
    for name,digest in summary['new_protocol_hashes'].items():ck(sha(B/'tables'/name)==digest,f'new protocol file mutated: {name}')
    ck(len(routes)==len(old)==197,'did not preserve all 197 historical routes')
    ck(master.channel_key.is_unique,'combined physical channel duplicates')
    ck(set(addition.channel_key).isdisjoint(set(new.channel_key)),'legacy overwrites current default channel')
    ck(set(master.channel_key)==set(new.channel_key)|set(addition.channel_key),'combined master loses channels')
    shared=master[master.combined_origin=='vetted_new_default'].set_index('channel_key',drop=False)
    ck(set(shared.index)==set(new.channel_key),'current default channel set changed')
    for record in new.to_dict('records'):
        r=shared.loc[record['channel_key']]
        for field,value in record.items():
            if finite(value):cmp(r[field],value,'new_default_unchanged',f'new default changed {record["channel_key"]}/{field}')
            elif pd.isna(value):ck(pd.isna(r[field]),f'new default missing value filled {field}')
            else:ck(str(r[field])==str(value),f'new default metadata changed {field}')
    rawids={f'xy_ope_raw_N5-11.csv:row{i+2}':r for i,r in raw.iterrows()}
    cacheids={f'N10_cached_rows.csv:row{i+2}':r for i,r in cached.iterrows()}
    reference={r.legacy_route_id:r for r in ref.itertuples()}
    ck(not per.duplicated(['legacy_route_id','N']).any(),'historical duplicate route/size')
    identity_changes=[]
    for r in per.to_dict('records'):
        rowid=r['legacy_raw_row_id'];source=rawids.get(rowid,cacheids.get(rowid));ck(source is not None,'historical provenance ID absent')
        if source is None:continue
        for field in ['matrix_element','normalization','CG','c_l','X_Delta','Y_Delta','lambda']:
            cmp(r[field],source[field],'original_row_retention',f'legacy raw changed {rowid}/{field}')
        cmp(r['lambda_trace'],source['lambda'],'original_trace_retention',f'legacy trace changed {rowid}')
        key='|'.join([str(r['A_rep']),str(r['B_rep']),str(r['C_rep'])]);k=cg['trace_K'][key]
        cmp(r['lambda_3j'],source['lambda']*k,'trace_to_3j',f'legacy 3j normalization {rowid}')
        cmp(r['lambda_iso'],source['lambda']*k/math.sqrt(cg['rep_dims'][str(r['C_rep'])]),'trace_to_iso',f'legacy iso normalization {rowid}')
        ck(r['value_status'] in ['numerical_near_zero','numerical_value'],'legacy inferred strict/projected zero')
        if str(r['same_N_parity_status'])!='unknown_no_parity_inference_from_N11':
            ck(r['identity_status']=='same_N_mode_Delta_verified','legacy parity inferred despite uncertain same-N identity')
            ck(r['X_parity_eigenstate_verified'] is True and r['Z_parity_eigenstate_verified'] is True,'legacy parity not certified')
        info=reference[r['legacy_route_id']]
        for side in ['X','Z']:
            sourceid=getattr(info,side+'_reference_kk_row_id');anchor=cat[cat.kk_row_id==sourceid]
            ck(len(anchor)==1,'N11 identity reference missing/nonunique')
            if len(anchor)!=1:continue
            got=r.get(side+'_candidate_operator_key')
            if pd.notna(got) and got!=anchor.iloc[0].operator_key:
                identity_changes.append((rowid,side,got,anchor.iloc[0].operator_key))
                ck(r['identity_status']!='same_N_mode_Delta_verified','historical same-mode parity/rank change marked identity verified')
        if r['coefficient_origin']=='explicit_cached_N10_extension':ck(int(r['N'])==10 and rowid in cacheids,'cached completion loses profile')
    ck(sum(per.coefficient_origin=='explicit_cached_N10_extension')==13,'did not preserve all cached N10 points')
    # Independent actual-size OLS and covariance standard errors.
    for r in routes.to_dict('records'):
        g=per[per.legacy_route_id==r['legacy_route_id']];vals=dict(zip(g.N.astype(int),g.lambda_3j))
        a,se,ns=fit(vals,6,11);a510,_,_=fit(vals,5,10);a711,_,_=fit(vals,7,11)
        cmp(r['lambda_3j_inf'],a,'legacy_fit_replay','legacy main fit mismatch')
        cmp(r['SE'],se,'legacy_fit_replay','legacy fit SE mismatch')
        rec='' if pd.isna(r['fit_Ns']) else str(r['fit_Ns']);ck(rec==';'.join(map(str,ns)),'legacy fit Ns not actual sizes')
        alt=[abs(a-t) for t in [a510,a711] if finite(a) and finite(t)];err=math.hypot(se,max(alt)) if alt and finite(se) else math.nan
        cmp(r['err_main'],err,'legacy_error_replay','legacy main error formula mismatch')
        orig=g[g.coefficient_origin=='original_legacy_raw'];oa,_,ons=fit(dict(zip(orig.N.astype(int),orig.lambda_3j)),6,11)
        cmp(r['original_only_lambda_3j_inf'],oa,'original_only_fit_replay','cached point leaked into original-only fit')
        ck(str(r['original_only_fit_Ns'])==';'.join(map(str,ons)),'original-only Ns incorrect')
        for n in range(5,12):cmp(r[f'lambda_3j_N{n}'],vals.get(n,math.nan),'legacy_finite_N','missing historical size filled or changed')
        if any(g.identity_status!='same_N_mode_Delta_verified'):
            ck('legacy_same_N_identity_uncertain' in r['state_flags'],'uncertain legacy identity not flagged')
            for conv in ['3j','iso','trace']:ck(pd.isna(r[f'physical_lambda_{conv}_inf']),'uncertain legacy identity publishes physical coefficient')
        if r['sign_convention']=='magnitude_phase_not_fixed' and finite(a) and a<0:
            ck(r['quality']=='unphysical_extrapolation','negative historical magnitude fit treated physical')
            for conv in ['3j','iso','trace']:ck(pd.isna(r[f'physical_lambda_{conv}_inf']),'negative historical magnitude physical field populated')
        for conv,scale in [('iso',1/math.sqrt(cg['rep_dims'][str(r['C_rep'])])),('trace',1/r['trace_K'])]:
            for field in ['err_main','route_diff','err_with_route','quadratic_sensitivity']:
                v=r[field];cmp(r[f'lambda_{conv}_{field}'],v*scale if finite(v) else math.nan,'legacy_scaled_errors','legacy scaled error mismatch')
        diffs=[]
        for alt in json.loads(r['alternative_routes']):
            ga=routes[(routes.channel_key==r['channel_key'])&(routes.route==alt['route'])]
            # Historical same-route reversals do not define independent insertion routes.
            ck(len(ga)>0,'historical alternative route missing')
            if not len(ga):continue
            ar=ga.iloc[0];av={n:ar[f'lambda_3j_N{n}'] for n in range(6,12)}
            common=sorted(n for n in ns if finite(av[n]));ck(alt['common_Ns']==common,'legacy route comparison uses wrong/shared-new Ns')
            if len(common)>=4:
                aa,_,_=fit({n:vals[n] for n in common},6,11);ab,_,_=fit({n:av[n] for n in common},6,11);diffs.append(abs(abs(aa)-abs(ab)))
        cmp(r['route_diff'],max(diffs) if diffs else math.nan,'legacy_route_diff_replay','legacy route difference mismatch')
        counts['legacy_routes_replayed']+=1
    for r in master.to_dict('records'):
        for leg in ['A','B','C']:
            if r[leg+'_key']=='1|L0|P-1|r1':ck(r[leg]=='S_minus','negative singlet retained old S-prime name')
    gaps=pd.read_csv(O/'missing_channels.csv',low_memory=False)
    present={key:set(g.N.astype(int)) for key,g in per.groupby('legacy_route_id')}
    expected_gaps={(n,key) for key,ns in present.items() for n in range(5,12) if n not in ns}
    recorded_gaps=set()
    for r in gaps.to_dict('records'):
        ids=r.get('legacy_profile_missing_route_ids')
        if pd.isna(ids):continue
        parsed=json.loads(str(ids)) if str(ids).startswith('[') else str(ids).split(';')
        for key in parsed:
            if key:recorded_gaps.add((int(r['N']),key))
    ck(recorded_gaps==expected_gaps,'historical profile missing-size ledger does not match actual absent measurements')
    ck(len(expected_gaps)==47 and {n for n,k in expected_gaps}=={5},'unexpected historical profile missing sizes')
    counts['historical_missing_N5_profile_records_verified']=len(expected_gaps)
    report={'status':'pass' if not errors else 'fail','counts':dict(counts),'errors':errors,'max_absolute_differences':maxima,
       'new_defaults':len(new),'legacy_routes':len(routes),'legacy_only_added':len(addition),'combined_channels':len(master),
       'same_mode_identity_changes':identity_changes,'scope':'Accept historical records as distinct-protocol diagnostics. N11 anchor does not certify low-N state identity; uncertain physical coefficient fields must remain blank.',
       'csv_hashes':{p.name:sha(p) for p in O.glob('*.csv')}}
    (H/'legacy_addon_validation.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ['csv_hashes','same_mode_identity_changes']},indent=2));return not errors
if __name__=='__main__':raise SystemExit(0 if main() else 1)
