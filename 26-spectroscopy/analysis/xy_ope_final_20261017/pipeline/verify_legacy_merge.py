"""Independent checks of archival preservation and the additive legacy merge."""
from pathlib import Path
import hashlib
import json
import math
import sys
import numpy as np
import pandas as pd
from verify_outputs import independent_fit

def verify(root):
    out=root/'combined_tables'; summary=json.loads((out/'summary.json').read_text(encoding='utf-8'))
    master=pd.read_csv(out/'final.csv'); new=pd.read_csv(root/'tables'/'final.csv')
    per=pd.read_csv(out/'legacy_per_N.csv'); routes=pd.read_csv(out/'legacy_routes.csv')
    addition=pd.read_csv(out/'legacy_only_appended.csv'); missing=pd.read_csv(out/'missing_channels.csv',low_memory=False)
    errors=[]; checks=0; maxfit=0.; maxtrace=0.
    def check(ok,message):
        nonlocal checks
        checks+=1
        if not ok: errors.append(message)
    for name,digest in summary['new_protocol_hashes'].items():
        check(hashlib.sha256((root/'tables'/name).read_bytes()).hexdigest()==digest,f'Vetted new file changed: {name}')
    for evidence in summary['archives']:
        p=Path(evidence['archived_path'])
        check(hashlib.sha256(p.read_bytes()).hexdigest()==evidence['sha256'],f'Archive digest mismatch: {p.name}')
        if evidence.get('original_path'):
            check(Path(evidence['original_path']).read_bytes()==p.read_bytes(),f'Archive is not byte-identical: {p.name}')
    check(master.channel_key.is_unique,'combined physical keys duplicate')
    check(set(addition.channel_key).isdisjoint(set(new.channel_key)),'legacy replaced a vetted channel')
    check(set(master.channel_key)==set(new.channel_key)|set(addition.channel_key),'combined key union mismatch')
    subset=master[master.channel_key.isin(new.channel_key)].set_index('channel_key').loc[new.channel_key]
    original=new.set_index('channel_key')
    for col in new.columns:
        if col=='channel_key': continue
        if pd.api.types.is_numeric_dtype(original[col]):
            check(np.allclose(pd.to_numeric(subset[col]),pd.to_numeric(original[col]),equal_nan=True,rtol=2e-13,atol=2e-13),f'New defaults changed numeric {col}')
        else:
            check((subset[col].fillna('').astype(str).to_numpy()==original[col].fillna('').astype(str).to_numpy()).all(),f'New defaults changed {col}')
    check(len(routes)==197,'historical route count is not 197')
    check(not per.duplicated(['legacy_route_id','N']).any(),'legacy per-size duplicates')
    check(not per.value_status.astype(str).str.contains('exact|projected').any(),'historical residuals falsely marked strict/projected zero')
    check(per.loc[per.identity_status!='same_N_mode_Delta_verified','same_N_parity_status'].eq('unknown_no_parity_inference_from_N11').all(),'N11 parity leaked into uncertain historical points')
    raw=pd.read_csv(root/'legacy_inputs'/'xy_ope_raw_N5-11.csv')
    raw_lookup={f'xy_ope_raw_N5-11.csv:row{i+2}':float(r['lambda']) for i,r in raw.iterrows()}
    cached=pd.read_csv(root/'legacy_inputs'/'N10_cached_rows.csv') if (root/'legacy_inputs'/'N10_cached_rows.csv').exists() else pd.DataFrame()
    cache_lookup={f'N10_cached_rows.csv:row{i+2}':float(r['lambda']) for i,r in cached.iterrows()}
    for r in per.to_dict('records'):
        old=(raw_lookup|cache_lookup)[r['legacy_raw_row_id']]
        check(math.isclose(r['lambda_trace'],old,rel_tol=2e-13,abs_tol=2e-13),'legacy trace value changed')
        maxtrace=max(maxtrace,abs(r['lambda_trace']-old))
        check(math.isclose(r['lambda_3j'],old*r['trace_K'],rel_tol=2e-13,abs_tol=2e-13),'trace-to-3j conversion mismatch')
        dim={'1':1,'5':5,'14':14,'30':30,'55':55}[str(r['C_rep'])]
        check(math.isclose(r['lambda_iso'],r['lambda_3j']/math.sqrt(dim),rel_tol=2e-13,abs_tol=2e-13),'canonical iso conversion mismatch')
        if r['identity_status']=='same_N_mode_Delta_verified':
            check(r['X_candidate_operator_key']==r['X_reference_operator_key'] and r['Z_candidate_operator_key']==r['Z_reference_operator_key'],'verified per-N identity switches N11 key')
    for r in routes.to_dict('records'):
        g=per[per.legacy_route_id==r['legacy_route_id']]; values=dict(zip(g.N.astype(int),g.lambda_3j))
        def win(lo,hi):
            ns=sorted(n for n in values if lo<=n<=hi)
            return independent_fit(ns,[values[n] for n in ns]),ns
        (a,se),ns=win(6,11); (left,_),_=win(5,10); (right,_),_=win(7,11)
        check(r['fit_Ns']==';'.join(map(str,ns)),'legacy fit actual sizes mismatch')
        if math.isfinite(a):
            maxfit=max(maxfit,abs(a-r['lambda_3j_inf']))
            check(math.isclose(a,r['lambda_3j_inf'],rel_tol=2e-10,abs_tol=2e-10),'legacy formal intercept mismatch')
            check(math.isclose(se,r['SE'],rel_tol=2e-10,abs_tol=2e-10),'legacy SE mismatch')
            expected=math.hypot(se,max(abs(left-a),abs(right-a)))
            check(math.isclose(expected,r['err_main'],rel_tol=2e-10,abs_tol=2e-10),'legacy main error mismatch')
        uncertain=(g.identity_status!='same_N_mode_Delta_verified').any()
        negative=r['sign_convention']=='magnitude_phase_not_fixed' and r['lambda_3j_inf']<0
        if uncertain or negative:
            check(all(pd.isna(r[f'physical_lambda_{c}_inf']) for c in ['3j','iso','trace']),'uncertain/negative legacy physical intercept populated')
        for conv,scale in [('iso',1/math.sqrt({'1':1,'5':5,'14':14,'30':30,'55':55}[str(r['C_rep'])])),('trace',1/r['trace_K'])]:
            for error in ['err_main','route_diff','err_with_route','quadratic_sensitivity']:
                value=r[error]; scaled=r[f'lambda_{conv}_{error}']
                check(pd.isna(scaled) if pd.isna(value) else math.isclose(scaled,value*abs(scale),rel_tol=2e-12,abs_tol=2e-12),'legacy normalization-specific error mismatch')
    legacy_available={(int(r.N),r.channel_key) for r in per.itertuples()}
    profile_gaps=set()
    for r in missing.itertuples():
        has=(int(r.N),r.channel_key) in legacy_available
        check((json.loads(r.available_legacy_values)!=[])==has,'combined gap omitted known historical value')
        check(bool(r.coefficient_available_any_protocol)==(bool(r.channel_available_any_route) or has),'combined any-protocol availability mismatch')
        if bool(r.legacy_profile_missing_size):
            check(r.legacy_profile_gap_reason=='not_present_in_original_legacy_series','legacy missing size claims physical absence')
            profile_gaps.update((rid,int(r.N)) for rid in json.loads(r.legacy_profile_missing_route_ids))
    expected_gaps={(rid,n) for rid,g in per.groupby('legacy_route_id') for n in range(5,12) if n not in set(g.N)}
    check(profile_gaps==expected_gaps,'historical missing-size ledger is incomplete or fabricated')
    check(len(profile_gaps)==47 and all(n==5 for _,n in profile_gaps),'historical47N5 blanks not preserved')
    report=dict(status='pass' if not errors else 'fail',assertions=checks,errors=errors,
        old_routes=len(routes),legacy_per_N_rows=len(per),appended_legacy_channels=len(addition),combined_channels=len(master),
        maximum_trace_roundtrip_difference=maxtrace,maximum_independent_intercept_difference=maxfit,
        legacy_profile_missing_size_records=len(profile_gaps),
        new_protocol_defaults_preserved=len(new))
    (out/'verification.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2)); return not errors

if __name__=='__main__': raise SystemExit(0 if verify(Path(sys.argv[1])) else 1)
