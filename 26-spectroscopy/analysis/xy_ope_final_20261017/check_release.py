"""Release-level checks independent of the merger's matrix normalization code."""
from pathlib import Path
import csv,json,math,tomllib,hashlib
import pandas as pd

BASE=Path(__file__).resolve().parent
t=BASE/'tables'
rows=pd.read_csv(t/'per_N_rows.csv',low_memory=False)
selected=pd.read_csv(t/'per_N_selected.csv',low_memory=False)
final=pd.read_csv(t/'final.csv',low_memory=False)
assert set(rows.N)==set(range(5,12))
assert rows.raw_row_id.is_unique
checks=[]
definitions=[('phi',{'S','phi'},0,'phi_phi_S_Gamma2'),
             ('phi',{'phi','T'},0,'phi_phi_T14_Gamma2'),
             ('phi',{'phi','stress'},2,'phi_phi_stress_canonical'),
             ('S',{'S'},0,'SSS'),('S',{'T'},0,'STT_singlet_insertion'),
             ('S',{'phi'},0,'phi_phi_S_Os'),('T',{'S','T'},0,'STT_tensor_insertion'),
             ('T',{'T'},0,'TTT_trace')]
for n in range(5,12):
    path=BASE/'inputs'/f'N{n}'/'ope3_named.csv'
    with path.open(encoding='utf-8-sig') as f: named={r['channel']:float(r['value']) for r in csv.DictReader(f)}
    for route,names,spin,label in definitions:
        q=selected[(selected.N==n)&(selected.route==route)&(selected['rank']==spin)]
        hits=[r for r in q.to_dict('records') if {r['X_name'],r['Z_name']}==names]
        assert len(hits)==1,(n,label,len(hits))
        got=float(hits[0]['lambda_trace']);expected=named[label]
        error=abs(got-expected)
        assert math.isclose(got,expected,rel_tol=1e-9,abs_tol=1e-10),(n,label,got,expected)
        checks.append(dict(N=n,channel=label,value=got,reference=expected,error=error))

    # The canonical spin-1 3j coefficient relates to the named current
    # convention by sqrt20 in the half-sector component used here.
    q=selected[(selected.N==n)&(selected.route=='phi')&(selected['rank']==1)]
    hits=[r for r in q.to_dict('records') if {r['X_name'],r['Z_name']}=={'phi','J'}]
    assert len(hits)==1,(n,'current',len(hits))
    current=pd.read_csv(BASE/'inputs'/f'N{n}'/'ope3_phiphi_spin_parity.csv')
    current=current[(current.sector=='half')&(current.basis=='raw')&(current.spin==1)&((current.C2-3).abs()<1e-5)]
    assert len(current),(n,'missing independent current anchor')
    reference=current.sort_values('Delta').iloc[0]
    assert abs(float(reference.Delta)-2)<1e-5
    got=float(hits[0]['lambda_3j'])/math.sqrt(20);expected=float(reference.lambda_canonical)
    assert math.isclose(got,expected,rel_tol=1e-8,abs_tol=1e-9),(n,got,expected)
    checks.append(dict(N=n,channel='phi_phi_J_named',value=got,reference=expected,error=abs(got-expected)))

# No old N10 matrix-file gap may survive after the accepted supplement.
summary=json.loads((t/'summary.json').read_text())
assert summary['raw_counts']['10']>0
accept=json.loads((BASE/'remote_job/acceptance.json').read_text())
assert accept['status']=='PASS_matrix_export_schema_and_scope'
assert hashlib.sha256((BASE/'inputs/N10/xy_blocks_raw.csv').read_bytes()).hexdigest()==accept['source_sha256']
assert len(rows[rows.N==10])==accept['rows']

# No statistical-error value is allowed to silently treat an absent route
# comparison as zero; every exported combined error must have route evidence.
q=final[final.err_with_route.notna()]
assert q.route_diff.notna().all()
assert final.loc[final.fit_status!='ok','lambda_3j_inf'].isna().all() if 'fit_status' in final else True
report=dict(status='PASS',core_anchor_checks=len(checks),max_core_anchor_error=max(r['error'] for r in checks),
            raw_rows=len(rows),N10_rows=accept['rows'],final_channels=len(final),
            known_scope='finite-window proxies with explicit candidate identities and missing ledgers',checks=checks)
(BASE/'release_verification.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k!='checks'},indent=2))
