"""Independent release audit: never imports the producing pipeline.

python validate_release.py ../tables --require-all-sizes
Outputs only under review_norm; partial tables may be reviewed without the flag.
"""
import argparse,csv,hashlib,json,math,tomllib
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
DIMS={'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'35p':35,'55':55,'81':81}
INS={'gamma2':'5','tensorG':'14','singlet':'1'}
def istrue(v):return v is True or str(v).lower()=='true'
def isfinite(v):
    try:return math.isfinite(float(v))
    except (ValueError,TypeError):return False
def close(a,b):return math.isclose(float(a),float(b),rel_tol=3e-10,abs_tol=3e-10)
def run(folder,require_all_sizes):
    errors=[]; notes=[]; checks=Counter(); worst={};controls=[]
    def check(ok,msg):
        checks['assertions']+=1
        if not ok and len(errors)<100: errors.append(msg)
    def compare(a,b,tag,msg):
        if isfinite(a) and isfinite(b):
            worst[tag]=max(worst.get(tag,0.),abs(float(a)-float(b)));check(close(a,b),msg)
        else:check(pd.isna(a) and pd.isna(b),msg+' (definedness)')
    rows=pd.read_csv(folder/'per_N_rows.csv',low_memory=False);sel=pd.read_csv(folder/'per_N_selected.csv',low_memory=False)
    routes=pd.read_csv(folder/'routes.csv',low_memory=False);final=pd.read_csv(folder/'final.csv',low_memory=False)
    cat=pd.read_csv(folder/'operator_catalog.csv',low_memory=False);expected=pd.read_csv(folder/'expected_channels.csv',low_memory=False)
    missing=pd.read_csv(folder/'missing_channels.csv',low_memory=False);summary=json.loads((folder/'summary.json').read_text())
    cg=json.loads((HERE/'cg_factors.json').read_text())
    actual_sizes=sorted(map(int,rows.N.unique()))
    check(rows.raw_row_id.is_unique,'duplicate raw provenance row ID')
    if require_all_sizes:check(actual_sizes==list(range(5,12)),'final release does not contain all N5–11 matrices')
    else:notes.append('Partial-size review; N availability is '+str(actual_sizes))
    norms={};original={}
    for n in actual_sizes:
        p=BASE/'inputs'/f'N{n}'
        source=list(csv.DictReader((p/'xy_blocks_raw.csv').open(encoding='utf-8-sig')))
        norms[n]=tomllib.loads((p/'ope3.toml').read_text(encoding='utf-8-sig'))
        check(len(rows[rows.N==n])==len(source),f'N{n} lost raw rows')
        original.update({f'N{n}:xy_blocks_raw:row{i+2}':r for i,r in enumerate(source)})
    for r in rows.to_dict('records'):
        raw=original[r['raw_row_id']];n=int(r['N']); o=norms[n]; l=int(r['rank']); ins=r['insertion']
        for field in ['me_1','me_2','X_C2','Z_C2','X_Delta','Z_Delta']:
            compare(r[field],float(raw[field]),'raw_retention',f'{r["raw_row_id"]} changed raw {field}')
        for field in ['sector','X_label','Z_label','insertion']:
            check(r[field]==raw[field],f'{r["raw_row_id"]} changed raw {field}')
        diag=r['sector']!='half' and r['X_label']==r['Z_label'] and l==0
        a,b=float(raw['me_1']),float(raw['me_2'])
        if ins=='gamma2':me=a;zn=o['phi_normalization']
        elif ins=='tensorG':me=a+(-1)**l*b;zn=o['Z_T']
        else:
            me=o['beta'][0]*a+o['beta'][1]*b;zn=o['gates']['Z_S_raw']
            if diag:me-=o['vacuum_expectation_Os']
            compare(r['me_unprojected'],me,'S_unprojected_replay',f'{r["raw_row_id"]} S raw replay')
        fac=r.get('operator_projection_factor',math.nan)
        if ins=='singlet' and isfinite(fac):
            check(r['X_match_method']=='explicit_label_same_sector' and r['Z_match_method']=='explicit_label_same_sector',f'{r["raw_row_id"]} unsafe projection identity')
            check(istrue(r['X_parity_eigenstate_verified']) and istrue(r['Z_parity_eigenstate_verified']),f'{r["raw_row_id"]} uncertified projection parity')
            factor=(1+int(r['X_P'])*int(r['Z_P']))/2
            compare(fac,factor,'projection_factor',f'{r["raw_row_id"]} projection factor')
            compare(r['me'],factor*me,'S_projection_replay',f'{r["raw_row_id"]} S projection')
            if factor==0:
                check(r['value_status']=='explicit_parity_projected_operator_zero',f'{r["raw_row_id"]} projected zero lacks explicit label')
                check(pd.notna(r.get('projection_zero_proof')),f'{r["raw_row_id"]} projected zero lacks proof')
            if factor==1 and isfinite(r.get('lambda_3j')):
                compare(r['lambda_3j'],r['lambda_3j_diagnostic'],'S_sameP_unchanged',f'{r["raw_row_id"]} same-P S changed')
            me*=factor
            checks['projected_S_rows']+=1
        if r['status']!='ok':continue
        entry=cg['factors'][r['cg_key']]
        check(entry['status']=='supported',f'{r["raw_row_id"]} unsupported CG accepted')
        factor=entry['factor'];signed=diag and ins in ['singlet','tensorG']
        spin=math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l))
        lam=spin*(me if signed else abs(me))/(zn if signed and ins=='singlet' else abs(zn))/factor
        compare(r['lambda_iso'],lam,'raw_iso_replay',f'{r["raw_row_id"]} iso replay')
        lam3=lam*math.sqrt(DIMS[str(r['Z_rep'])])
        compare(r['lambda_3j'],lam3,'raw_3j_replay',f'{r["raw_row_id"]} 3j replay')
        compare(r['lambda_iso_canonical'],lam3/math.sqrt(DIMS[str(r['C_rep'])]),'canonical_iso_replay',f'{r["raw_row_id"]} canonical iso')
        if isfinite(r.get('trace_K')):compare(r['lambda_trace'],lam3/r['trace_K'],'trace_replay',f'{r["raw_row_id"]} trace replay')
        if ins=='tensorG' and l%2:check(r['tensor_sign_status']=='validated_SO5_crosssector_covariance',f'{r["raw_row_id"]} odd T sign lacks validation')
        checks['normalized_rows_replayed']+=1
    mult=rows[rows.cg_status.eq('CG_irrep_multiplicity_unresolved')]
    check(mult.lambda_3j.isna().all(),'multiplicity-unresolved row assigned scalar lambda')
    check(not mult.status.eq('ok').any(),'multiplicity-unresolved row accepted')
    checks['multiplicity_rows_preserved']=len(mult)
    check(not rows.value_status.eq('exactly_zero').any(),'threshold promoted into exact zero')
    # Error/finite-N scaling must follow canonical target and direct trace tensor norm.
    for label,table in [('routes',routes),('final',final)]:
        required=[f'lambda_{conv}_{field}' for conv in ['iso','trace'] for field in ['err_main','route_diff','err_with_route','quadratic_sensitivity']]
        absent=[field for field in required if field not in table]
        check(not absent,f'{label} lacks normalized error columns: {absent}')
        if absent:continue
        for r in table.to_dict('records'):
            dim=DIMS[str(r['C_rep'])];k=r.get('trace_K',math.nan)
            for conv,scale in [('iso',1/math.sqrt(dim)),('trace',1/k if isfinite(k) and k else math.nan)]:
                for field in ['err_main','route_diff','err_with_route','quadratic_sensitivity']:
                    v=r.get(field,math.nan);want=v*abs(scale) if isfinite(v) and isfinite(scale) else math.nan
                    compare(r[f'lambda_{conv}_{field}'],want,'error_scaling',f'{label}:{r["channel_key"]} {conv} {field}')
                for n in range(5,12):
                    v=r.get(f'lambda_3j_N{n}',math.nan);want=v*scale if isfinite(v) and isfinite(scale) else math.nan
                    compare(r[f'lambda_{conv}_N{n}'],want,'finite_N_scaling',f'{label}:{r["channel_key"]} {conv} N{n}')
            check(r.get('state_status')=='candidate_identity_only','primary certification overclaim')
            if label=='final' and r.get('sign_convention')=='magnitude_phase_not_fixed' and isfinite(r.get('lambda_3j_inf')) and r['lambda_3j_inf']< -1e-8:
                check('negative_magnitude_extrapolation' in str(r.get('state_flags','')),'negative magnitude extrapolation lacks explicit validity flag')
                check(r.get('quality')=='unphysical_extrapolation','negative magnitude extrapolation carries misleading quality label')
                check(r.get('physical_reliability')=='not_a_physical_signed_OPE_intercept','negative magnitude intercept described as physical signed OPE')
                for conv in ['3j','iso','trace']:
                    check(pd.isna(r.get(f'physical_lambda_{conv}_inf')),'negative magnitude extrapolation populated physical coefficient')
                checks['negative_magnitude_intercepts_kept_as_diagnostics']+=1
    # Existing named controls are raw eigenstates: enforce agreement only for pure KK anchors.
    cases=[('phi_phi_S_Gamma2','phi','phi','S','lambda_trace',True),
           ('phi_phi_S_Os','S','phi','phi','lambda_trace',False),
           ('phi_phi_T14_Gamma2','phi','phi','T','lambda_trace',True),
           ('SSS','S','S','S','lambda_trace',False),
           ('STT_singlet_insertion','S','T','T','lambda_trace',False),
           ('STT_tensor_insertion','T','S','T','lambda_trace',True),
           ('TTT_trace','T','T','T','lambda_trace',False),
           ('TTT_isometric','T','T','T','lambda_iso',False),
           ('phi_phi_stress_canonical','phi','phi','stress','lambda_trace',True)]
    for n in actual_sizes:
        named={r['channel']:float(r['value']) for r in csv.DictReader((BASE/'inputs'/f'N{n}'/'ope3_named.csv').open(encoding='utf-8-sig'))}
        for name,route,x,z,field,magnitude in cases:
            q=rows[(rows.N==n)&rows.route.eq(route)&rows.status.eq('ok')&rows.sector.eq('s0_s0')&rows.X_name.eq(x)&rows.Z_name.eq(z)]
            q=q[(q.X_sigmaE.abs()<1e-6)&(q.Z_sigmaE.abs()<1e-6)]
            if len(q)!=1 or name not in named:
                controls.append({'N':n,'control':name,'status':'not_available_as_unique_pure_anchor','n_rows':len(q)});continue
            value=float(q.iloc[0][field]);want=named[name]
            if magnitude:value=abs(value);want=abs(want)
            compare(value,want,'named_core_controls',f'N{n} named anchor {name}')
            controls.append({'N':n,'control':name,'value':value,'named':want,'difference':value-want,'status':'checked'})
        spinpath=BASE/'inputs'/f'N{n}'/'ope3_phiphi_spin_parity.csv'
        spin=pd.read_csv(spinpath)
        curr=spin[(spin.sector=='half')&(spin.basis=='raw')&(spin.spin==1)&(abs(spin.C2-3)<1e-6)].sort_values('Delta')
        measured=rows[(rows.N==n)&rows.route.eq('phi')&rows.status.eq('ok')&rows.sector.eq('half')&rows.X_name.eq('phi')&rows.Z_name.eq('J')]
        if len(curr) and len(measured)==1:
            value=float(measured.iloc[0].lambda_3j);want=math.sqrt(20)*float(curr.iloc[0].lambda_canonical)
            compare(abs(value),abs(want),'named_core_controls',f'N{n} current component to 3j anchor')
            check(pd.isna(measured.iloc[0].lambda_trace),f'N{n} fabricated adjoint trace convention')
            controls.append({'N':n,'control':'phi_phi_J_half_to_3j_sqrt20','value':value,'named_converted':want,'difference':value-want,'status':'checked'})
        else:controls.append({'N':n,'control':'phi_phi_J_half_to_3j_sqrt20','status':'not_available_as_unique_anchor'})
    for n,delta,name,p in [(11,5.3211886606,'S_minus',-1),(11,5.888748,'S_prime',1)]:
        q=cat[(cat.N==n)&(cat.L==0)&cat.rep.astype(str).eq('1')&(abs(cat.Delta-delta)<.01)]
        check(len(q)>0 and q.name.eq(name).all() and q.P.eq(p).all(),f'{name} parity-aware labeling missing/incorrect')
    # Unavailable SO4 components must not disguise a forbidden SO5 product as a gap.
    wrong=[]
    for r in expected.to_dict('records'):
        prod=cg.get('tensor_products',{}).get('|'.join([str(r['X_rep']),{'phi':'5','S':'1','T':'14'}[r['route']],str(r['Z_rep'])]),{})
        forbidden=prod.get('status')=='representation_forbidden'
        if forbidden and r['status']!='selection_forbidden':wrong.append((r['N'],r['channel_key'],r['route'],r['status']))
    check(not wrong,f'{len(wrong)} group-forbidden expected rows incorrectly counted as missing/unsupported')
    check(not missing.reason.fillna('').str.contains('representation_forbidden').any(),'group-forbidden rows remain in missing-calculation ledger')
    checks['named_controls_checked']=sum(r['status']=='checked' for r in controls)
    report={'status':'pass' if not errors else 'fail','reviewed_tables':str(folder.resolve()),'sizes':actual_sizes,
       'required_all_sizes':require_all_sizes,'checks':dict(checks),'max_absolute_differences':worst,'errors':errors,'notes':notes,
       'named_controls':controls,'group_forbidden_misclassifications_examples':wrong[:5],
       'scope':'Numerical construction and bookkeeping only; KK identities, cross-size rank hypotheses, partial spectral windows and unresolved invariants remain explicit limits.',
       'files':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in folder.glob('*.csv')}}
    dest=HERE/('release_validation_'+folder.name+'.json');dest.write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ['named_controls','files']},indent=2));print('report',dest)
    return not errors
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tables',type=Path,nargs='?',default=BASE/'tables');p.add_argument('--require-all-sizes',action='store_true');a=p.parse_args()
    raise SystemExit(0 if run(a.tables,a.require_all_sizes) else 1)
