"""Independent numeric gates; no producer normalization or fit function imports."""
from pathlib import Path
import json,math,sys,tomllib
import numpy as np
import pandas as pd

DIM={'1':1,'5':5,'10':10,'14':14,'30':30,'35':35,'35p':35,'55':55,'81':81}
def finite(v):
    try:return math.isfinite(float(v))
    except (ValueError,TypeError):return False
def truth(v):return str(v).lower() in ('true','1','1.0')
def close(a,b):return finite(a) and finite(b) and abs(float(a)-float(b))<=1e-10*max(1,abs(float(a)),abs(float(b)))
def require(condition,message):
    if not condition:raise ValueError(message)

def normalization_target(row):
    """Audit retained responses even when a physical-selection gate blanks OPE."""
    if finite(row.get('lambda_3j')):return float(row['lambda_3j']),'normalized_value'
    allowed={'symmetry_gate_failed','parity_violation_requires_review'}
    if row.get('status') in allowed and not truth(row.get('physical_publication_allowed')) and finite(row.get('lambda_3j_diagnostic')):
        require(not finite(row.get('physical_lambda_3j')),'Blocked response incorrectly has physical value')
        return float(row['lambda_3j_diagnostic']),'retained_blocked_diagnostic'
    raise ValueError('Normalized row lost both accepted value and explicitly blocked diagnostic')
def read(p):
    try:return pd.read_csv(p,low_memory=False)
    except pd.errors.EmptyDataError:return pd.DataFrame()

def independent_fit(ns,ys,power=1,quadratic=False):
    x=np.asarray(ns,float)**(-power);d=np.column_stack([np.ones(len(x)),x]+([x*x] if quadratic else []))
    c=np.linalg.lstsq(d,np.asarray(ys,float),rcond=None)[0];res=np.asarray(ys)-d@c
    se=math.sqrt(max(0,float((res@res)/(len(x)-d.shape[1])*np.linalg.inv(d.T@d)[0,0])))
    return float(c[0]),se

def verify(out):
    out=Path(out);summary=json.loads((out/'summary.json').read_text(encoding='utf-8'));cfg=summary['config']
    root=Path(summary['package_root']);base=Path(summary['config_base']);paths={k:(base/v).resolve() for k,v in cfg['inputs'].items()}
    main=list(map(int,cfg['main_sizes']));sizes=list(map(int,cfg['sizes']));windows=cfg['window_sizes']
    fits=0;maxdiff=0.;modelchecks=0;scales=0
    for filename,prefix,valuekey in [('spectrum/catalog.csv','Delta_N','Delta_infinity'),('ope/routes.csv','lambda_3j_N','lambda_3j_inf'),
        ('descendant_responses/response_fits.csv','response_N','response_intercept'),('family_diagnostics/conditional_family_spacing.csv','residual_N','residual_infinity'),
        ('kk_candidates/projected_fits/projected_candidate_fits.csv','Delta_KK_N','Delta_KK_infinity'),('historical_97/channel_reprocessing.csv','lambda_3j_N','lambda_3j_inf')]:
        frame=read(out/filename)
        for i,r in enumerate(frame.to_dict('records')):
            if not finite(r.get(valuekey)):continue
            vals={n:float(r[prefix+str(n)]) for n in sizes if finite(r.get(prefix+str(n)))}
            if prefix=='Delta_N':vals={n:v for n,v in vals.items() if v<=cfg['spectrum_delta_max']}
            ns=[n for n in main if n in vals]
            require(11 not in ns,'N11 entered N<=10 fit')
            if len(ns)<4:continue
            ys=[vals[n] for n in ns];a,se=independent_fit(ns,ys)
            require(close(a,r[valuekey]),f'Intercept mismatch {filename}:{i+2}')
            shifts=[]
            for w in windows:
                wn=[n for n in w if n in vals]
                if len(wn)>=4:shifts.append(abs(independent_fit(wn,[vals[n] for n in wn])[0]-a))
            if shifts:require(close(math.hypot(se,max(shifts)),r['err_main']),f'Main-error mismatch {filename}:{i+2}')
            q=independent_fit(ns,ys,quadratic=True)[0];s=independent_fit(ns,ys,power=.5)[0]
            require(close(max(abs(q-a),abs(s-a)),r.get('model_diff')),f'Same-window model mismatch {filename}:{i+2}')
            require(str(r.get('quadratic_Ns',r.get('same_main_quadratic_Ns','')))==';'.join(map(str,ns)),f'Quadratic size mismatch {filename}')
            require(str(r.get('sqrt_Ns',r.get('same_main_sqrt_Ns','')))==';'.join(map(str,ns)),f'Sqrt size mismatch {filename}')
            fits+=1;modelchecks+=1;maxdiff=max(maxdiff,abs(a-r[valuekey]))
    rows=read(out/'ope/per_N_rows.csv');routes=read(out/'ope/routes.csv');norms=0;negativeCG=0
    certificate=json.loads((paths['cg'].parent/'signed_cg_certificates.json').read_text(encoding='utf-8'))
    require(certificate['all_geometry_checks_passed'],'Signed CG geometry certificate failed')
    for r in rows[rows.normalization_status=='ok'].to_dict('records'):
        l=int(r['rank']);op=str(r['route']);o3=tomllib.loads((paths['physics']/f'N{int(r["N"])}'/'ope3.toml').read_text(encoding='utf-8'))
        a,b=float(r['me_1']),float(r['me_2']);diagonal=l==0 and r['X_label']==r['Z_label']
        if op=='phi':me=a;z=float(o3['phi_normalization'])
        elif op=='T':me=a+(-1)**l*b;z=float(o3['Z_T'])
        else:
            overlap=float(r.get('identity_overlap_for_subtraction',0));me=float(o3['beta'][0])*a+float(o3['beta'][1])*b-float(o3['vacuum_expectation_Os'])*overlap
            me*= (1+int(r['X_P_exact'])*int(r['Z_P_exact']))/2;z=float(o3['gates']['Z_S_raw'])
        factor=float(r['cg_iso']);spin=math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l))
        if op=='T' and diagonal and truth(r.get('signed_invariant_certified')):
            ckey=f'{r["X_rep"]}|14|{r["X_rep"]}|{r["sector"]}';entry=certificate['entries'][ckey]
            require(entry['status']=='certified_unique_invariant','Uncertified signed CG used')
            signed=float(entry['signed_factor']);require(close(signed,r['cg_iso_signed']),'Signed CG row binding mismatch')
            value=spin*me/abs(z)/signed;negativeCG+=signed<0
        elif op=='S' and truth(r.get('signed')):value=spin*me/z/factor
        else:value=spin*abs(me)/abs(z)/factor
        expected=value*math.sqrt(DIM[str(r['Z_rep'])]);target,target_kind=normalization_target(r)
        require(close(expected,target),'Primitive OPE reduction mismatch '+r['raw_row_id']);norms+=1
        if op=='T' and l%2:
            require(not truth(r['physical_publication_allowed']),'Odd T incorrectly published')
            require(not finite(r.get('physical_lambda_3j')),'Odd T physical value must be blank')
            require(finite(r.get('lambda_3j_tensor_plus_diagnostic')) and finite(r.get('lambda_3j_tensor_minus_diagnostic')),'Odd T diagnostics missing')
    for r in routes.to_dict('records'):
        for convention,scale in [('iso',1/math.sqrt(DIM[str(r['C_rep'])])),('trace',1/float(r['trace_K']) if finite(r.get('trace_K')) else float('nan'))]:
            if not finite(scale):continue
            for field in ['SE','sys_window','err_main','quadratic_model_shift','sqrt_model_shift','model_diff','route_diff','reverse_consistency_diff']:
                if finite(r.get(field)):
                    require(close(float(r[field])*abs(scale),r.get(f'lambda_{convention}_{field}')),f'Unit conversion failed {convention}/{field}');scales+=1
        if r['sign_convention']=='magnitude_phase_not_fixed' and finite(r.get('lambda_3j_inf')) and r['lambda_3j_inf']<0:
            require(not finite(r.get('physical_lambda_3j_inf')),'Negative magnitude intercept republished')
    integer=rows[rows.namespace=='integer_KK']
    require((pd.to_numeric(integer.source_discarded_weight)==0).all(),'Nonzero fullQ source tail discard')
    require(integer.source_profile.eq('full_saved_KK_Q_sources_no_tail_drop_v1').all(),'Legacy clipped source entered new reduction')
    require(not rows.duplicated(['N','namespace','sector','insertion','rank','X_label','Z_label']).any(),'Duplicate raw component keys')
    require(set(map(int,rows.N))==set(sizes),'Missing size in OPE inputs')
    spec=read(out/'spectrum/catalog.csv');require(not spec.CFT_PD_certified.map(truth).any(),'Unsupported CFT PD certificate')
    ambiguous=spec[spec.track_id=='C2=20|L=0|P=-1|r=001']
    if len(ambiguous):
        require(ambiguous.generic_paper_exists.map(truth).all(),'Printed91 paper existence lost')
        require(not ambiguous.paper_transfer_authorized.map(truth).any(),'Printed91 ambiguity incorrectly transferred')
        require(ambiguous.PD_label.eq('unknown').all(),'Ambiguous91 PD falsely certified')
    closure=read(out/'historical_97/channel_reprocessing.csv');ref=read(paths['historical_reference']/'affected_reference.csv')
    reference_parts=read(paths['historical_reference']/'preferred_components.csv')
    require(len(closure)==len(ref) and set(closure.channel_key)==set(ref.channel_key),'Historical affected-channel accounting gap')
    require(not closure.channel_key.duplicated().any(),'Duplicate affected channel')
    require(closure.excluded_N11_reason.eq('not_in_N_le_10_release_or_fit').all(),'Historical N11 exclusion undocumented')
    require(closure.source_policy.isin(['full_saved_KK_Q_only_no_historical_numeric_fallback','outside_requested_sizes_no_fabricated_values']).all(),'Historical numeric fallback')
    preferred=read(out/'tables/ope_final.csv');require(not preferred.duplicated(['namespace','channel_key']).any(),'Duplicate preferred OPE curve')
    finalkeys=set(preferred.channel_key)
    for r in closure.to_dict('records'):
        if r['status']=='historical_N11_only_outside_N_le_10_release':
            witness=reference_parts[reference_parts.historical_channel_key==r['channel_key']]
            require(len(witness)>0 and not witness.N.isin(sizes).any(),'Invalid outside-size witness')
            for key in ('corrected_channel_key','fit_Ns','scope_Ns'):
                require(pd.isna(r.get(key)) or r.get(key)=='','Outside-size row contains active identity/fit sizes')
            for key in ['lambda_3j_inf','SE','sys_window','err_main','model_diff']+[f'lambda_3j_N{n}' for n in sizes]:
                require(not finite(r.get(key)),'Outside-size row contains fabricated numeric result')
        else:
            key=r.get('corrected_channel_key');require(isinstance(key,str) and bool(key),'Missing corrected key inside scope')
            require(key in finalkeys,'Reprocessed historical channel absent from final table: '+key)
    result={'status':'ALL_PASS','independent_fits':fits,'same_window_model_checks':modelchecks,'max_intercept_difference':maxdiff,
        'independent_primitive_normalizations':norms,'certified_negative_CG_components':int(negativeCG),'error_unit_checks':scales,
        'affected_channels_accounted':len(closure),'OPE_raw_rows':len(rows),'scope':'Numeric and stated scientific-evidence rules; not a continuum CFT certification.'}
    (out/'verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8');return result

if __name__=='__main__':print(json.dumps(verify(sys.argv[1]),ensure_ascii=False,indent=2))
