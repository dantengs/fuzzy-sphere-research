"""Portable evidence-preserving OPE reduction; only CSV/TOML/JSON inputs.

The normalization is the reviewed canonical-I convention: c_l=sqrt((2l+1)!!/l!),
lambda_3j=sqrt(dim Z)*lambda_iso. No continuum identity or primary certificate
is inferred from an energy neighbour. Projected half states retain their namespace.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd

from fit_policy import extrapolate_policy
from signed_cg import load_certificates, signed_factor as lookup_signed_factor

REP = {0:'1',2:'5',3:'10',5:'14',6:'35',8:'35p',9:'30',10:'81',14:'55'}
DIM = {'1':1,'5':5,'10':10,'14':14,'35':35,'35p':35,'30':30,'81':81,'55':55}
INSERTIONS = {'gamma2':('phi','5'), 'tensorG':('T','14'), 'singlet':('S','1')}
PREFERENCE = {'phi':0,'T':1,'S':2}
SECTOR_PRIORITY = {'s0_s0':0,'s1_s1':1,'s2_s2':2,'half':3}
NAMES = {('1',0,1,1):'identity',('1',0,1,2):'S',('1',0,1,3):'S_prime',
         ('1',0,-1,1):'S_minus',('5',0,-1,1):'phi',('5',0,-1,2):'phi_prime',
         ('5',0,-1,3):'phi_double_prime',('14',0,1,1):'T',('14',0,1,2):'T_prime',
         ('14',0,1,3):'T_double_prime',('30',0,-1,1):'M6pi',('55',0,1,1):'M8pi',
         ('10',1,1,1):'J',('1',2,1,1):'stress'}
INSERTION_KEYS={'phi':'5|L0|P-1|r1','T':'14|L0|P+1|r1','S':'1|L0|P+1|r2'}


def finite(v):
    try: return math.isfinite(float(v))
    except (ValueError,TypeError): return False


def truth(v):
    return str(v).lower() in ('true','1','1.0','yes')


def clean(v):
    if isinstance(v,dict): return {str(k):clean(x) for k,x in v.items()}
    if isinstance(v,(tuple,list,set)): return [clean(x) for x in v]
    if isinstance(v,np.generic): return clean(v.item())
    if isinstance(v,float) and not finite(v): return None
    return v


def js(v): return json.dumps(clean(v),ensure_ascii=False,allow_nan=False)


def write(frame,path,columns=()):
    if frame.empty and columns: frame=pd.DataFrame(columns=columns)
    frame.to_csv(path,index=False,float_format='%.15g')


def rep(c):
    if not finite(c): return None
    return REP.get(round(float(c))) if abs(float(c)-round(float(c)))<=1e-5 else None


def mode(label):
    m=re.search(r'_m(\d+)$',str(label))
    return int(m[1]) if m else None


def name_metadata(name):
    """Human aliases never replace the stable quantum-number/rank key."""
    if name=='identity':return {'name_status':'vacuum_alias','alias_scope':'finite_N_vacuum_anchor'}
    if name in ('J','stress'):
        return {'name_status':'normalization_or_tuning_anchor_alias','alias_scope':'finite_N_anchor_not_independent_CFT_primary_certificate'}
    if 'prime' in name:
        return {'name_status':'rank_based_KK_candidate_alias','alias_scope':'parity_resolved_energy_rank_not_certified_CFT_primary'}
    if name in set(NAMES.values()):
        return {'name_status':'leading_KK_candidate_alias','alias_scope':'finite_N_candidate_with_separate_spectrum_PD_evidence'}
    return {'name_status':'quantum_number_rank_label','alias_scope':'finite_N_local_candidate_structure'}


def load_integer_catalog(folder,n,threshold=.25):
    p=folder/'parity_kk.csv'
    if not p.exists(): return []
    d=pd.read_csv(p)
    if 'threshold' in d: d=d[np.isclose(d.threshold,threshold)]
    rows=[]
    for i,r in d.iterrows():
        rr=r.to_dict(); rr['sector']=f's{float(r.sA):g}_s{float(r.sB):g}'
        rr.update(N=n,C2=int(round(r.C2)),L=int(r.L),mode=int(r['mode']),P=int(r.P),
                  label=f'kk_C2_{float(r.C2):g}_m{int(r["mode"])}',rep=rep(r.C2),
                  namespace='integer_KK',catalog_row=f'N{n}:parity_kk:row{i+2}',
                  parity_verified=finite(r.get('P_expectation')) and abs(r.P_expectation-r.P)<1e-6)
        if rr['rep']: rows.append(rr)
    frame=pd.DataFrame(rows)
    if frame.empty:return []
    frame=frame.sort_values(['sector','C2','L','P','Delta','mode'])
    frame['local_rank']=frame.groupby(['sector','C2','L','P']).cumcount()+1
    for r in frame.to_dict('records'):
        r['operator_key']=f'{r["rep"]}|L{r["L"]}|P{r["P"]:+d}|r{r["local_rank"]}'
        r['name']=NAMES.get((r['rep'],r['L'],r['P'],r['local_rank']),r['operator_key'])
        r.update(name_metadata(r['name']))
        yield r


def ols(ns,ys,model='linear',min_points=4):
    ns=np.asarray(ns,float); y=np.asarray(ys,float)
    degree=2 if model=='quadratic' else 1
    if len(y)<max(min_points,degree+2): return {'status':'insufficient_points','value':np.nan,'se':np.nan,'Ns':list(map(int,ns))}
    x=1/np.sqrt(ns) if model=='sqrt' else 1/ns
    a=np.column_stack([x**j for j in range(degree+1)])
    c,_,rank,_=np.linalg.lstsq(a,y,rcond=None)
    if rank<a.shape[1]:return {'status':'rank_deficient','value':np.nan,'se':np.nan,'Ns':list(map(int,ns))}
    residual=y-a@c
    cov=(residual@residual)/(len(y)-a.shape[1])*np.linalg.inv(a.T@a)
    return {'status':'ok','value':float(c[0]),'se':math.sqrt(max(0,float(cov[0,0]))),
            'Ns':list(map(int,ns)),'residual_rms':float(np.sqrt(np.mean(residual**2)))}


def extrapolate(values,config=None):
    """Shared policy: model comparisons use the same main-window observations."""
    return extrapolate_policy(values,config)


def cg_lookup(cg,x,o,z,sector):
    key=f'{x}|{o}|{z}|{sector}'; v=cg.get('factors',{}).get(key)
    if isinstance(v,(float,int)): v={'factor':v,'status':'supported'}
    v=v or {}; factor=v.get('factor');status=v.get('status','unsupported')
    if status not in ('supported','validated','ok'):return np.nan,'CG_'+status,key
    if not finite(factor) or float(factor)<=1e-12:return np.nan,'CG_zero_or_undefined',key
    return float(factor),'supported',key


def normalize(r,o3,cg,tensor_validated=False,half_diagonal_subtraction=True,signed_cg=None):
    route,op=INSERTIONS[r['insertion']];l=int(r['rank']);m1=float(r['me_1']);m2=float(r.get('me_2',0))
    diagonal=l==0 and r['X_label']==r['Z_label']
    # The connected scalar insertion subtracts its vacuum identity term on every
    # normalized diagonal state, including exact projected half-sector states.
    accepted_diagonal=diagonal and (r['sector']!='half' or half_diagonal_subtraction)
    identity_overlap=float(r['identity_overlap']) if l==0 and finite(r.get('identity_overlap')) else (1.0 if accepted_diagonal else 0.0)
    signed=accepted_diagonal and route=='S'
    result=dict(route=route,insertion_rep=op,diagonal=diagonal,signed=signed,
                component_sign_preserved=True,
                sign_convention='signed_S_anchor' if signed else 'magnitude_phase_not_fixed',
                physical_publication_allowed=False,physical_publication_status='normalization_unavailable',
                certified_CFT=False,estimate_scope='finite_window_local_operator_proxy_CFT_uncertified')
    try:
        if route=='phi':me=m1;z=float(o3['phi_normalization'])
        elif route=='T':me=m1+(-1)**l*m2;z=float(o3['Z_T'])
        else:
            beta=o3['beta'];me=float(beta[0])*m1+float(beta[1])*m2;z=float(o3['gates']['Z_S_raw'])
            if identity_overlap:me-=float(o3['vacuum_expectation_Os'])*identity_overlap
    except (KeyError,TypeError,ValueError,IndexError):return dict(result,normalization_status='missing_normalization_parameter')
    vac=float(o3.get('vacuum_expectation_Os',0))*identity_overlap if route=='S' else 0
    result.update(me_unprojected=me,me_beta_raw_before_vacuum_subtraction=me+vac,
                  vacuum_subtraction_term=vac,identity_overlap_for_subtraction=identity_overlap,normalization_Z=z,vacuum_subtraction_applied=bool(identity_overlap) and route=='S')
    if route=='S':
        if not (r.get('X_parity_verified_exact') and r.get('Z_parity_verified_exact')):
            return dict(result,normalization_status='singlet_projection_parity_unresolved')
        pf=(1+int(r['X_P_exact'])*int(r['Z_P_exact']))/2
        result.update(operator_projection_factor=pf,operator_projection_definition='S_even=(S+PH(S))/2',
                      operator_projection_proof=js({'PX':r['X_P_exact'],'PZ':r['Z_P_exact'],'factor':pf,'raw_parts_retained':True}))
        me*=pf
        if r['sector']=='half' and diagonal and not half_diagonal_subtraction:
            return dict(result,me=me,normalization_status='half_diagonal_singlet_vacuum_subtraction_not_certified')
    f,status,key=cg_lookup(cg,rep(r['X_C2']),op,rep(r['Z_C2']),r['sector'])
    signed_f=None;sign_status='not_applicable';proof={}
    if accepted_diagonal and route=='T':
        signed_f,sign_status,proof=lookup_signed_factor(signed_cg,rep(r['X_C2']),r['sector'])
        if sign_status=='irrep_multiplicity_unresolved':
            return dict(result,me=me,cg_status='CG_irrep_multiplicity_unresolved',
                        normalization_status='CG_irrep_multiplicity_unresolved',
                        cg_sign_status=sign_status,physical_publication_status='irrep_multiplicity_unresolved')
        if signed_f is not None:
            if status=='supported' and abs(abs(signed_f)-f)>1e-10*max(1.,abs(f)):
                raise ValueError(f'signed_CG_magnitude_mismatch:{key}')
            f=abs(signed_f);status='supported';signed=True
            result.update(signed=True,sign_convention='signed_invariant_CG_certified')
        else:
            # A known CG magnitude remains useful, but its signed component is
            # not a signed invariant.  Never assume the unknown sign is +1.
            result.update(signed=False,sign_convention='magnitude_phase_not_fixed',
                          coefficient_kind='magnitude_only_unknown_signed_CG')
    result.update(me=me,cg_iso=f,cg_status=status,cg_key=key)
    result.update(cg_iso_magnitude=f,cg_iso_signed=signed_f,cg_sign_status=sign_status,
                  cg_sign_certificate_id=proof.get('invariant_id'),
                  invariant_phase_definition=proof.get('phase_definition'),
                  signed_invariant_certified=bool(signed and (route=='S' or signed_f is not None)))
    if status!='supported':return dict(result,normalization_status=status)
    if not finite(z) or abs(z)<=1e-14:return dict(result,normalization_status='zero_or_invalid_normalization')
    spin=math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l))
    mag_iso=spin*abs(me)/abs(z)/f
    component_iso=spin*me/abs(z)/f
    iso=(spin*me/abs(z)/signed_f if signed_f is not None else
         spin*me/z/f if signed and route=='S' else mag_iso)
    result.update(spin_factor=spin,lambda_iso_route=iso,lambda_3j=iso*math.sqrt(DIM[rep(r['Z_C2'])]),
                  lambda_iso_magnitude=mag_iso,lambda_3j_magnitude=mag_iso*math.sqrt(DIM[rep(r['Z_C2'])]),
                  lambda_iso_component_signed=component_iso,lambda_3j_component_signed=component_iso*math.sqrt(DIM[rep(r['Z_C2'])]),
                  normalization_status='ok',tensor_sign_status='not_applicable',
                  physical_publication_allowed=True,physical_publication_status='finite_window_estimate_CFT_uncertified')
    if route=='T' and accepted_diagonal and signed_f is None:
        result.update(physical_publication_allowed=False,physical_publication_status='signed_CG_unverified_magnitude_only')
    if 'coefficient_kind' not in result:
        result['coefficient_kind']='signed_unique_invariant' if signed else 'magnitude_phase_not_fixed'
    if route=='T' and l%2:
        # The previous covariance JSON is retained as evidence, but it cannot
        # globally certify the spacetime operator.  Keep both finite-N numbers.
        result.update(lambda_iso_route_diagnostic=iso,lambda_3j_diagnostic=result['lambda_3j'],
                      lambda_iso_tensor_minus_diagnostic=iso,
                      lambda_iso_tensor_plus_diagnostic=spin*abs(m1+m2)/abs(z)/f,
                      lambda_3j_tensor_minus_diagnostic=result['lambda_3j'],
                      lambda_3j_tensor_plus_diagnostic=spin*abs(m1+m2)/abs(z)/f*math.sqrt(DIM[rep(r['Z_C2'])]),
                      tensor_sign_status='odd_tensor_global_physical_unverified',
                      physical_publication_allowed=False,physical_publication_status='odd_tensor_global_physical_unverified',
                      coefficient_kind='odd_tensor_minus_magnitude_response_diagnostic',
                      old_covariance_flag_ignored=bool(tensor_validated))
    return result


def validate_fullq_row(row):
    """Reject the historical clipped-source protocol; there is no fallback."""
    if row.get('source_profile')!='full_saved_KK_Q_sources_no_tail_drop_v1':
        raise ValueError('fullQ_source_profile_required')
    for key,target in [('source_captured_weight',1.),('source_discarded_weight',0.),('source_coeff_norm2',1.)]:
        if not finite(row.get(key)) or abs(float(row[key])-target)>1e-10*max(1.,abs(target)):
            raise ValueError('fullQ_source_capture_invalid:'+key)


def route_fit_values(rows):
    """Select a common sign policy before fitting, never after the intercept."""
    signed=all(truth(r.get('signed')) and truth(r.get('signed_invariant_certified')) for r in rows)
    values={int(r['N']):(float(r['lambda_3j']) if signed else abs(float(r['lambda_3j']))) for r in rows}
    return values,('signed_invariant_certified' if signed else 'magnitude_phase_not_fixed')


def scale_fit_fields(result,conv,scale,sizes):
    """All intercepts and error components use the selected coefficient unit."""
    for field in ['inf']+[f'N{n}' for n in sizes]:
        value=result.get('lambda_3j_'+field)
        result[f'lambda_{conv}_{field}']=float(value)*scale if finite(value) and finite(scale) else np.nan
    intercepts=('quadratic_intercept','sqrt_intercept','same_main_quadratic_intercept','same_main_sqrt_intercept',
                'all_sizes_quadratic_intercept','all_sizes_sqrt_intercept')
    errors=('SE','sys_window','err_main','quadratic_SE','sqrt_SE','quadratic_model_shift','sqrt_model_shift',
            'same_main_quadratic_SE','same_main_sqrt_SE','all_sizes_quadratic_SE','all_sizes_sqrt_SE','model_diff')
    for field in intercepts+errors:
        value=result.get(field);factor=abs(scale) if field in errors else scale
        result[f'lambda_{conv}_{field}']=float(value)*factor if finite(value) and finite(factor) else np.nan


def compare_routes(a,b,main):
    common=[n for n in main if finite(a.get(f'lambda_3j_N{n}')) and finite(b.get(f'lambda_3j_N{n}'))]
    signed=a.get('sign_convention')==b.get('sign_convention')=='signed_invariant_certified'
    ya=[float(a[f'lambda_3j_N{n}']) for n in common];yb=[float(b[f'lambda_3j_N{n}']) for n in common]
    if not signed:ya=list(map(abs,ya));yb=list(map(abs,yb))
    fa,fb=ols(common,ya),ols(common,yb)
    va,vb=fa['value'],fb['value'];valid=finite(va) and finite(vb)
    negative=not signed and valid and min(va,vb)<0
    return dict(comparison_type='different_insertions' if a.get('route')!=b.get('route') else 'same_insertion_reverse_consistency',
      insertion_A=a.get('route'),insertion_B=b.get('route'),
      common_Ns=';'.join(map(str,common)),n_common=len(common),intercept_A=va,intercept_B=vb,
      route_diff=abs(va-vb) if valid else np.nan,
      comparison_basis='signed_common_invariant_phase' if signed else 'finite_N_magnitudes_before_common_window_fit',
      negative_common_magnitude_intercept=negative,
      status='negative_magnitude_intercept_diagnostic_only' if negative else 'comparable' if len(common)>=4 else 'insufficient_common_sizes',
      included_in_err_main=False,error_normalization='lambda_3j')


def aggregate_route_comparisons(route,comparisons):
    """Microscopic insertion sensitivity and Hermitian reversal are distinct.

    Pair-table route_diff is retained as a generic difference metric.  The
    public route-level route_diff requires a different microscopic insertion.
    """
    relevant=[r for r in comparisons if r['namespace']==route['namespace'] and r['channel_key']==route['channel_key']
              and route['directed_route_key'] in (r['route_A'],r['route_B'])]
    result={}
    for comparison_type,field,status_field in [
        ('different_insertions','route_diff','route_diff_status'),
        ('same_insertion_reverse_consistency','reverse_consistency_diff','reverse_consistency_status')]:
        pairs=[r for r in relevant if r.get('comparison_type')==comparison_type]
        values=[float(r['route_diff']) for r in pairs if finite(r.get('route_diff'))]
        value=max(values) if values else np.nan
        result[field]=value
        result[status_field]=(comparison_type+'_available' if values else comparison_type+'_insufficient_common_sizes' if pairs else 'no_'+comparison_type+'_comparison')
        for conv,scale in [('3j',1.),('iso',1/math.sqrt(DIM[route['C_rep']])),
                           ('trace',1/route['trace_K'] if finite(route.get('trace_K')) else np.nan)]:
            result[f'lambda_{conv}_{field}']=value*scale if finite(value) and finite(scale) else np.nan
    result['reverse_consistency_diff_status']=result['reverse_consistency_status']
    result['route_diff_definition']='different microscopic insertions only; matched main Ns; explicit finite-N sign policy; excluded from err_main'
    result['reverse_consistency_definition']='same microscopic insertion, reversed external states; consistency diagnostic, excluded from route_diff and err_main'
    return result


def read_spectrum(path,config):
    if path is None or not Path(path).exists(): return {},{}
    d=pd.read_csv(path).fillna(''); lookup={}
    if 'threshold' in d:
        d=d[np.isclose(pd.to_numeric(d.threshold,errors='coerce'),float(config.get('kk_threshold',.25)))]
    for r in d.to_dict('records'):
        key=(int(r['N']),str(r['sector']),int(r['L']),int(round(float(r['C2']))),int(r['mode']))
        lookup[key]=r
    tracks={}
    p=config.get('spectrum_all_file')
    if p and Path(p).exists():
        for r in pd.read_csv(p).fillna('').to_dict('records'):
            tracks[(int(r['N']),str(r.get('track_id',r.get('raw_track_id',''))))]=r
    return lookup,tracks


def build_ope(inputs_root,fullq_root,half_root,cg_file,spectrum_catalog_file,out_dir,config=None):
    """Build per-N records, route fits, strict common subsets and evidence audit.

    Required folders contain N#/ope3.toml, N#/parity_kk.csv (inputs),
    N#/xy_blocks_raw.csv (fullQ), and N#/{xy_blocks_raw,projected_catalog}.csv
    (half). Config accepts sizes, main_sizes, window_sizes, spectrum_all_file.
    All file arguments are portable paths; missing inputs are explicit audit rows.
    """
    config=dict(config or {}); sizes=list(map(int,config.get('sizes',range(5,11))))
    main=list(map(int,config.get('main_sizes',sizes[1:])))
    inputs_root=Path(inputs_root);fullq_root=Path(fullq_root);half_root=Path(half_root) if half_root else None
    out=Path(out_dir);out.mkdir(parents=True,exist_ok=True);cg_file=Path(cg_file)
    cg=json.loads(cg_file.read_text(encoding='utf-8'));cg.setdefault('rep_dims',DIM)
    audit=cg_file.parent/'tensor_odd_crosssector_audit.json'
    ta=json.loads(audit.read_text(encoding='utf-8')) if audit.exists() else []
    old_covariance_evidence=bool(ta) and all(r.get('minus_spread',1)<1e-10 for r in ta) and any(r.get('plus_spread',0)>.01 for r in ta)
    tensor_validated=False  # global spacetime/PH operator certificate is absent
    signed_path=Path(config.get('signed_cg_file',cg_file.parent/'signed_cg_certificates.json'))
    signed_cg=load_certificates(signed_path,cg_file)
    speclook,tracks=read_spectrum(spectrum_catalog_file,config)
    insertion_evidence={}
    for n in sizes:
        for route,okey in INSERTION_KEYS.items():
            candidates=[a for key,a in speclook.items() if key[0]==n and str(a.get('operator_key',''))==okey and str(a.get('raw_track_id',''))]
            trackids={str(a['raw_track_id']) for a in candidates}
            for win in ('N5_10','N6_10'):
                insertion_evidence[(n,route,win)]=len(trackids)==1 and any(truth(a.get(f'common_{win}',False)) and truth(a.get('numerically_stable',False)) and truth(a.get('identity_supported',False)) for a in candidates)
                insertion_evidence[(n,route,win,'linear')]=len(trackids)==1 and any(truth(a.get(f'common_{win}',False)) and truth(a.get('linear_window_stable',False)) and truth(a.get('identity_supported',False)) for a in candidates)
    allrows=[];catalog=[];evidence=[];missing=[]
    def register(p):
        if p.exists():evidence.append({'path':str(p.resolve()),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size})
    register(cg_file)
    if audit.exists():register(audit)
    if signed_path.exists():register(signed_path)
    if spectrum_catalog_file is not None:register(Path(spectrum_catalog_file))
    if config.get('spectrum_all_file'):register(Path(config['spectrum_all_file']))
    for n in sizes:
        folder=inputs_root/f'N{n}';o3path=folder/'ope3.toml';register(o3path);register(folder/'parity_kk.csv')
        o3=tomllib.loads(o3path.read_text(encoding='utf-8')) if o3path.exists() else {}
        cat=list(load_integer_catalog(folder,n));catalog+=cat
        lookup={(r['sector'],r['L'],r['C2'],r['mode']):r for r in cat}
        half_lookup={}
        hp=half_root/f'N{n}'/'projected_catalog.csv' if half_root else None
        if hp and hp.exists():
            register(hp)
            for a in pd.read_csv(hp).to_dict('records'):
                a.update(N=n,mode=mode(a['label']),rep=rep(a['C2']),namespace='half_projected_local',parity_verified=True)
                a['operator_key']=f'half_local:{a["label"]}|L{int(a["L"])}';a['name']=a['operator_key'];catalog.append(a)
                a.update(name_status='half_local_component_label',alias_scope='no_cross_sector_or_CFT_identity_claim')
                half_lookup[(int(a['L']),str(a['label']))]=a
        for namespace,rawfile in [('integer_KK',fullq_root/f'N{n}'/'xy_blocks_raw.csv'),('half_projected_local',half_root/f'N{n}'/'xy_blocks_raw.csv' if half_root else None)]:
            if rawfile is None:continue
            if not rawfile.exists():
                if namespace=='integer_KK':raise FileNotFoundError(f'required_fullQ_matrix_file:{rawfile}')
                missing.append(dict(N=n,namespace=namespace,reason='missing_raw_matrix_file',source_file=str(rawfile)));continue
            register(rawfile)
            for manifest in ('run_manifest.toml','stageB_manifest.toml','validation.json','kk_coverage.csv'):
                if (rawfile.parent/manifest).exists():register(rawfile.parent/manifest)
            for idx,rr in enumerate(pd.read_csv(rawfile).to_dict('records'),2):
                if int(rr.get('N',n))!=n:raise ValueError(f'N mismatch in {rawfile}:{idx}')
                if namespace=='integer_KK':validate_fullq_row(rr)
                r=dict(rr,N=n,namespace=namespace,raw_row_id=f'N{n}:{namespace}:row{idx}',source_file=str(rawfile.resolve()))
                if r['insertion'] not in INSERTIONS:
                    r['status']='unsupported_insertion';allrows.append(r);continue
                for prefix,l in [('X',0),('Z',int(r['rank']))]:
                    c=int(round(float(r[f'{prefix}_C2'])));m=mode(r[f'{prefix}_label'])
                    a=half_lookup.get((l,str(r[f'{prefix}_label']))) if namespace=='half_projected_local' else lookup.get((r['sector'],l,c,m))
                    exact=bool(a) and abs(float(a['Delta'])-float(r[f'{prefix}_Delta']))<1e-8
                    if exact and int(a['C2'])!=c:exact=False
                    if abs(float(r[f'{prefix}_C2'])-c)>1e-5:exact=False
                    r[f'{prefix}_identity_status']='exact_local_catalog_key' if exact else 'missing_or_mismatched_exact_catalog_key'
                    r[f'{prefix}_mode']=m;r[f'{prefix}_L']=l;r[f'{prefix}_rep']=rep(c)
                    r[f'{prefix}_operator_key']=a['operator_key'] if exact else f'unresolved:N{n}:{r["sector"]}:L{l}:{r[f"{prefix}_label"]}'
                    r[f'{prefix}_name']=a['name'] if exact else r[f'{prefix}_label']
                    r[f'{prefix}_name_status']=a.get('name_status','local_candidate_label') if exact else 'unresolved_identity_label'
                    r[f'{prefix}_alias_scope']=a.get('alias_scope','finite_N_local_candidate') if exact else 'no_CFT_identity_claim'
                    r[f'{prefix}_P_exact']=int(a['P']) if exact else None
                    r[f'{prefix}_parity_verified_exact']=exact and bool(a['parity_verified'])
                    sr=speclook.get((n,r['sector'],l,c,m),{}) if namespace=='integer_KK' else {}
                    tr=str(sr.get('raw_track_id',''));trrow=tracks.get((n,tr),{})
                    r[f'{prefix}_raw_track_id']=tr
                    for win in ('N5_10','N6_10'):
                        r[f'{prefix}_common_{win}']=bool(tr) and truth(sr.get(f'common_{win}',trrow.get(f'common_{win}',False)))
                    for flag in ('numerically_stable','linear_window_stable','identity_supported','stable_strict_main'):
                        r[f'{prefix}_{flag}']=bool(tr) and truth(sr.get(flag,trrow.get(flag,False)))
                    r[f'{prefix}_spectrum_classification']=sr.get('identity_status',trrow.get('identity_status','unresolved'))
                    r[f'{prefix}_paper_PD']=sr.get('paper_PD',trrow.get('paper_PD','unresolved'))
                r.update(normalize(r,o3,cg,tensor_validated,config.get('half_diagonal_subtraction',True),signed_cg))
                identity=all(r[f'{p}_identity_status']=='exact_local_catalog_key' for p in ('X','Z'))
                odd_tensor=r['route']=='T' and int(r['rank'])%2==1
                r['status']='ok' if identity and r.get('normalization_status')=='ok' else ('identity_unresolved|' if not identity else '')+r.get('normalization_status','normalization_unavailable')
                r['parity_status']='parity_unresolved'
                if all(r[f'{p}_parity_verified_exact'] for p in ('X','Z')):
                    prod=r['X_P_exact']*({'phi':-1,'T':1,'S':1}[r['route']])*r['Z_P_exact']
                    r['parity_rule_product']=prod
                    residual=abs(r.get('me',np.nan)/r.get('normalization_Z',np.nan)) if finite(r.get('normalization_Z')) and abs(r['normalization_Z'])>1e-14 else np.nan
                    r['parity_residual_over_Z']=residual
                    r['parity_status']='selection_allowed' if prod==1 else 'forbidden_residual_pass' if finite(residual) and residual<=1e-10 else 'parity_violation_requires_review'
                    if r['parity_status']=='parity_violation_requires_review':
                        r['lambda_3j_diagnostic']=r.get('lambda_3j')
                        if not odd_tensor:r['lambda_3j']=np.nan
                        r['status']='parity_violation_requires_review';r['physical_publication_allowed']=False
                        r['physical_publication_status']='parity_violation_requires_review'
                xk,zk=r['X_operator_key'],r['Z_operator_key'];ok=INSERTION_KEYS[r['route']]
                r['channel_key']=';'.join(sorted((xk,ok,zk)))+f'|spin={int(r["rank"])}'
                r['directed_route_key']=r['route']+'|X='+xk+'|Z='+zk
                r['channel']=f'{r["X_name"]} x {r["route"]} -> {r["Z_name"]}'
                r['channel_scope']='vacuum_normalization' if r['X_name']=='identity' or r['Z_name']=='identity' else 'nonvacuum_OPE'
                # Bose zeros have a representation-level proof and a numeric gate.
                evidence_bose=cg.get('exchange_parity',{}).get(f'{r["X_rep"]}|{r["insertion_rep"]}|{r["Z_rep"]}',{})
                bose=xk==ok and evidence_bose.get('sign') in (-1,1) and evidence_bose['sign']*(-1)**int(r['rank'])==-1
                r['value_status']='coefficient_unavailable' if not finite(r.get('lambda_3j')) else 'numerical_near_zero' if abs(r['lambda_3j'])<1e-8 else 'numerical_value'
                if r.get('operator_projection_factor')==0:r['value_status']='proved_PH_even_projection_zero'
                elif r['parity_status']=='forbidden_residual_pass':r['value_status']='parity_forbidden_numerical_residual'
                if bose:
                    r['symmetry_proof']=js({'rule':'identical_scalar_Bose_exchange','evidence':evidence_bose,'spin':r['rank']})
                    if finite(r.get('lambda_3j')) and abs(r['lambda_3j'])<=1e-8:r['value_status']='Bose_forbidden_numerical_residual'
                    elif finite(r.get('lambda_3j')):
                        r['lambda_3j_diagnostic']=r['lambda_3j'];r['physical_publication_allowed']=False
                        if odd_tensor:
                            r['value_status']='Bose_primary_forbidden_response_retained'
                            r['physical_publication_status']='odd_tensor_unverified_Bose_primary_forbidden_response'
                        else:
                            r['lambda_3j']=np.nan;r['status']='symmetry_gate_failed';r['value_status']='symmetry_gate_failed'
                            r['physical_publication_status']='symmetry_gate_failed'
                if odd_tensor and identity and r.get('normalization_status')=='ok' and finite(r.get('lambda_3j')):
                    r['diagnostic_gate_status']=r['status'];r['status']='ok'
                    r['numerical_status']='odd_tensor_response_diagnostic_physical_unverified'
                    r['physical_publication_allowed']=False
                    if r['value_status']=='numerical_value':r['value_status']='odd_tensor_unverified_numerical_response'
                r['numerical_fit_eligible']=identity and finite(r.get('lambda_3j')) and r.get('normalization_status')=='ok' and (r['status']=='ok' or odd_tensor)
                r.setdefault('numerical_status','normalized_matrix_element' if r['numerical_fit_eligible'] else 'normalization_or_identity_unavailable')
                if not identity:r['physical_publication_allowed']=False;r['physical_publication_status']='identity_unresolved'
                r['physical_lambda_3j']=r.get('lambda_3j') if r.get('physical_publication_allowed') and r['numerical_fit_eligible'] else np.nan
                for win in ('N5_10','N6_10'):
                    r[f'insertion_spectrum_common_{win}']=insertion_evidence.get((n,r['route'],win),False)
                    r[f'spectrum_linked_common_{win}']=r[f'insertion_spectrum_common_{win}'] and all(r[f'{p}_common_{win}'] and r[f'{p}_numerically_stable'] and r[f'{p}_identity_supported'] for p in ('X','Z'))
                    r[f'insertion_linear_window_common_{win}']=insertion_evidence.get((n,r['route'],win,'linear'),False)
                    r[f'linear_window_stable_linked_common_{win}']=r[f'insertion_linear_window_common_{win}'] and all(r[f'{p}_common_{win}'] and r[f'{p}_linear_window_stable'] and r[f'{p}_identity_supported'] for p in ('X','Z'))
                r['tracking_status']='half_local_parity_mode_rank_hypothesis' if namespace=='half_projected_local' else 'parity_aware_energy_rank_hypothesis_exact_within_N_key'
                r['normalization_convention']='canonical_I_c_l_no_extra_stress_factor'
                allrows.append(r)
    frame=pd.DataFrame(allrows);catframe=pd.DataFrame(catalog)
    if frame.empty:
        result={'status':'no_raw_rows','sizes':sizes};(out/'summary.json').write_text(js(result)+'\n',encoding='utf-8');return result
    frame['selected_for_fit']=False
    accepted=frame[frame.numerical_fit_eligible.fillna(False) & (frame.channel_scope=='nonvacuum_OPE')].copy()
    # Preserve orientation: reversed scalar insertions and sectors must not be
    # silently coalesced; a deterministic preferred sector is selected per route.
    accepted['sector_priority']=accepted.sector.map(SECTOR_PRIORITY).fillna(99)
    selected=accepted.sort_values(['N','namespace','channel_key','directed_route_key','sector_priority','raw_row_id']).drop_duplicates(['N','namespace','channel_key','directed_route_key'])
    frame.loc[frame.raw_row_id.isin(selected.raw_row_id),'selected_for_fit']=True
    refs={}
    if len(catframe):
        for key,g in catframe.groupby('operator_key'):
            refs[key]=float(g.sort_values('N').iloc[-1].Delta)
    routes=[]
    for (namespace,ch,directed),g in selected.groupby(['namespace','channel_key','directed_route_key'],sort=True):
        r=g.iloc[0];vals,sign_policy=route_fit_values(g.to_dict('records'))
        result={k:r.get(k) for k in ('namespace','channel_key','channel','route','directed_route_key','X_name','Z_name','X_operator_key','Z_operator_key','X_rep','Z_rep','insertion_rep')}
        for prefix in ('X','Z'):
            result[f'{prefix}_name_status']=';'.join(sorted(set(g[f'{prefix}_name_status'].astype(str))))
            result[f'{prefix}_alias_scope']=';'.join(sorted(set(g[f'{prefix}_alias_scope'].astype(str))))
        result.update(spin=int(r['rank']),Ns=';'.join(map(str,sorted(vals))),nN=len(vals),raw_rows=';'.join(g.raw_row_id),
                      sign_convention=sign_policy,tracking_status=r['tracking_status'],
                      common_all_sizes=set(sizes)<=set(vals),common_main_sizes=set(main)<=set(vals),
                      common_N5_10=set(range(5,11))<=set(vals),common_N6_10=set(range(6,11))<=set(vals),
                      spectrum_linked_common_N5_10=set(range(5,11))<=set(vals) and bool(g.spectrum_linked_common_N5_10.all()) and g.X_raw_track_id.nunique()==1 and g.Z_raw_track_id.nunique()==1,
                      spectrum_linked_common_N6_10=set(range(6,11))<=set(vals) and bool(g.spectrum_linked_common_N6_10.all()) and g.X_raw_track_id.nunique()==1 and g.Z_raw_track_id.nunique()==1,
                      linear_window_stable_linked_common_N5_10=set(range(5,11))<=set(vals) and bool(g.linear_window_stable_linked_common_N5_10.all()) and g.X_raw_track_id.nunique()==1 and g.Z_raw_track_id.nunique()==1,
                      linear_window_stable_linked_common_N6_10=set(range(6,11))<=set(vals) and bool(g.linear_window_stable_linked_common_N6_10.all()) and g.X_raw_track_id.nunique()==1 and g.Z_raw_track_id.nunique()==1,
                      X_raw_track_ids=';'.join(sorted(set(g.X_raw_track_id)-{''})),Z_raw_track_ids=';'.join(sorted(set(g.Z_raw_track_id)-{''})),
                      X_paper_PD=';'.join(sorted(set(g.X_paper_PD.astype(str)))),Z_paper_PD=';'.join(sorted(set(g.Z_paper_PD.astype(str)))),
                      max_mixing=float(g[['X_sigmaE','Z_sigmaE']].max().max()),
                      parity_statuses=';'.join(sorted(set(g.parity_status))),value_statuses=';'.join(sorted(set(g.value_status))),
                      identity_status='finite_N_exact_local_key_cross_N_rank_hypothesis',
                      cg_sign_statuses=';'.join(sorted(set(g.cg_sign_status.fillna('not_applicable').astype(str)))),
                      coefficient_kinds=';'.join(sorted(set(g.coefficient_kind.fillna('unavailable').astype(str)))),
                      physical_publication_allowed=bool(g.physical_publication_allowed.all()),
                      physical_publication_status=';'.join(sorted(set(g.physical_publication_status.fillna('unavailable').astype(str)))),
                      certified_CFT=False,estimate_scope='finite_window_local_operator_proxy_CFT_uncertified',
                      response_only=any('Bose_primary_forbidden_response_retained' in str(v) for v in g.value_status))
        result.update({f'lambda_3j_N{n}':vals.get(n,np.nan) for n in sizes});result.update(extrapolate(vals,config))
        negative=result['sign_convention']=='magnitude_phase_not_fixed' and finite(result['lambda_3j_inf']) and result['lambda_3j_inf']<0
        result['extrapolation_status']='negative_magnitude_intercept_diagnostic_only' if negative else 'fit_available' if finite(result['lambda_3j_inf']) else 'insufficient_points'
        forbidden_residual=any('forbidden_numerical_residual' in str(v) for v in g.value_status)
        publication_allowed=result['physical_publication_allowed'] and not negative and not forbidden_residual
        result['physical_publication_allowed']=publication_allowed
        result['physical_lambda_3j_inf']=result['lambda_3j_inf'] if publication_allowed else np.nan
        if negative:result['physical_publication_status']='negative_magnitude_intercept_diagnostic_only'
        if r['route']=='T' and int(r['rank'])%2:
            plus={int(a.N):float(a.lambda_3j_tensor_plus_diagnostic) for a in g.itertuples() if finite(a.lambda_3j_tensor_plus_diagnostic)}
            pf=extrapolate(plus,config)
            result.update({f'lambda_3j_tensor_plus_diagnostic_N{n}':plus.get(n,np.nan) for n in sizes})
            result['lambda_3j_tensor_plus_diagnostic_inf']=pf['lambda_3j_inf']
            result['tensor_odd_physical_status']='global_physical_unverified_numerics_retained'
        # canonical C is the spinning state, otherwise the largest finite-N dimension.
        candidates=[(r.X_operator_key,r.X_name,r.X_rep,refs.get(r.X_operator_key,float(r.X_Delta))),
                    (INSERTION_KEYS[r.route],r.route,r.insertion_rep,refs.get(INSERTION_KEYS[r.route],-np.inf)),
                    (r.Z_operator_key,r.Z_name,r.Z_rep,refs.get(r.Z_operator_key,float(r.Z_Delta)))]
        if int(r['rank']):ci=2
        else:ci=max(range(3),key=lambda j:(candidates[j][3],candidates[j][0]))
        rest=sorted((j for j in range(3) if j!=ci),key=lambda j:candidates[j][0]);ai,bi=rest
        for label,j in [('A',ai),('B',bi),('C',ci)]:
            result[label]=candidates[j][1];result[label+'_rep']=candidates[j][2];result[label+'_key']=candidates[j][0]
        result['measured_channel']=result['channel']
        result['channel']=f'{result["A"]} x {result["B"]} -> {result["C"]}'+(f' (L={int(r["rank"])})' if int(r['rank']) else '')
        tk='|'.join(result[a+'_rep'] for a in ('A','B','C'));tv=cg.get('trace_K',{}).get(tk,{})
        if isinstance(tv,(float,int)):tv={'factor':tv,'status':'supported'}
        factor=tv.get('factor',tv.get('K'));factor=float(factor) if finite(factor) and abs(float(factor))>1e-12 and tv.get('status') in ('supported','validated','ok') else np.nan
        result['trace_K']=factor;result['trace_status']=tv.get('status','unsupported')
        for conv,scale in [('3j',1.),('iso',1/math.sqrt(DIM[result['C_rep']])),('trace',1/factor if finite(factor) else np.nan)]:
            scale_fit_fields(result,conv,scale,sizes)
            result[f'physical_lambda_{conv}_inf']=result[f'lambda_{conv}_inf'] if publication_allowed else np.nan
            if r['route']=='T' and int(r['rank'])%2:
                for field in ['inf']+[f'N{n}' for n in sizes]:
                    value=result.get(f'lambda_3j_tensor_plus_diagnostic_{field}')
                    result[f'lambda_{conv}_tensor_plus_diagnostic_{field}']=value*scale if finite(value) and finite(scale) else np.nan
                    minus=result.get(f'lambda_3j_{field}')
                    result[f'lambda_{conv}_tensor_minus_diagnostic_{field}']=minus*scale if finite(minus) and finite(scale) else np.nan
        result['error_normalization']='lambda_3j';routes.append(result)
    routes=pd.DataFrame(routes)
    comparisons=[]
    if len(routes):
        for (_,ch),g in routes.groupby(['namespace','channel_key']):
            rr=g.to_dict('records')
            for i,a in enumerate(rr):
                for b in rr[i+1:]:
                    if a['directed_route_key']==b['directed_route_key']:continue
                    comparison=dict(namespace=a['namespace'],channel_key=ch,route_A=a['directed_route_key'],route_B=b['directed_route_key'],
                                    **compare_routes(a,b,main))
                    if a['C_rep']!=b['C_rep']:raise ValueError('route_comparison_canonical_rep_mismatch:'+ch)
                    for conv,scale in [('3j',1.),('iso',1/math.sqrt(DIM[a['C_rep']])),
                                       ('trace',1/a['trace_K'] if finite(a['trace_K']) else np.nan)]:
                        for field in ('intercept_A','intercept_B','route_diff'):
                            value=comparison[field]
                            comparison[f'lambda_{conv}_{field}']=value*scale if finite(value) and finite(scale) else np.nan
                    comparison['physical_comparison_allowed']=bool(a['physical_publication_allowed'] and b['physical_publication_allowed'] and not comparison['negative_common_magnitude_intercept'])
                    comparisons.append(comparison)
        for idx,r in routes.iterrows():
            for key,value in aggregate_route_comparisons(r.to_dict(),comparisons).items():routes.loc[idx,key]=value
    # Finite observed union only: unresolved identities do not invent cross-N channels.
    for (namespace,ch,directed),g in frame[frame.channel_scope=='nonvacuum_OPE'].groupby(['namespace','channel_key','directed_route_key']):
        observed=set(map(int,g.N));available=set(map(int,g.loc[g.numerical_fit_eligible.fillna(False),'N']))
        for n in (sorted(observed) if 'unresolved:N' in ch else sizes):
            if n in available:continue
            q=g[g.N==n]
            reasons=';'.join(sorted(set(q.status))) if len(q) else 'observed_union_route_not_extracted_at_size'
            gap='selection_forbidden' if len(q) and set(q.status)=={'CG_representation_forbidden'} else 'unsupported_CG' if len(q) and all(str(v).startswith('CG_') for v in q.status) else 'coefficient_missing_or_unresolved'
            missing.append(dict(N=n,namespace=namespace,channel_key=ch,directed_route_key=directed,
                reason=reasons,gap_level=gap,
                observed_Ns=';'.join(map(str,sorted(observed))),usable_Ns=';'.join(map(str,sorted(available))),
                scope='observed_finite_channel_union'))
    write(frame,out/'per_N_rows.csv');write(selected.drop(columns=['sector_priority'],errors='ignore'),out/'per_N_selected.csv')
    write(frame[~frame.physical_publication_allowed.fillna(False)],out/'physical_publication_exclusions.csv')
    write(catframe,out/'operator_catalog.csv');write(routes,out/'routes.csv',('channel_key','route','fit_status'))
    write(pd.DataFrame(comparisons),out/'route_comparisons.csv',('channel_key','route_A','route_B','route_diff','status'))
    write(pd.DataFrame(missing),out/'missing_channels.csv',('N','namespace','reason'))
    integer=routes[routes.namespace=='integer_KK'].copy() if len(routes) else routes
    half=routes[routes.namespace=='half_projected_local'].copy() if len(routes) else routes
    write(half,out/'half_projected_local_routes.csv',('channel_key','route','fit_status'))
    strict=integer[integer.common_N5_10] if len(integer) else integer
    supp=integer[integer.common_N6_10 & ~integer.common_N5_10] if len(integer) else integer
    linked=integer[integer.spectrum_linked_common_N5_10] if len(integer) else integer
    linked_supp=integer[integer.spectrum_linked_common_N6_10 & ~integer.spectrum_linked_common_N5_10] if len(integer) else integer
    linear_linked=integer[integer.linear_window_stable_linked_common_N5_10].copy() if len(integer) else integer
    linear_linked_supp=integer[integer.linear_window_stable_linked_common_N6_10 & ~integer.linear_window_stable_linked_common_N5_10].copy() if len(integer) else integer
    if len(linear_linked):linear_linked['stability_policy']='linear_window_only_model_sensitivity_retained'
    if len(linear_linked_supp):linear_linked_supp['stability_policy']='linear_window_only_model_sensitivity_retained'
    write(strict,out/'common_N5_10.csv',('channel_key','route','fit_status'));write(supp,out/'supplemental_N6_10.csv',('channel_key','route','fit_status'))
    write(linked,out/'spectrum_linked_common_N5_10.csv',('channel_key','route','fit_status'));write(linked_supp,out/'spectrum_linked_supplemental_N6_10.csv',('channel_key','route','fit_status'))
    write(linear_linked,out/'linear_window_stable_linked_common_N5_10.csv',('channel_key','route','fit_status','stability_policy'))
    write(linear_linked_supp,out/'linear_window_stable_linked_supplemental_N6_10.csv',('channel_key','route','fit_status','stability_policy'))
    # One reviewable core row per canonical channel, selected by established insertion priority.
    named_all=integer[integer.X_name.isin(set(NAMES.values())) & integer.Z_name.isin(set(NAMES.values()))].copy() if len(integer) else integer
    named=named_all[~named_all.response_only].copy() if len(named_all) else named_all
    named_responses=named_all[named_all.response_only].copy() if len(named_all) else named_all
    if len(named):
        named['preference']=named.route.map(PREFERENCE);named=named.sort_values(['channel_key','preference','directed_route_key']).drop_duplicates('channel_key').drop(columns='preference')
    write(named,out/'normalized_named_core.csv',('channel_key','route','fit_status'))
    write(named_responses,out/'diagnostic_named_responses.csv',('channel_key','route','fit_status'))
    summary={'status':'complete','sizes':sizes,'main_sizes':main,'raw_rows':len(frame),'integer_raw_rows':int((frame.namespace=='integer_KK').sum()),
             'half_raw_rows':int((frame.namespace=='half_projected_local').sum()),'usable_raw_rows':int((frame.status=='ok').sum()),
             'routes':len(routes),'integer_routes':len(integer),'half_local_routes':len(half),'common_N5_10_routes':len(strict),
             'supplemental_N6_10_routes':len(supp),'spectrum_linked_common_N5_10_routes':len(linked),
             'spectrum_linked_supplemental_N6_10_routes':len(linked_supp),'normalized_named_core_channels':len(named),
             'linear_window_stable_linked_common_N5_10_routes':len(linear_linked),'linear_window_stable_linked_supplemental_N6_10_routes':len(linear_linked_supp),
             'tensor_odd_sign_validated':False,'old_SO5_covariance_evidence_present':old_covariance_evidence,
             'tensor_odd_physical_publication_policy':'disabled_globally_numerical_minus_plus_responses_retained',
             'signed_diagonal_tensor_certificate':str(signed_path),
             'signed_diagonal_tensor_certified_rows':int(((frame.route=='T') & frame.diagonal & frame.signed_invariant_certified.fillna(False)).sum()),
             'signed_diagonal_tensor_magnitude_only_rows':int(((frame.route=='T') & frame.diagonal & (frame.coefficient_kind=='magnitude_only_unknown_signed_CG')).sum()),
             'diagnostic_named_response_routes':len(named_responses),
             'physical_publication_allowed_raw_rows':int(frame.physical_publication_allowed.fillna(False).sum()),
             'certified_CFT_coefficients':0,
             'negative_magnitude_intercepts_diagnostic_only':int((routes.extrapolation_status=='negative_magnitude_intercept_diagnostic_only').sum()) if len(routes) else 0,
             'status_counts':frame.status.value_counts().to_dict(),'source_evidence':evidence,
             'limitations':['Cross-N operator rank is a hypothesis, not wavefunction tracking.','Half projected states retain an independent namespace; no integer nearest-energy join.','RouteDiff compares different microscopic insertions on common sizes; same-insertion reversal is a separate consistency diagnostic. Both are excluded from err_main.','Odd tensor numerical responses are retained but global physical publication is disabled.','Unknown signed CGs provide magnitude-only data; unresolved multiplicities remain blocked.','No finite-window coefficient is a certified continuum CFT coefficient.']}
    (out/'summary.json').write_text(json.dumps(clean(summary),ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return summary
