"""Portable, evidence-preserving scalar x scalar OPE merge (Python 3.11+).

Usage: python merge_analyze.py --inputs ../inputs --cg ../cg_factors.json --out ../tables
Only JSON/TOML/CSV/TSV inputs are read; no pickle or executable input is loaded.
Candidate identities and cross-N trajectories are hypotheses, never primary certificates.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import tomllib
from collections import Counter
import numpy as np
import pandas as pd

REP_C2 = {0:'1',2:'5',3:'10',5:'14',6:'35',8:'35p',9:'30',10:'81',14:'55'}
DIM = {'1':1,'5':5,'10':10,'14':14,'35':35,'35p':35,'30':30,'81':81,'55':55}
INSERTIONS = {'gamma2':('phi','5'),'tensorG':('T','14'),'singlet':('S','1')}
PREFERENCE = {'phi':0,'T':1,'S':2}
SECTOR_PRIORITY = {'s0_s0':0,'s1_s1':1,'half':2,'s2_s2':3}
NAMES = {('1',0,1,1):'identity',('1',0,1,2):'S',('1',0,1,3):'S_prime',
         ('1',0,-1,1):'S_minus',('5',0,-1,1):'phi',('5',0,-1,2):'phi_prime',
         ('5',0,-1,3):'phi_double_prime',('14',0,1,1):'T',('14',0,1,2):'T_prime',
         ('14',0,1,3):'T_double_prime',('30',0,-1,1):'M6pi',('55',0,1,1):'M8pi',
         ('10',1,1,1):'J',('1',2,1,1):'stress'}
EXPECTED_NS = list(range(5,12))

def finite(x):
    try: return math.isfinite(float(x))
    except (ValueError, TypeError): return False

def clean_json(x):
    if isinstance(x, dict): return {str(k):clean_json(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [clean_json(v) for v in x]
    if isinstance(x,np.generic): return clean_json(x.item())
    if isinstance(x,float) and not math.isfinite(x): return None
    return x

def json_write(p, obj):
    p.write_text(json.dumps(clean_json(obj),ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

def rep(c2):
    if not finite(c2): return None
    k=round(float(c2))
    return REP_C2.get(k) if abs(float(c2)-k)<1e-4 else None

def first(row, keys, default=None):
    for k in keys:
        if k in row and pd.notna(row[k]): return row[k]
    return default

def sector_of(row):
    s=first(row,['sector','block'])
    if s is not None: return str(s)
    a,b=first(row,['sA','s_A','a']),first(row,['sB','s_B','b'])
    if a is not None and b is not None:
        if float(a)==float(b)==0.5: return 'half'
        return f's{float(a):g}_s{float(b):g}'
    return 'unspecified'

def load_catalog(path, n, threshold=0.25):
    """Preserve every KK row, assign parity-aware within-sector rank hypotheses.

    No rounded-Delta deduplication. Exact source-ID duplicates may only share a
    rank after their full diagnostics agree. Different source rows remain visible.
    """
    if not path.exists(): return pd.DataFrame()
    frame=pd.read_csv(path)
    if 'threshold' in frame:
        frame=frame[np.isclose(pd.to_numeric(frame.threshold,errors='coerce'),threshold)].copy()
    rows=[]
    for i,r in frame.iterrows():
        rr=r.to_dict(); c=first(rr,['C2','c2']); rrrep=rep(c)
        p=first(rr,['P','parity']); d=first(rr,['Delta','delta'])
        if rrrep is None or not finite(d) or not finite(p): continue
        p=int(round(float(p)))
        if p not in (-1,1): continue
        mode=first(rr,['mode','m','mode_index','j'],np.nan)
        sid=first(rr,['state_id','label','mode_label','state_key'],'')
        if not sid and finite(mode): sid=f'kk_C2_{float(c):g}_m{int(mode)}'
        rows.append(dict(N=n,kk_row_id=f'N{n}:parity_kk:row{i+2}',sector=sector_of(rr),rep=rrrep,
                         C2=float(c),L=int(first(rr,['L','l'],0)),P=p,Delta=float(d),
                         sigmaE=float(first(rr,['sigmaE','energy_mixing_residual'],np.nan)),
                         K2=float(first(rr,['K2','k2'],np.nan)),
                         P_expectation=float(first(rr,['P_expectation','parity_expectation'],np.nan)),
                         source_state_id=str(sid),source_mode=mode,
                         raw_evidence=json.dumps(clean_json(rr),ensure_ascii=False)))
    c=pd.DataFrame(rows)
    if c.empty: return c
    c=c.sort_values(['rep','L','P','sector','Delta','kk_row_id']).reset_index(drop=True)
    c['rank']=0
    for _,idx in c.groupby(['rep','L','P','sector']).groups.items():
        # All distinct saved rows retain rank; explicit duplicate state IDs only
        # share a rank if Delta, sigmaE and K2 agree at tight numerical tolerance.
        seen={}; rank=0
        for j in idx:
            r=c.loc[j]; sid=r.source_state_id
            signature=(sid,float(r.Delta),float(r.sigmaE) if finite(r.sigmaE) else None,float(r.K2) if finite(r.K2) else None)
            if sid and signature in seen: c.loc[j,'rank']=seen[signature]
            else:
                rank+=1; c.loc[j,'rank']=rank
                if sid: seen[signature]=rank
    c['operator_key']=[f'{r.rep}|L{r.L}|P{r.P:+d}|r{r.rank}' for r in c.itertuples()]
    c['name']=[NAMES.get((r.rep,r.L,r.P,r.rank),f'{r.rep}_L{r.L}_P{r.P:+d}_r{r.rank}') for r in c.itertuples()]
    c['state_classification']='KK_candidate_not_certified_primary'
    c['tracking_method']='parity_aware_energy_rank_hypothesis_no_wavefunction_tracking'
    return c

def match_state(catalog, rr, prefix, n, tol=0.02):
    label=str(rr[f'{prefix}_label']); sector=str(rr['sector']); l=0 if prefix=='X' else int(rr['rank'])
    delta=float(rr[f'{prefix}_Delta']); rrrep=rep(rr[f'{prefix}_C2'])
    rawid=f'N{n}:{sector}:L{l}:{label}'
    base=dict(raw_state_id=rawid,raw_label=label,raw_Delta=delta,rep=rrrep,L=l,
              sigmaE=float(rr.get(f'{prefix}_sigmaE',np.nan)),K2=float(rr.get(f'{prefix}_K2',np.nan)))
    if rrrep is None: return dict(base,status='unsupported_representation',candidate_ids='')
    if catalog.empty: return dict(base,status='missing_parity_file_or_candidates',candidate_ids='')
    q=catalog[(catalog.rep==rrrep)&(catalog.L==l)]
    local=q[q.sector==sector]
    use_local=not local.empty
    if use_local: q=local
    exact=q[q.source_state_id==label] if label else q.iloc[:0]
    if len(exact)==1:
        if abs(exact.iloc[0].Delta-delta)>1e-7:
            return dict(base,status='explicit_source_label_Delta_mismatch',candidate_ids=str(exact.iloc[0].kk_row_id))
        q=exact; method='explicit_label'
    else:
        q=q[(q.Delta-delta).abs()<tol]; method='energy_neighbour'
    ids=';'.join(q.kk_row_id.astype(str))
    # Multiple nearby candidates remain ambiguous, even if one is marginally closer.
    # This prevents an energy-neighbour match from silently identifying near degeneracies.
    keys=q.operator_key.unique()
    if len(keys)!=1: return dict(base,status='matching_ambiguity' if len(q) else 'no_energy_match',candidate_ids=ids)
    q=q.sort_values(['Delta','kk_row_id']); r=q.iloc[0]
    return dict(base,status='matched',operator_key=r.operator_key,name=r['name'],P=int(r.P),
                kk_row_id=r.kk_row_id,candidate_ids=ids,match_gap=abs(r.Delta-delta),
                match_method=method+('_same_sector' if use_local else '_cross_sector_inferred'),
                sigmaE=max(base['sigmaE'],r.sigmaE) if finite(base['sigmaE']) and finite(r.sigmaE) else r.sigmaE,
                candidate_Delta=float(r.Delta),identity_warning=('raw_half_sector_to_KK_candidate' if sector=='half' else '')+
                (';cross_sector_rank_inferred' if not use_local else ''),
                parity_eigenstate_verified=finite(r.P_expectation) and abs(float(r.P_expectation)-int(r.P))<1e-6)

def cg_lookup(cg, xr, op, zr, sector):
    key='|'.join((str(xr),op,str(zr),sector))
    v=cg.get('factors',cg.get('cg_factors',{})).get(key)
    if v is None: return np.nan,'CG_unsupported',key
    if isinstance(v,(int,float)): v={'factor':v,'status':'supported'}
    value=v.get('factor',v.get('cg_iso',np.nan)); status=v.get('status','unsupported')
    if status not in ('supported','validated','ok'): return np.nan,'CG_'+str(status),key
    if not finite(value) or float(value)<=1e-12: return np.nan,'CG_zero_or_undefined',key
    return float(value),'supported',key

def trace_lookup(cg,a,b,c):
    key='|'.join((a,b,c)); v=cg.get('trace_K',{}).get(key)
    if v is None: return np.nan,'trace_unsupported'
    if isinstance(v,(int,float)): v={'factor':v,'status':'supported'}
    factor=v.get('factor',v.get('K',np.nan)); status=v.get('status','unsupported')
    return (float(factor),'supported') if status in ('supported','validated','ok') and finite(factor) and abs(float(factor))>1e-12 else (np.nan,'trace_'+status)

def normalize(rr,o3,cg):
    route,op=INSERTIONS[str(rr['insertion'])]; l=int(rr['rank'])
    me1=float(rr['me_1']); me2=float(rr.get('me_2',0)); diag=rr['sector']!='half' and rr['X_label']==rr['Z_label'] and l==0
    try:
        if route=='phi': me=me1; zo=float(o3['phi_normalization'])
        elif route=='T': me=me1+(-1)**l*me2; zo=float(o3['Z_T'])
        else:
            beta=o3['beta']; me=float(beta[0])*me1+float(beta[1])*me2
            zo=float(o3['gates']['Z_S_raw'])
            if diag: me-=float(o3['vacuum_expectation_Os'])
    except (KeyError,TypeError,ValueError,IndexError):
        return dict(route=route,insertion_rep=op,normalization_status='missing_normalization_parameter')
    factor,cstatus,key=cg_lookup(cg,rep(rr['X_C2']),op,rep(rr['Z_C2']),str(rr['sector']))
    signed=diag and route in ('T','S')
    result=dict(route=route,insertion_rep=op,me=me,normalization_Z=zo,diagonal=diag,signed=signed,
                sign_convention='diagonal_signed' if signed else 'magnitude_phase_not_fixed',cg_iso=factor,cg_status=cstatus,cg_key=key)
    if cstatus!='supported': return dict(result,normalization_status=cstatus)
    if not finite(zo) or abs(zo)<=1e-14: return dict(result,normalization_status='zero_or_invalid_normalization')
    spin=math.sqrt(math.prod(range(1,2*l+2,2))/math.factorial(l))
    den=zo if signed and route=='S' else abs(zo)
    iso=spin*(me if signed else abs(me))/den/factor
    dim=cg.get('rep_dims',DIM).get(rep(rr['Z_C2']))
    final=dict(result,normalization_status='ok' if dim else 'missing_rep_dimension',lambda_iso=iso,
                lambda_3j=iso*math.sqrt(float(dim)) if dim else np.nan,spin_factor=spin)
    if route=='T' and l%2:
        final['tensor_sign_status']='tensor_odd_sign_unvalidated'
        final['lambda_3j_tensor_plus']=spin*abs(me1+me2)/abs(zo)/factor*math.sqrt(float(dim)) if dim else np.nan
    else: final['tensor_sign_status']='not_applicable'
    return final

def ols(ns,ys,degree=1):
    """Unweighted OLS intercept with residual-estimated standard error."""
    x=1/np.asarray(ns,float); y=np.asarray(ys,float)
    design=np.column_stack([x**j for j in range(degree+1)])
    if len(y)<degree+3: return dict(value=np.nan,se=np.nan,status='insufficient_points',Ns=list(map(int,ns)))
    c,_,rank,_=np.linalg.lstsq(design,y,rcond=None)
    if rank<degree+1: return dict(value=np.nan,se=np.nan,status='rank_deficient',Ns=list(map(int,ns)))
    resid=y-design@c; cov=(resid@resid)/(len(y)-degree-1)*np.linalg.inv(design.T@design)
    return dict(value=float(c[0]),se=math.sqrt(max(0,float(cov[0,0]))),status='ok',Ns=list(map(int,ns)))

def extrapolate(values):
    def w(lo,hi,degree=1):
        ns=sorted(n for n,v in values.items() if lo<=n<=hi and finite(v))
        return ols(ns,[values[n] for n in ns],degree)
    main=w(6,11); alt1=w(5,10); alt2=w(7,11); quad=w(5,11,2)
    alts=[abs(a['value']-main['value']) for a in (alt1,alt2) if finite(a['value']) and finite(main['value'])]
    sys=max(alts) if alts else np.nan
    err=math.hypot(main['se'],sys) if finite(main['se']) and finite(sys) else np.nan
    out=dict(lambda_3j_inf=main['value'],SE=main['se'],sys_window=sys,err_main=err,
             fit_status=main['status'],fit_Ns=';'.join(map(str,main['Ns'])),
             main_window_complete=main['Ns']==list(range(6,12)),
             linear_N5_10=alt1['value'],linear_N7_11=alt2['value'],
             linear_N5_10_Ns=';'.join(map(str,alt1['Ns'])),linear_N7_11_Ns=';'.join(map(str,alt2['Ns'])),
             window_sensitivity_status='complete' if len(alts)==2 else 'partial' if alts else 'unavailable',
             quadratic_N5_11=quad['value'],quadratic_Ns=';'.join(map(str,quad['Ns'])),
             quadratic_sensitivity=abs(quad['value']-main['value']) if finite(quad['value']) and finite(main['value']) else np.nan)
    return out

def channel_identity(row, refdims):
    xkey=row['X_operator_key']; zkey=row['Z_operator_key']; okey={'phi':'5|L0|P-1|r1','T':'14|L0|P+1|r1','S':'1|L0|P+1|r2'}[row['route']]
    keys=[xkey,okey,zkey]; names=[row['X_name'],row['route'],row['Z_name']]; reps=[row['X_rep'],row['insertion_rep'],row['Z_rep']]
    l=int(row['rank']); i=2 if l else max(range(3),key=lambda j:(refdims.get(keys[j],-np.inf),keys[j]))
    rest=sorted([j for j in range(3) if j!=i],key=lambda j:keys[j])
    a,b=rest
    return dict(channel_key=';'.join(sorted(keys))+f'|spin={l}',A=names[a],B=names[b],C=names[i],
                A_key=keys[a],B_key=keys[b],C_key=keys[i],A_rep=reps[a],B_rep=reps[b],C_rep=reps[i],
                channel=f'{names[a]} x {names[b]} -> {names[i]}'+(f' (L={l})' if l else ''))

def bose_proof(cg,xkey,route,zrep,l):
    okey={'phi':'5|L0|P-1|r1','T':'14|L0|P+1|r1','S':'1|L0|P+1|r2'}[route]
    if xkey!=okey: return None
    xr={'phi':'5','T':'14','S':'1'}[route]
    evidence=cg.get('exchange_parity',{}).get(f'{xr}|{xr}|{zrep}',{})
    sign=evidence.get('sign')
    if sign in (-1,1) and sign*(-1)**l==-1:
        return dict(rule='identical_physical_scalar_Bose_exchange',operator_key=xkey,
                    internal_exchange_sign=sign,orbital_exchange_sign=(-1)**l,
                    evidence=evidence)
    return None

def enumerate_expected(cat,allrows,cg,refs,file_status):
    records=[]
    present={(int(n),ch,route):g for (n,ch,route),g in allrows.groupby(['N','channel_key','route'])}
    for n,c in cat.groupby('N'):
        unique=c.sort_values(['sector','Delta']).drop_duplicates('operator_key')
        sources=unique[(unique.L==0)&(unique.Delta<=5)&(unique.name!='identity')]
        targets=unique[(unique.L<=4)&(unique.Delta<=6.6)&(unique.name!='identity')]
        seen=set()
        sectors={k:set(g.sector)-{'unspecified'} for k,g in c.groupby('operator_key')}
        for x in sources.to_dict('records'):
            for z in targets.to_dict('records'):
                for route,op in [('phi','5'),('T','14'),('S','1')]:
                    item=dict(X_operator_key=x['operator_key'],Z_operator_key=z['operator_key'],route=route,
                              X_name=x['name'],Z_name=z['name'],X_rep=x['rep'],Z_rep=z['rep'],insertion_rep=op,rank=z['L'])
                    ident=channel_identity(item,refs); ch=ident['channel_key']; key=(ch,route)
                    if key in seen: continue
                    seen.add(key)
                    factor_records=[cg.get('factors',{}).get(f'{x["rep"]}|{op}|{z["rep"]}|{s}',{}) for s in SECTOR_PRIORITY]
                    statuses={r.get('status','CG_unsupported') if isinstance(r,dict) else 'supported' for r in factor_records}
                    product=cg.get('tensor_products',{}).get(f'{x["rep"]}|{op}|{z["rep"]}',{})
                    global_status=product.get('status')
                    allowed=[s for s,r in zip(SECTOR_PRIORITY,factor_records) if isinstance(r,(float,int)) or (r.get('status') in ('supported','validated','ok'))]
                    multiplicity=global_status=='irrep_multiplicity_unresolved' or 'irrep_multiplicity_unresolved' in statuses
                    # All forbidden products are documented as selection rows, not missing calculations.
                    forbidden=global_status=='representation_forbidden' or (not global_status and 'representation_forbidden' in statuses and statuses<={'representation_forbidden','sector_component_absent_or_nonunique'})
                    shared=sectors[x['operator_key']]&sectors[z['operator_key']]
                    extraction={'s0_s0'} if route=='S' else set(SECTOR_PRIORITY)
                    eligible=shared&extraction&set(allowed)
                    proof=bose_proof(cg,x['operator_key'],route,z['rep'],z['L'])
                    g=present.get((int(n),ch,route)); measured=len(g) if g is not None else 0
                    usable=int((g.status=='ok').sum()) if g is not None else 0
                    gate_failed=g is not None and 'zero_gate_status' in g and (g.zero_gate_status=='symmetry_gate_failed').any()
                    if gate_failed: status='measured_unusable'; reason='symmetry_gate_failed'
                    elif proof: status='selection_forbidden'; reason='identical_scalar_Bose_exchange'
                    elif forbidden: status='selection_forbidden'; reason='SO5_tensor_product_forbidden'
                    elif usable: status='measured_usable'; reason=''
                    elif multiplicity: status='unsupported'; reason='irrep_multiplicity_unresolved'
                    elif measured: status='measured_unusable'; reason=';'.join(sorted(set(g.status)))
                    elif file_status[int(n)]['xy_blocks_raw.csv']=='missing': status='missing'; reason='missing_matrix_file'
                    elif not shared: status='missing'; reason='no_shared_saved_sector_component'
                    elif not (shared&extraction): status='missing'; reason='shared_component_not_in_extraction_scope'
                    elif not allowed: status='unsupported'; reason=';'.join(sorted(statuses))
                    elif not eligible: status='missing'; reason='supported_CG_component_not_saved_in_shared_extracted_sector'
                    else: status='missing'; reason='eligible_component_matrix_not_extracted'
                    records.append(dict(N=int(n),**ident,route=route,status=status,reason=reason,
                        X_operator_key=x['operator_key'],Z_operator_key=z['operator_key'],X_rep=x['rep'],Z_rep=z['rep'],spin=int(z['L']),
                        X_Delta=x['Delta'],Z_Delta=z['Delta'],eligible_sectors=';'.join(sorted(eligible)),
                        shared_saved_sectors=';'.join(sorted(shared)),CG_statuses=';'.join(sorted(statuses)),
                        tensor_product_status=global_status or 'global_product_metadata_unavailable',tensor_product_multiplicity=product.get('multiplicity',np.nan),
                        measured_raw_rows=measured,usable_rows=usable,symmetry_proof=json.dumps(proof,ensure_ascii=False) if proof else ''))
    return pd.DataFrame(records)

def coverage_status(frame,sector,l,c2):
    if frame.empty: return 'coverage_file_missing_or_empty'
    q=frame.copy()
    if 'threshold' in q: q=q[np.isclose(pd.to_numeric(q.threshold,errors='coerce'),0.25)]
    if 'L' in q: q=q[pd.to_numeric(q.L,errors='coerce')==l]
    if 'C2' in q: q=q[np.isclose(pd.to_numeric(q.C2,errors='coerce'),float(c2))]
    if 'sA' in q and 'sB' in q and sector!='half':
        m=re.fullmatch(r's([0-9.]+)_s([0-9.]+)',sector)
        if m: q=q[(pd.to_numeric(q.sA,errors='coerce')==float(m[1]))&(pd.to_numeric(q.sB,errors='coerce')==float(m[2]))]
    if sector=='half': return 'half_raw_no_KK_coverage_certificate'
    return ';'.join(sorted(set(q.status.astype(str)))) if 'status' in q and len(q) else 'coverage_channel_not_found'

def write_csv(frame,path,columns=None):
    if frame.empty and columns: frame=pd.DataFrame(columns=columns)
    frame.to_csv(path,index=False,float_format='%.15g')

def scaled_normalizations(record,cg):
    """Scale coefficients and errors in the canonical A x B -> C orientation."""
    result={}; dim=cg.get('rep_dims',DIM).get(record.get('C_rep'))
    scales={'iso':1/math.sqrt(float(dim)) if dim else np.nan,
            'trace':1/float(record['trace_K']) if finite(record.get('trace_K')) and abs(float(record['trace_K']))>1e-12 else np.nan}
    for convention,scale in scales.items():
        for n in EXPECTED_NS:
            value=record.get(f'lambda_3j_N{n}',np.nan)
            result[f'lambda_{convention}_N{n}']=value*scale if finite(value) and finite(scale) else np.nan
        for error in ['err_main','route_diff','err_with_route','quadratic_sensitivity']:
            value=record.get(error,np.nan)
            result[f'lambda_{convention}_{error}']=value*abs(scale) if finite(value) and finite(scale) else np.nan
    result['error_normalization']='lambda_3j'
    return result

def route_comparisons(record,group):
    alts=[]
    for alt in group.to_dict('records'):
        if alt['route']==record['route']: continue
        mainvals={n:record.get(f'lambda_3j_N{n}',np.nan) for n in range(6,12)}
        altvals={n:alt.get(f'lambda_3j_N{n}',np.nan) for n in range(6,12)}
        common=[n for n in range(6,12) if finite(mainvals[n]) and finite(altvals[n])]
        main_common=ols(common,[mainvals[n] for n in common])['value']
        alt_common=ols(common,[altvals[n] for n in common])['value']
        comparable=len(common)>=4
        alts.append(dict(route=alt['route'],lambda_3j_inf=alt['lambda_3j_inf'],fit_Ns=alt['fit_Ns'],common_Ns=common,
            main_common_intercept=main_common,alternative_common_intercept=alt_common,comparable=comparable,
            difference=abs(abs(main_common)-abs(alt_common)) if comparable else np.nan))
    diffs=[a['difference'] for a in alts if finite(a['difference'])]
    difference=max(diffs) if diffs else np.nan
    return dict(route_diff=difference,err_with_route=math.hypot(record['err_main'],difference) if finite(record.get('err_main')) and finite(difference) else np.nan,
        route_comparison_status='compared_on_common_main_sizes' if diffs else 'insufficient_common_main_sizes' if alts else 'no_alternative_route',
        route_common_Ns=json.dumps({a['route']:a['common_Ns'] for a in alts}),alternative_routes=json.dumps(clean_json(alts),ensure_ascii=False))

def run(inputs,cgpath,out,legacy_singlet=False):
    out.mkdir(parents=True,exist_ok=True)
    cg=json.loads(cgpath.read_text(encoding='utf-8')) if cgpath and cgpath.exists() else {}
    cg.setdefault('rep_dims',DIM)
    tensor_audit_path=cgpath.parent/'tensor_odd_crosssector_audit.json' if cgpath else None
    tensor_audit=json.loads(tensor_audit_path.read_text(encoding='utf-8')) if tensor_audit_path is not None and tensor_audit_path.exists() else []
    tensor_sign_validated=bool(tensor_audit) and all(r.get('minus_spread',1)<1e-10 for r in tensor_audit) and any(r.get('plus_spread',0)>.01 for r in tensor_audit)
    evidence=[]; file_status={}; catalogs=[]; raw=[]; coverage={}; coverage_cache={}; match_cache={}; counts={}; unmatched=[]
    files=['xy_blocks_raw.csv','ope3.toml','parity_kk.csv','spectrum.tsv','kk_channel_coverage.csv']
    for n in EXPECTED_NS:
        folder=inputs/f'N{n}'; state={}
        for f in files+['manifest.json','manifest.toml','coverage.toml','coverage_run.toml','parity.csv','kk_projected_states.csv','ope3_named.csv','ope3_phiphi_spin_parity.csv']:
            p=folder/f; state[f]='present' if p.exists() else 'missing'
            if p.exists(): evidence.append(dict(N=n,path=str(p.resolve()),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size))
        file_status[n]=state
        cat=load_catalog(folder/'parity_kk.csv',n); catalogs.append(cat)
        coverage[n]=pd.read_csv(folder/'kk_channel_coverage.csv') if state['kk_channel_coverage.csv']=='present' else pd.DataFrame()
        if state['xy_blocks_raw.csv']!='present': counts[n]=0; continue
        frame=pd.read_csv(folder/'xy_blocks_raw.csv'); counts[n]=len(frame)
        o3=tomllib.loads((folder/'ope3.toml').read_text(encoding='utf-8')) if state['ope3.toml']=='present' else {}
        for idx,r in frame.iterrows():
            rr=r.to_dict(); rr.update(N=n,raw_row_id=f'N{n}:xy_blocks_raw:row{idx+2}',X_sigmaE_raw=r.get('X_sigmaE',np.nan),Z_sigmaE_raw=r.get('Z_sigmaE',np.nan))
            rr['source_truncation_policy']='KK_source_coefficients_restricted_to_Delta_le5_tail_norm2_le1e-6_actual_tail_not_saved' if str(rr['X_label']).startswith('kk_') else 'raw_source_eigenstate_in_saved_source_window'
            rr['source_tail_norm2_bound']=1e-6 if str(rr['X_label']).startswith('kk_') else np.nan
            if 'N' in r and int(r['N'])!=n: raise ValueError(f'Input N mismatch: {rr["raw_row_id"]}')
            if str(rr['insertion']) not in INSERTIONS: rr['status']='unsupported_insertion'; unmatched.append(rr); continue
            states=[]
            for prefix in ['X','Z']:
                key=(n,prefix,rr['sector'],rr['rank'] if prefix=='Z' else 0,rr[f'{prefix}_label'],rr[f'{prefix}_Delta'],rr[f'{prefix}_C2'])
                if key not in match_cache: match_cache[key]=match_state(cat,rr,prefix,n)
                states.append(match_cache[key])
            x,z=states
            for prefix,statev in [('X',x),('Z',z)]: rr.update({prefix+'_'+k:v for k,v in statev.items()})
            rr.update(normalize(rr,o3,cg))
            if tensor_sign_validated and rr.get('tensor_sign_status')=='tensor_odd_sign_unvalidated':
                rr['tensor_sign_status']='validated_SO5_crosssector_covariance'
            if rr['route']=='S':
                rr['singlet_operator_definition']='legacy_unprojected_Os_diagnostic' if legacy_singlet else 'S_even=(S+PH(S))/2'
                rr['me_unprojected']=rr.get('me',np.nan)
                for field in ['lambda_iso','lambda_3j']: rr[field+'_diagnostic']=rr.get(field,np.nan)
                rr['normalization_status_before_operator_gate']=rr['normalization_status']
                exact=all(v['status']=='matched' and v['match_method']=='explicit_label_same_sector' and v['parity_eigenstate_verified'] for v in (x,z))
                if not legacy_singlet and exact:
                    pref=.5*(1+x['P']*z['P']); rr['operator_projection_factor']=pref
                    rr['me']=pref*rr.get('me',np.nan)
                    for field in ['lambda_iso','lambda_3j']: rr[field]=pref*rr.get(field,np.nan)
                    rr['operator_projection_status']='explicit_PH_even_operator_projection'
                    if pref==0:
                        rr['projection_zero_proof']=json.dumps(dict(rule='explicit_PH_even_operator_projection',
                            operator='S_even=(S+PH(S))/2',PX=x['P'],PZ=z['P'],factor=0,
                            source='exact_same_sector_integer_KK_parities',raw_matrix_retained=True),ensure_ascii=False)
                elif not legacy_singlet:
                    for field in ['lambda_iso','lambda_3j']: rr[field]=np.nan
                    rr['normalization_status']='singlet_projection_parity_unresolved'
                    rr['operator_projection_status']='unknown_parity_unavailable'
            rr['identity_status']='matched' if x['status']==z['status']=='matched' else '|'.join([x['status'],z['status']])
            rr['parity_status']='not_checked_no_exact_integer_identity'
            if rr['identity_status']=='matched' and all(v['match_method']=='explicit_label_same_sector' and v['parity_eigenstate_verified'] for v in (x,z)):
                rr['parity_rule_product']=x['P']*({'phi':-1,'T':1,'S':1}[rr['route']])*z['P']
                rr['parity_residual_over_Z']=abs(rr.get('me',np.nan)/rr.get('normalization_Z',np.nan)) if finite(rr.get('normalization_Z')) and abs(rr['normalization_Z'])>1e-14 else np.nan
                rr['parity_unprojected_residual_over_Z']=abs(rr.get('me_unprojected',rr.get('me',np.nan))/rr.get('normalization_Z',np.nan)) if finite(rr.get('normalization_Z')) and abs(rr['normalization_Z'])>1e-14 else np.nan
                rr['parity_residual_bound']=1e-10
                if rr['parity_rule_product']==1: rr['parity_status']='selection_allowed'
                else: rr['parity_status']='forbidden_numeric_residual_pass' if rr['parity_residual_over_Z']<=rr['parity_residual_bound'] else 'parity_violation_requires_review'
            rr['status']='ok' if rr['identity_status']=='matched' and rr['normalization_status']=='ok' else rr['identity_status']+'|'+rr['normalization_status']
            if rr['parity_status']=='parity_violation_requires_review':
                for field in ['lambda_iso','lambda_3j']:
                    rr[field+'_diagnostic']=rr.get(field,np.nan); rr[field]=np.nan
                rr['status']=rr['identity_status']+'|parity_violation_requires_review'
            for prefix,l in [('X',0),('Z',int(rr['rank']))]:
                key=(n,rr['sector'],l,rr[f'{prefix}_C2'])
                if key not in coverage_cache: coverage_cache[key]=coverage_status(coverage[n],rr['sector'],l,rr[f'{prefix}_C2'])
                rr[prefix+'_coverage']=coverage_cache[key]
            raw.append(rr)
    cat=pd.concat(catalogs,ignore_index=True) if any(not c.empty for c in catalogs) else pd.DataFrame()
    allrows=pd.DataFrame(raw)
    print(f'Loaded {len(allrows)} raw matrix rows across {sum(v>0 for v in counts.values())} sizes',flush=True)
    if allrows.empty:
        write_csv(allrows,out/'per_N_rows.csv',['N','raw_row_id','status'])
        json_write(out/'summary.json',dict(status='no_raw_rows',file_status=file_status,evidence=evidence)); return
    refs={}
    if not cat.empty:
        for key,g in cat.groupby('operator_key'):
            refs[key]=float(g.sort_values('N').iloc[-1].Delta)
    identity_ok=allrows.identity_status=='matched'
    derived=[]
    for row in allrows[identity_ok].to_dict('records'):
        ident=channel_identity(row,refs)
        k,status=trace_lookup(cg,ident['A_rep'],ident['B_rep'],ident['C_rep'])
        ident['trace_K']=k; ident['trace_status']=status
        v=row.get('lambda_3j',np.nan)
        ident['lambda_trace']=v/k if finite(v) and finite(k) else np.nan
        # lambda_iso reported in raw route orientation above; canonical orientation is separate.
        ident['lambda_iso_canonical']=v/math.sqrt(cg['rep_dims'][ident['C_rep']]) if finite(v) else np.nan
        derived.append(ident)
    allrows=pd.concat([allrows,pd.DataFrame(derived,index=allrows[identity_ok].index)],axis=1)
    allrows['channel_scope']=np.where((allrows.get('X_name')=='identity')|(allrows.get('Z_name')=='identity'),
        'vacuum_normalization','nonvacuum_OPE_or_unresolved_identity')
    # Preserve unresolved raw identities as distinct channel hypotheses for missing accounting.
    allrows['channel_key']=allrows.get('channel_key',pd.Series(index=allrows.index,dtype=str))
    noid=allrows.channel_key.isna()
    allrows.loc[noid,'channel_key']=['unresolved:'+r.X_raw_state_id+';'+r.route+';'+r.Z_raw_state_id for r in allrows[noid].itertuples()]
    numeric=allrows.get('lambda_3j',pd.Series(np.nan,index=allrows.index))
    allrows['value_status']=np.where(numeric.notna(),np.where(numeric.abs()<1e-8,'numerical_near_zero','numerical_value'),'coefficient_unavailable')
    # Strict zero classifications can only be supplied by an explicit, reviewable proof manifest.
    proofs=dict(cg.get('symmetry_zero_proofs',{}))
    for r in allrows[identity_ok].itertuples():
        proof=bose_proof(cg,r.X_operator_key,r.route,r.Z_rep,int(r.rank))
        if proof: proofs[r.channel_key]=proof
    allrows['symmetry_proof']=allrows.channel_key.map(proofs).map(lambda v:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v)
    hasproof=allrows.symmetry_proof.notna() & (allrows.symmetry_proof.astype(str).str.len()>0)
    allrows.loc[allrows.parity_status=='forbidden_numeric_residual_pass','value_status']='parity_forbidden_numerical_residual'
    allrows.loc[hasproof,'value_status']='symmetry_forbidden_residual_with_proof'
    allrows['zero_gate_residual']=np.where(hasproof,allrows.get('lambda_3j',pd.Series(np.nan,index=allrows.index)).abs(),np.nan)
    allrows['zero_gate_bound']=np.where(hasproof,1e-8,np.nan)
    allrows['zero_gate_status']='not_applicable'
    allrows.loc[hasproof & (allrows.zero_gate_residual<=1e-8),'zero_gate_status']='zero_gate_pass'
    allrows.loc[hasproof & allrows.zero_gate_residual.isna(),'zero_gate_status']='no_normalized_residual_available'
    allrows.loc[hasproof & allrows.zero_gate_residual.isna(),'value_status']='symmetry_forbidden_proof_no_defined_coefficient'
    zero_failed=hasproof & (allrows.zero_gate_residual>1e-8)
    allrows.loc[zero_failed,'zero_gate_status']='symmetry_gate_failed'
    allrows.loc[zero_failed,'value_status']='symmetry_gate_failed'
    for field in ['lambda_iso','lambda_3j','lambda_trace','lambda_iso_canonical']:
        if field in allrows:
            allrows.loc[zero_failed,field+'_diagnostic']=allrows.loc[zero_failed,field]
            allrows.loc[zero_failed,field]=np.nan
    allrows.loc[zero_failed,'status']='matched|symmetry_gate_failed'
    projected_zero=(allrows.get('operator_projection_factor',pd.Series(np.nan,index=allrows.index))==0)
    if 'projection_zero_proof' in allrows:
        allrows.loc[projected_zero,'symmetry_proof']=allrows.loc[projected_zero,'projection_zero_proof']
        allrows.loc[projected_zero,'value_status']='explicit_parity_projected_operator_zero'
        allrows.loc[projected_zero,'zero_gate_status']='constructive_operator_projection'
    allrows['sector_priority']=allrows.sector.map(SECTOR_PRIORITY).fillna(99)
    accepted=allrows[allrows.status=='ok'].copy()
    if len(accepted):
        accepted['maximum_mixing']=accepted[['X_sigmaE','Z_sigmaE']].max(axis=1)
        # Prefer the historically defined SO4 sector; all alternatives survive in per_N_rows.
        accepted=accepted.sort_values(['N','channel_key','route','sector_priority','raw_row_id'])
    selected=accepted.drop_duplicates(['N','channel_key','route']) if len(accepted) else accepted
    allrows['selected_for_fit']=allrows.raw_row_id.isin(set(selected.raw_row_id))
    cross=[]
    for (n,ch,route),g in accepted.groupby(['N','channel_key','route']):
        vals=g.lambda_3j.abs(); cross.append(dict(N=n,channel_key=ch,route=route,n_sector_rows=len(g),
            sector_spread_abs=float(vals.max()-vals.min()),sector_spread_relative=float((vals.max()-vals.min())/max(vals.max(),1e-300))))
    routes=[]
    for (ch,route),g in selected.groupby(['channel_key','route']):
        if any(g.X_name=='identity') or any(g.Z_name=='identity'): continue
        r=g.iloc[0]; vals={int(a.N):float(a.lambda_3j) for a in g.itertuples()}
        result={k:r.get(k) for k in ['channel_key','channel','A','B','C','A_key','B_key','C_key','A_rep','B_rep','C_rep']}
        result.update(route=route,spin=int(r['rank']),nN=len(vals),Ns=';'.join(map(str,sorted(vals))),
            max_mixing=float(g.maximum_mixing.max()),raw_rows=';'.join(g.raw_row_id),
            state_status='candidate_identity_only',tracking_status='energy_rank_hypothesis',
            sign_convention='diagonal_signed' if g.signed.all() else 'magnitude_phase_not_fixed',
            max_match_gap=float(g[['X_match_gap','Z_match_gap']].max().max()),
            coverage_status=';'.join(sorted(set(g.X_coverage)|set(g.Z_coverage))))
        result['source_truncation_policy']=';'.join(sorted(set(g.source_truncation_policy)))
        deltas=g.set_index('N').Z_Delta.sort_index(); result['Delta_jump']=float(deltas.diff().abs().max())
        result['state_flags']=';'.join(flag for condition,flag in [
            (result['max_mixing']>0.05,'high_mixing'),(result['Delta_jump']>0.35,'dimension_jump'),
            (g.X_match_method.str.contains('cross_sector').any() or g.Z_match_method.str.contains('cross_sector').any(),'cross_sector_identity_inferred'),
            ((g.sector=='half').any(),'half_raw_to_KK_identity_inferred'),
            ((g.tensor_sign_status=='tensor_odd_sign_unvalidated').any(),'tensor_odd_sign_unvalidated'),
            ((g.parity_status=='parity_violation_requires_review').any(),'parity_violation_requires_review')] if condition)
        result.update(extrapolate(vals)); result.update({f'lambda_3j_N{n}':vals.get(n,np.nan) for n in EXPECTED_NS})
        value=result['lambda_3j_inf']; err=result['err_main']
        rel=abs(err/value) if finite(err) and finite(value) and abs(value)>1e-14 else np.nan
        result['relative_err_main']=rel
        negative_magnitude=result['sign_convention']=='magnitude_phase_not_fixed' and finite(value) and value<0
        result['extrapolation_flags']='negative_intercept_of_magnitude_fit' if negative_magnitude else ''
        if negative_magnitude: result['state_flags']=';'.join(filter(None,[result['state_flags'],'negative_magnitude_extrapolation']))
        result['extrapolation_status']='review_required' if result['extrapolation_flags'] else 'fit_available' if finite(value) else 'insufficient_main_sizes'
        result['quality_error_only']=('A' if rel<0.05 else 'B' if rel<0.15 else 'C' if rel<0.4 else 'D') if finite(rel) else 'unavailable'
        result['physical_reliability']='state_review_required' if result['state_flags'] else 'candidate_not_certified_primary'
        if result['extrapolation_flags']: result['physical_reliability']='not_a_physical_signed_OPE_intercept'
        result['parity_statuses']=';'.join(sorted(set(g.parity_status)))
        result['value_status']='numerical_near_zero' if max(map(abs,vals.values()))<1e-8 else 'numerical_value'
        if ch in proofs:
            result['value_status']='symmetry_forbidden_residual_with_proof'
            result['physical_reliability']='selection_forbidden_numerical_residual_only'
        if route=='S':
            result['singlet_operator_definition']='legacy_unprojected_Os_diagnostic' if legacy_singlet else 'S_even=(S+PH(S))/2'
            if 'operator_projection_factor' in g and (g.operator_projection_factor==0).all():
                result['value_status']='explicit_parity_projected_operator_zero'
                result['physical_reliability']='zero_of_explicit_parity_projected_insertion_with_constructive_proof'
        elif (g.parity_status=='forbidden_numeric_residual_pass').all():
            result['value_status']='parity_forbidden_numerical_residual'
            result['physical_reliability']='selection_forbidden_numerical_residual_only'
        result['lambda_iso_inf']=value/math.sqrt(cg['rep_dims'][r.C_rep]) if finite(value) else np.nan
        k,ts=trace_lookup(cg,r.A_rep,r.B_rep,r.C_rep); result['trace_K']=k; result['trace_status']=ts
        result['lambda_trace_inf']=value/k if finite(value) and finite(k) else np.nan
        for convention in ['3j','iso','trace']:
            result[f'physical_lambda_{convention}_inf']=result.get(f'lambda_{convention}_inf',np.nan) if not negative_magnitude else np.nan
        if negative_magnitude: result['physical_reliability']='not_a_physical_signed_OPE_intercept'
        if 'lambda_3j_tensor_plus' in g and g.lambda_3j_tensor_plus.notna().any():
            altvals={int(a.N):float(a.lambda_3j_tensor_plus) for a in g.itertuples() if finite(a.lambda_3j_tensor_plus)}
            altfit=extrapolate(altvals)
            result['tensor_plus_lambda_3j_inf']=altfit['lambda_3j_inf']
            result['tensor_pairing_sign_sensitivity']=abs(altfit['lambda_3j_inf']-value) if finite(altfit['lambda_3j_inf']) and finite(value) else np.nan
            result['tensor_sign_sensitivity_Ns']=altfit['fit_Ns']
        routes.append(result)
    routes=pd.DataFrame(routes); final=[]
    if len(routes):
        routes['preference']=routes.route.map(PREFERENCE)
        routes=routes.sort_values(['channel_key','preference'])
        for ch,g in routes.groupby('channel_key',sort=True):
            r=g.iloc[0].to_dict(); alts=[]
            for alt in g.iloc[1:].to_dict('records'):
                mainvals={n:r.get(f'lambda_3j_N{n}',np.nan) for n in range(6,12)}
                altvals={n:alt.get(f'lambda_3j_N{n}',np.nan) for n in range(6,12)}
                common=[n for n in range(6,12) if finite(mainvals[n]) and finite(altvals[n])]
                comparable=len(common)>=4
                main_common=ols(common,[mainvals[n] for n in common])['value']
                alt_common=ols(common,[altvals[n] for n in common])['value']
                diff=abs(abs(main_common)-abs(alt_common)) if comparable else np.nan
                alts.append(dict(route=alt['route'],lambda_3j_inf=alt['lambda_3j_inf'],fit_Ns=alt['fit_Ns'],common_Ns=common,
                    main_common_intercept=main_common,alternative_common_intercept=alt_common,comparable=comparable,difference=diff))
            diffs=[a['difference'] for a in alts if finite(a['difference'])]
            r['route_diff']=max(diffs) if diffs else np.nan
            r['route_comparison_status']='compared_on_common_main_sizes' if diffs else 'insufficient_common_main_sizes' if alts else 'no_alternative_route'
            r['err_with_route']=math.hypot(r['err_main'],r['route_diff']) if finite(r['err_main']) and finite(r['route_diff']) else np.nan
            r['alternative_routes']=json.dumps(clean_json(alts),ensure_ascii=False)
            r['route_common_Ns']=json.dumps({a['route']:a['common_Ns'] for a in alts},ensure_ascii=False)
            r['available_routes']=';'.join(g.route)
            r['quality']=r['quality_error_only'] if not r['state_flags'] else r['quality_error_only']+'_state_review'
            if r['value_status']=='symmetry_forbidden_residual_with_proof': r['quality']='selection_residual'
            if r['value_status']=='parity_forbidden_numerical_residual': r['quality']='selection_residual'
            if r['value_status']=='explicit_parity_projected_operator_zero': r['quality']='proved_projected_zero'
            if r['extrapolation_flags']: r['quality']='unphysical_extrapolation'
            final.append(r)
    final=pd.DataFrame(final)
    if len(routes):
        enriched=[]
        for record in routes.to_dict('records'):
            record.update(route_comparisons(record,routes[routes.channel_key==record['channel_key']]))
            record.update(scaled_normalizations(record,cg)); enriched.append(record)
        routes=pd.DataFrame(enriched)
    if len(final):
        enriched=[]
        for record in final.to_dict('records'):
            record.update(scaled_normalizations(record,cg)); enriched.append(record)
        final=pd.DataFrame(enriched)
    missing=[]
    # Observed channel union is finite; unresolved labels are deliberately not merged across N.
    for (ch,route),g in allrows.groupby(['channel_key','route']):
        if (g.channel_scope=='vacuum_normalization').any(): continue
        observed=set(map(int,g.N)); available=set(map(int,g.loc[g.status=='ok','N']))
        # Unresolved raw IDs are not cross-N operator trajectories. Record their
        # present-size failure without inventing six other missing counterparts.
        unresolved=ch.startswith('unresolved:')
        statuses=set(g.cg_status.dropna())
        product_statuses={cg.get('tensor_products',{}).get(key.rsplit('|',1)[0],{}).get('status') for key in g.cg_key.dropna()}
        if product_statuses=={'representation_forbidden'}: continue
        if not unresolved and 'CG_representation_forbidden' in statuses and statuses<={'CG_representation_forbidden','CG_sector_component_absent_or_nonunique'}: continue
        if not unresolved and ch in proofs:
            for n in sorted(set(g.loc[g.zero_gate_status=='symmetry_gate_failed','N'].astype(int))):
                missing.append(dict(channel_key=ch,route=route,N=n,reason='symmetry_gate_failed',
                    observed_sizes=';'.join(map(str,sorted(observed))),usable_sizes=';'.join(map(str,sorted(available))),
                    scope='measured_symmetry_residual_gate',coverage_file_status=file_status[n]['kk_channel_coverage.csv']))
            continue
        for n in (sorted(observed) if unresolved else EXPECTED_NS):
            if n in available: continue
            q=g[g.N==n]
            if file_status[n]['xy_blocks_raw.csv']=='missing': reason='missing_matrix_file'
            elif len(q): reason=';'.join(sorted(set(q.status)))
            else: reason='observed_union_channel_not_extracted_at_size'
            missing.append(dict(channel_key=ch,route=route,N=n,reason=reason,
                observed_sizes=';'.join(map(str,sorted(observed))),usable_sizes=';'.join(map(str,sorted(available))),
                scope='unresolved_measurement_not_cross_N_trackable' if unresolved else 'observed_finite_channel_union_with_core_insertion',
                coverage_file_status=file_status[n]['kk_channel_coverage.csv']))
    # Unsupported representation and ambiguous rows must remain explicit audit records.
    print(f'Built {len(routes)} route channels; enumerating finite catalogue coverage',flush=True)
    expected=enumerate_expected(cat,allrows,cg,refs,file_status) if len(cat) else pd.DataFrame()
    existing={(m['channel_key'],m['route'],m['N']) for m in missing}
    for r in expected.itertuples():
        if r.status in ('missing','unsupported','measured_unusable') and (r.channel_key,r.route,r.N) not in existing:
            missing.append(dict(channel_key=r.channel_key,route=r.route,N=r.N,reason=r.reason,
                scope='catalogue_enumerated_finite_source_target_window',observed_sizes='',usable_sizes='',
                coverage_file_status=file_status[r.N]['kk_channel_coverage.csv']))
    expected_lookup={(int(r.N),r.channel_key,r.route):r for r in expected.itertuples()}
    for entry in missing:
        exp=expected_lookup.get((int(entry['N']),entry['channel_key'],entry['route']))
        entry['per_size_expected_scope_status']='enumerated_in_fixed_window' if exp is not None else (
            'outside_saved_catalogue_or_source_target_windows' if entry['scope']=='observed_finite_channel_union_with_core_insertion'
            else 'identity_or_scope_unresolved')
        if entry['reason']=='observed_union_channel_not_extracted_at_size':
            entry['reason']=exp.reason if exp is not None and exp.reason else (
                'outside_saved_catalogue_or_source_target_windows' if exp is None else 'eligible_component_matrix_not_extracted')
    missing=pd.DataFrame(missing)
    availability={(int(n),ch):';'.join(sorted(set(g.route),key=PREFERENCE.get))
        for (n,ch),g in allrows[allrows.status=='ok'].groupby(['N','channel_key'])}
    for table in [expected,missing]:
        if table.empty: continue
        table['available_routes']=[availability.get((int(r.N),r.channel_key),'') for r in table.itertuples()]
        table['channel_available_any_route']=table.available_routes.str.len()>0
        table['gap_level']=np.where(table.channel_available_any_route,'route_only','coefficient_missing_or_unresolved')
        if 'status' in table:
            table.loc[table.status=='selection_forbidden','gap_level']='selection_forbidden'
            table.loc[table.status=='measured_usable','gap_level']='coefficient_available'
    write_csv(allrows.drop(columns=['sector_priority']),out/'per_N_rows.csv')
    write_csv(selected,out/'per_N_selected.csv')
    write_csv(routes.drop(columns=['preference'],errors='ignore'),out/'routes.csv',['channel_key','route','fit_status'])
    write_csv(final.drop(columns=['preference'],errors='ignore'),out/'final.csv',['channel_key','route','fit_status'])
    write_csv(missing,out/'missing_channels.csv',['channel_key','route','N','reason'])
    write_csv(cat,out/'operator_catalog.csv',['N','kk_row_id','operator_key','name'])
    write_csv(pd.DataFrame(cross),out/'sector_consistency.csv',['N','channel_key','route','sector_spread_abs'])
    reverse=[]; rankzero=allrows[allrows['rank']==0]
    lookup={(int(r.N),r.sector,r.insertion,r.X_label,r.Z_label):r for r in rankzero.itertuples()}
    for key,r in lookup.items():
        n,sector,insertion,x,z=key
        if x>=z: continue
        rev=lookup.get((n,sector,insertion,z,x))
        if rev is None: continue
        m1=abs(r.me_1-rev.me_1); m2=abs(r.me_2-rev.me_2)
        mixing=max(r.X_sigmaE_raw,r.Z_sigmaE_raw,rev.X_sigmaE_raw,rev.Z_sigmaE_raw)
        reverse.append(dict(N=n,sector=sector,insertion=insertion,X_label=x,Z_label=z,
            forward_raw_row_id=r.raw_row_id,reverse_raw_row_id=rev.raw_row_id,
            me1_absolute_difference=m1,me2_absolute_difference=m2,max_mixing=mixing,
            state_group='pure_sigmaE_lt1e-8' if mixing<1e-8 else 'mixed_source_tail_truncation_diagnostic',
            source_truncation_policy=r.source_truncation_policy))
    write_csv(pd.DataFrame(reverse),out/'reverse_consistency.csv',['N','sector','insertion','X_label','Z_label','me1_absolute_difference'])
    write_csv(pd.DataFrame(unmatched),out/'unsupported_insertions.csv',['N','raw_row_id','status'])
    write_csv(expected,out/'expected_channels.csv',['N','channel_key','route','status','reason'])
    write_csv(allrows[allrows.status!='ok'],out/'unresolved_measurements.csv',['N','raw_row_id','status'])
    json_write(out/'summary.json',dict(status='completed_with_explicit_scope_limits',raw_counts=counts,
        raw_rows=len(allrows),usable_raw_rows=int((allrows.status=='ok').sum()),selected_per_N=len(selected),
        route_channels=len(routes),final_channels=len(final),missing_records=len(missing),expected_channel_sizes=len(expected),
        physical_triples_with_any_usable_size=len(set(routes.channel_key)) if len(routes) else 0,
        physical_triples_with_main_fit=int(final.lambda_3j_inf.notna().sum()) if len(final) else 0,
        physical_triples_with_usable_main_intercept=int(final.physical_lambda_3j_inf.notna().sum()) if len(final) else 0,
        missing_physical_channel_sizes=len(missing[~missing.channel_available_any_route].drop_duplicates(['N','channel_key'])) if len(missing) else 0,
        missing_route_only_channel_sizes=len(missing[missing.channel_available_any_route].drop_duplicates(['N','channel_key'])) if len(missing) else 0,
        status_counts=dict(Counter(allrows.status)),file_status=file_status,evidence=evidence,
        cg_evidence=dict(path=str(cgpath.resolve()) if cgpath else None,sha256=hashlib.sha256(cgpath.read_bytes()).hexdigest() if cgpath and cgpath.exists() else None),
        parity_audit_evidence=dict(path=str(cgpath.parent/'parity_rule_audit.json') if cgpath else None,
            sha256=hashlib.sha256((cgpath.parent/'parity_rule_audit.json').read_bytes()).hexdigest() if cgpath and (cgpath.parent/'parity_rule_audit.json').exists() else None,
            rule='P_X P_insertion P_Z=+1, no orbital factor; exact integer KK identities only; residual threshold 1e-10; S explicitly PH-even projected unless --legacy-singlet'),
        singlet_operator_definition='legacy_unprojected_Os_diagnostic' if legacy_singlet else 'S_even=(S+PH(S))/2; exact saved parity projection factor (1+PX*PZ)/2; rank0 normalization unchanged',
        error_normalization='lambda_3j; explicitly prefixed lambda_iso_* and lambda_trace_* errors are scaled into the stated coefficient convention; unavailable trace factors remain blank',
        tensor_sign_evidence=dict(path=str(tensor_audit_path),validated=tensor_sign_validated,
            sha256=hashlib.sha256(tensor_audit_path.read_bytes()).hexdigest() if tensor_audit_path and tensor_audit_path.exists() else None,
            checked_groups=len(tensor_audit),criterion='all legacy-minus cross-sector spreads <1e-10 and at least one alternate-plus spread >0.01'),
        operator_proof_evidence=[dict(path=str(p.resolve()),sha256=hashlib.sha256(p.read_bytes()).hexdigest())
            for p in sorted(cgpath.parent.glob('*ph*check.json'))] if cgpath else [],
        finite_scope=dict(source_scalar_Delta_max=5,target_Delta_max=6.6,spin_max=4,representations=REP_C2,
            required_inserted_core=['phi','S','T'],missing_basis='observed union plus per-size catalogue within fixed windows and externally reviewed CG tensor products'),
        excluded_scope=['arbitrary representations','all-energy OPE','three noncore operators','multiple spinning external legs',
            'primary/descendant certification','wavefunction-based cross-N identity','uncomputed tensor multiplicities'],
        conventions=dict(lambda_3j='lambda_iso_raw_route*sqrt(dim(raw target Z))',
            lambda_iso_canonical='lambda_3j/sqrt(dim(canonical C))',lambda_trace='lambda_3j/externally_validated_trace_K_only',
            fit='unweighted a+b/N, main available sizes within N6..11, minimum 4; no fallback',
            error='sqrt(SE^2+max(abs(linear_N5_10-main),abs(linear_N7_11-main))^2); quadratic separate',
            route='phi then T then S; alternatives retained; route difference compares magnitude of two refits on their common actual N6..11 sizes, at least 4',
            quality='relative err_main only, suffixed state_review for state flags; never primary certification',
            zeros='numeric threshold gives numerical_near_zero; exact requires explicit supplied symmetry proof')))
    print(f'Wrote {len(final)} final channels and {len(missing)} missing records to {out}',flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,required=True); parser.add_argument('--cg',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--legacy-singlet',action='store_true',help='Diagnostic reproduction with the unprojected legacy singlet insertion')
    args=parser.parse_args(); run(args.inputs,args.cg,args.out,args.legacy_singlet)

if __name__=='__main__': main()
