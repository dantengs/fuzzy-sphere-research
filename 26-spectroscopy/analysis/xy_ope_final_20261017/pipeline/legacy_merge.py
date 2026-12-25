"""Add historical phase-1 OPE evidence without changing the vetted new protocol.

Usage: python legacy_merge.py --root /absolute/xy_ope_final_20261017
Original phase-1 trace coefficients are preserved. The current parity catalogue
anchors channel names at N11; discrepant historical per-N state identities stay
explicit hypotheses and cannot yield a physical extrapolated coefficient.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import numpy as np
import pandas as pd
from merge_analyze import (DIM,PREFERENCE,EXPECTED_NS,finite,clean_json,json_write,
    channel_identity,trace_lookup,extrapolate,route_comparisons,scaled_normalizations,write_csv)

PROFILE='legacy_full_saved_L0_window'
NEW_PROFILE='new_source_Delta_le5_target_Delta_le6p6_tail_norm2_le1e-6'

def write_csv(frame,path):
    # Historical source coefficients also retain their exact decimal literal.
    # Seventeen digits avoid unnecessarily truncating these archived diagnostics.
    frame.to_csv(path,index=False,float_format='%.17g')

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()

def old_id(rep,l,mode): return f'{rep}_l{int(l)}#{int(mode)}'

def parse_id(label):
    match=re.fullmatch(r'(.+)_l(\d+)#(\d+)',str(label))
    if not match: raise ValueError(f'Invalid legacy state ID {label!r}')
    return match[1],int(match[2]),int(match[3])

def route_name(ins): return 'T' if ins=='T14' else 'phi' if str(ins).startswith('phi') else str(ins)

def archive(source,dest):
    if dest.exists():
        if sha(source)!=sha(dest): raise ValueError(f'Existing archive differs: {dest}')
    else: shutil.copyfile(source,dest)
    return dict(original_path=str(source.resolve()),archived_path=str(dest.resolve()),sha256=sha(dest),bytes=dest.stat().st_size)

def lookup_catalog(cat,n,label,delta,tol):
    rep,l,mode=parse_id(label)
    q=cat[(cat.N==n)&(cat.sector=='s0_s0')&(cat.rep.astype(str)==rep)&(cat.L==l)&(cat.source_mode==mode)]
    base=dict(legacy_state_id=label,legacy_Delta=delta,match_tolerance=tol)
    alt=cat[(cat.N==n)&(cat.sector=='s0_s0')&(cat.rep.astype(str)==rep)&(cat.L==l)]
    if finite(delta): alt=alt[(alt.Delta-float(delta)).abs()<tol]
    else: alt=alt.iloc[:0]
    base['energy_alternative_candidate_ids']=';'.join(alt.kk_row_id.astype(str))
    if len(q)!=1: return dict(base,status='historical_same_mode_missing_or_nonunique',same_mode_candidate_ids=';'.join(q.kk_row_id.astype(str)))
    r=q.iloc[0]; gap=abs(float(r.Delta)-float(delta)) if finite(delta) else np.nan
    verified=finite(r.get('P_expectation')) and abs(float(r.P_expectation)-int(r.P))<1e-6
    return dict(base,status='same_mode_Delta_match' if finite(gap) and gap<=tol else 'historical_same_mode_Delta_discrepancy',
        same_mode_candidate_ids=r.kk_row_id,current_Delta=float(r.Delta),Delta_gap=gap,
        candidate_operator_key=r.operator_key,candidate_name=r['name'],candidate_P=int(r.P),parity_eigenstate_verified=verified)

def run(root,old_dir=None,tol=1e-7):
    old_dir=old_dir or root.parent/'xy_ope_20261016'
    archives=root/'legacy_inputs'; archives.mkdir(exist_ok=True)
    output=root/'combined_tables'; output.mkdir(exist_ok=True)
    rawname='xy_ope_raw_N5-11.csv'; extname='xy_ope_extrap_N5-11.csv'
    evidence=[archive(old_dir/f,archives/f) for f in [rawname,extname]]
    raw=pd.read_csv(archives/rawname); old=pd.read_csv(archives/extname)
    raw['source_lambda_trace_literal']=pd.read_csv(archives/rawname,dtype=str)['lambda']
    raw['legacy_raw_row_id']=[f'{rawname}:row{i+2}' for i in range(len(raw))]
    raw['source_file_sha256']=sha(archives/rawname); raw['source_profile']=PROFILE
    raw['source_file']=str((archives/rawname).resolve())
    raw['X']=raw.apply(lambda r:old_id(str(r.X_rep),r.X_l,r.X_mode),axis=1)
    raw['Y']=raw.apply(lambda r:old_id(str(r.Y_rep),r.Y_l,r.Y_mode),axis=1)
    old['legacy_route_id']=[f'{extname}:row{i+2}' for i in range(len(old))]
    old['legacy_extrap_file_sha256']=sha(archives/extname)
    oldkeys={(r.insertion,r.X,r.Y):r for r in old.itertuples()}
    selected=raw[[tuple(x) in oldkeys for x in raw[['insertion','X','Y']].itertuples(index=False,name=None)]].copy()
    cachepath=archives/'N10_cached_rows.csv'
    cached=pd.DataFrame()
    if cachepath.exists():
        cached=pd.read_csv(cachepath)
        cached['source_lambda_trace_literal']=pd.read_csv(cachepath,dtype=str)['lambda']
        cached['legacy_raw_row_id']=[f'N10_cached_rows.csv:row{i+2}' for i in range(len(cached))]
        cached['source_file_sha256']=sha(cachepath); cached['source_file']=str(cachepath.resolve())
        cached['X']=cached.apply(lambda r:old_id(str(r.X_rep),r.X_l,r.X_mode),axis=1)
        cached['Y']=cached.apply(lambda r:old_id(str(r.Y_rep),r.Y_l,r.Y_mode),axis=1)
        for r in cached.itertuples():
            if (r.insertion,r.X,r.Y) not in oldkeys: raise ValueError(f'Cached row is outside the original 197 routes: {r.legacy_raw_row_id}')
            if ((selected.N==r.N)&(selected.insertion==r.insertion)&(selected.X==r.X)&(selected.Y==r.Y)).any():
                raise ValueError(f'Cached row would replace an existing historical measurement: {r.legacy_raw_row_id}')
        evidence.append(dict(archived_path=str(cachepath.resolve()),sha256=sha(cachepath),bytes=cachepath.stat().st_size))
        selected=pd.concat([selected,cached],ignore_index=True)
    cat=pd.read_csv(root/'tables'/'operator_catalog.csv')
    cgpath=root/'review_norm'/'cg_factors.json'; cg=json.loads(cgpath.read_text(encoding='utf-8'))
    new=pd.read_csv(root/'tables'/'final.csv'); newroutes=pd.read_csv(root/'tables'/'routes.csv'); newrows=pd.read_csv(root/'tables'/'per_N_selected.csv')
    original_new_hashes={p.name:sha(p) for p in (root/'tables').glob('*') if p.is_file()}
    refs={str(k):float(g.sort_values(['N','sector']).iloc[-1].Delta) for k,g in cat.groupby('operator_key')}
    c11=cat[(cat.N==11)&(cat.sector=='s0_s0')]
    refs.update(dict(zip(c11.operator_key,c11.Delta)))
    reference={}; route_map=[]
    for r in old.itertuples():
        xx=lookup_catalog(cat,11,r.X,r.X_Delta,tol); zz=lookup_catalog(cat,11,r.Y,r.Y_Delta,tol)
        if xx['status']!='same_mode_Delta_match' or zz['status']!='same_mode_Delta_match':
            raise ValueError(f'N11 historical channel reference is not verified: {r.legacy_route_id}')
        route=route_name(r.insertion); xr,_,_=parse_id(r.X); zr,l,_=parse_id(r.Y)
        fields=dict(X_operator_key=xx['candidate_operator_key'],Z_operator_key=zz['candidate_operator_key'],
                    X_name=xx['candidate_name'],Z_name=zz['candidate_name'],X_rep=xr,Z_rep=zr,
                    route=route,insertion_rep={'phi':'5','T':'14','S':'1'}[route],rank=l)
        ident=channel_identity(fields,refs); k,status=trace_lookup(cg,ident['A_rep'],ident['B_rep'],ident['C_rep'])
        if status!='supported': raise ValueError(f'Undefined legacy trace conversion: {r.legacy_route_id}')
        info=dict(**ident,route=route,spin=l,trace_K=k,trace_status=status,
            legacy_route_id=r.legacy_route_id,legacy_insertion=r.insertion,legacy_X=r.X,legacy_Y=r.Y,
            legacy_extrap_file_sha256=r.legacy_extrap_file_sha256,
            historical_reported_trace_inf=r.lin_N6_11,historical_reported_trace_err_including_quadratic=r.err,
            X_reference_kk_row_id=xx['same_mode_candidate_ids'],Z_reference_kk_row_id=zz['same_mode_candidate_ids'],
            X_reference_operator_key=xx['candidate_operator_key'],Z_reference_operator_key=zz['candidate_operator_key'])
        reference[(r.insertion,r.X,r.Y)]=info
        route_map.append(dict(info,present_in_new_default=ident['channel_key'] in set(new.channel_key)))
    rows=[]
    for r in selected.to_dict('records'):
        ref=reference[(r['insertion'],r['X'],r['Y'])]
        x=lookup_catalog(cat,int(r['N']),r['X'],r['X_Delta'],tol)
        z=lookup_catalog(cat,int(r['N']),r['Y'],r['Y_Delta'],tol)
        trace=float(r['lambda']); value=trace*ref['trace_K']; iso=value/math.sqrt(cg['rep_dims'][ref['C_rep']])
        row=dict(r,**ref,N=int(r['N']),lambda_trace=trace,lambda_3j=value,lambda_iso=iso,
            lambda_trace_original=trace,normalization_orientation='canonical_A_B_to_C',
            coefficient_origin='original_legacy_raw' if r['source_profile']==PROFILE else 'explicit_cached_N10_extension',
            operator_definition='S_even_rank0_equals_legacy_S_at_fixed_half_filling' if ref['route']=='S' else ref['route'],
            identity_status='same_N_mode_Delta_verified' if x['status']==z['status']=='same_mode_Delta_match' and
                x.get('candidate_operator_key')==ref['X_reference_operator_key'] and z.get('candidate_operator_key')==ref['Z_reference_operator_key'] else 'historical_track_identity_uncertain',
            cross_N_tracking='legacy_mode_track_anchored_to_exact_N11_catalogue_no_wavefunction_certificate',
            value_status='numerical_near_zero' if abs(value)<1e-8 else 'numerical_value',
            source_window_policy='legacy_scalar_L0_saved_window_Delta_le6p5; spinning_source_saved_edge_tail_norm2_le1e-3',
            sign_convention='diagonal_signed' if str(r['sign_convention']).startswith('signed') else 'magnitude_phase_not_fixed')
        for prefix,m in [('X',x),('Z',z)]: row.update({prefix+'_'+key:val for key,val in m.items()})
        row['same_N_parity_status']='unknown_no_parity_inference_from_N11'
        if row['identity_status']=='same_N_mode_Delta_verified' and x.get('parity_eigenstate_verified') and z.get('parity_eigenstate_verified'):
            product=x['candidate_P']*z['candidate_P']*({'phi':-1,'T':1,'S':1}[ref['route']])
            row['same_N_parity_product']=product
            residual=abs(float(r['matrix_element'])/float(r['normalization']))
            row['same_N_parity_residual_over_Z']=residual
            row['same_N_parity_status']='selection_allowed' if product==1 else 'forbidden_numeric_residual_pass' if residual<=1e-10 else 'parity_violation_requires_review'
        rows.append(row)
    per=pd.DataFrame(rows)
    if per.duplicated(['legacy_route_id','N']).any(): raise ValueError('Duplicate legacy per-size measurements')
    routes=[]
    for legacy_id,g in per.groupby('legacy_route_id',sort=False):
        r=g.iloc[0]; values=dict(zip(g.N.astype(int),g.lambda_3j)); original=g[g.source_profile==PROFILE]
        original_fit=extrapolate(dict(zip(original.N.astype(int),original.lambda_3j)))
        record={k:r[k] for k in reference[(r.legacy_insertion,r.legacy_X,r.legacy_Y)]}
        record.update(extrapolate(values)); record.update({f'lambda_3j_N{n}':values.get(n,np.nan) for n in EXPECTED_NS})
        record.update(nN=len(values),Ns=';'.join(map(str,sorted(values))),
            source_profile=PROFILE if (g.source_profile==PROFILE).all() else PROFILE+'_with_explicit_N10_cached_extension',
            fit_input_profiles=';'.join(sorted(set(g.source_profile))),
            original_only_lambda_3j_inf=original_fit['lambda_3j_inf'],original_only_err_main=original_fit['err_main'],
            original_only_fit_Ns=original_fit['fit_Ns'],
            point_source_profiles=json.dumps(dict(zip(g.N.astype(str),g.source_profile)),ensure_ascii=False),
            raw_rows=';'.join(g.legacy_raw_row_id),source_file_sha256=';'.join(sorted(set(g.source_file_sha256))),
            max_mixing=float(g[['X_sigmaE','Y_sigmaE']].max().max()),
            max_identity_Delta_gap=float(g[['X_Delta_gap','Z_Delta_gap']].max().max()),
            identity_uncertain_sizes=';'.join(map(str,sorted(g.loc[g.identity_status!='same_N_mode_Delta_verified','N'].astype(int)))),
            sign_convention='diagonal_signed' if (g.sign_convention=='diagonal_signed').all() else 'magnitude_phase_not_fixed',
            state_status='candidate_identity_only',tracking_status='legacy_N11_anchored_historical_mode_track',
            operator_definition=r.operator_definition,
            value_status='numerical_near_zero' if g.lambda_3j.abs().max()<1e-8 else 'numerical_value')
        flags=['legacy_tracking_hypothesis','different_source_window_protocol']
        uncertain=(g.identity_status!='same_N_mode_Delta_verified').any()
        if uncertain: flags.append('legacy_same_N_identity_uncertain')
        if record['max_mixing']>.05: flags.append('high_mixing')
        if (g.source_profile!=PROFILE).any(): flags.append('explicit_N10_cached_extension_profile')
        parity_bad=(g.same_N_parity_status=='parity_violation_requires_review').any()
        if parity_bad: flags.append('same_N_parity_violation_requires_review')
        value=record['lambda_3j_inf']; err=record['err_main']
        neg=record['sign_convention']=='magnitude_phase_not_fixed' and finite(value) and value<0
        if neg: flags.append('negative_magnitude_extrapolation')
        record['state_flags']=';'.join(flags)
        record['physical_reliability']='legacy_candidate_not_certified_primary'
        if uncertain: record['physical_reliability']='legacy_identity_uncertain_formal_fit_only'
        if parity_bad: record['physical_reliability']='same_N_parity_violation_formal_fit_only'
        if neg: record['physical_reliability']='not_a_physical_signed_OPE_intercept'
        rel=abs(err/value) if finite(err) and finite(value) and abs(value)>1e-14 else np.nan
        record['relative_err_main']=rel
        record['quality_error_only']=('A' if rel<.05 else 'B' if rel<.15 else 'C' if rel<.4 else 'D') if finite(rel) else 'unavailable'
        record['quality']=record['quality_error_only']+'_state_review'
        if neg: record['quality']='unphysical_extrapolation'
        record['extrapolation_flags']='negative_intercept_of_magnitude_fit' if neg else ''
        record['extrapolation_status']='review_required' if neg else 'fit_available' if finite(value) else 'insufficient_main_sizes'
        record['lambda_iso_inf']=value/math.sqrt(cg['rep_dims'][record['C_rep']]) if finite(value) else np.nan
        record['lambda_trace_inf']=value/record['trace_K'] if finite(value) else np.nan
        for conv in ['3j','iso','trace']:
            record[f'physical_lambda_{conv}_inf']=record[f'lambda_{conv}_inf'] if not (uncertain or parity_bad or neg) else np.nan
        routes.append(record)
    routes=pd.DataFrame(routes)
    enriched=[]
    for record in routes.to_dict('records'):
        record.update(route_comparisons(record,routes[routes.channel_key==record['channel_key']]))
        record.update(scaled_normalizations(record,cg)); enriched.append(record)
    routes=pd.DataFrame(enriched)
    pref=routes.route.map(PREFERENCE)
    legacy_default=routes.assign(_pref=pref).sort_values(['channel_key','_pref','legacy_route_id']).drop_duplicates('channel_key').drop(columns='_pref')
    new_keys=set(new.channel_key)
    addition=legacy_default[~legacy_default.channel_key.isin(new_keys)].copy()
    addition['combined_origin']='legacy_supplement_only'; addition['append_reason']='physical_channel_absent_from_new_default_scope'
    newcopy=new.copy(); newcopy['source_profile']=NEW_PROFILE; newcopy['combined_origin']='vetted_new_default'
    newcopy['append_reason']=''
    master=pd.concat([newcopy,addition],ignore_index=True)
    if master.channel_key.duplicated().any(): raise ValueError('Combined master duplicates physical channel keys')
    lookup={(int(n),ch):g for (n,ch),g in per.groupby(['N','channel_key'])}
    oldlookup={ch:g for ch,g in per.groupby('channel_key')}
    missing=pd.read_csv(root/'tables'/'missing_channels.csv',low_memory=False)
    known=[]; anyprotocol=[]; matchflag=[]; legacyroutes=[]
    for row in missing.itertuples():
        g=lookup.get((int(row.N),row.channel_key))
        vals=[] if g is None else [dict(route=r.route,lambda_3j=r.lambda_3j,lambda_trace=r.lambda_trace,
            source_profile=r.source_profile,identity_status=r.identity_status,raw_row_id=r.legacy_raw_row_id) for r in g.itertuples()]
        known.append(json.dumps(clean_json(vals),ensure_ascii=False)); anyprotocol.append(bool(row.channel_available_any_route) or bool(vals))
        matchflag.append('no_matching_legacy_channel' if not vals else 'legacy_value_known_same_N_verified' if all(v['identity_status']=='same_N_mode_Delta_verified' for v in vals) else 'legacy_value_known_identity_uncertain')
        legacyroutes.append(';'.join(sorted({v['route'] for v in vals},key=PREFERENCE.get)))
    missing['available_legacy_values']=known; missing['coefficient_available_any_protocol']=anyprotocol
    missing['legacy_availability_status']=matchflag; missing['available_legacy_routes']=legacyroutes
    missing['original_new_protocol_gap_level']=missing.gap_level
    missing['combined_gap_level']=np.where(missing.coefficient_available_any_protocol,'value_known_in_at_least_one_protocol','coefficient_missing_or_unresolved_all_protocols')
    missing['gap_profiles']='new_protocol'
    missing['legacy_profile_missing_size']=False
    missing['legacy_profile_gap_reason']=''
    missing['legacy_profile_missing_route_ids']='[]'
    new_availability={(int(n),ch):';'.join(sorted(set(g.route),key=PREFERENCE.get))
        for (n,ch),g in newrows[newrows.channel_key.isin(new_keys)].groupby(['N','channel_key'])}
    missing_index={(int(r.N),r.channel_key,r.route):i for i,r in missing.iterrows()}
    appended_gaps=[]; profile_gap_count=0; annotated_gaps=0
    for rr in routes.itertuples():
        observed=set(per.loc[per.legacy_route_id==rr.legacy_route_id,'N'].astype(int))
        for n in EXPECTED_NS:
            if n in observed: continue
            profile_gap_count+=1; key=(n,rr.channel_key,rr.route)
            if key in missing_index:
                idx=missing_index[key]; ids=json.loads(missing.at[idx,'legacy_profile_missing_route_ids'])
                ids.append(rr.legacy_route_id)
                missing.at[idx,'legacy_profile_missing_route_ids']=json.dumps(ids)
                missing.at[idx,'legacy_profile_missing_size']=True
                missing.at[idx,'legacy_profile_gap_reason']='not_present_in_original_legacy_series'
                missing.at[idx,'gap_profiles']='new_protocol;legacy_profile'; annotated_gaps+=1
                continue
            known_rows=lookup.get((n,rr.channel_key)); vals=[] if known_rows is None else [dict(route=r.route,
                lambda_3j=r.lambda_3j,lambda_trace=r.lambda_trace,source_profile=r.source_profile,
                identity_status=r.identity_status,raw_row_id=r.legacy_raw_row_id) for r in known_rows.itertuples()]
            nroutes=new_availability.get((n,rr.channel_key),''); available=bool(nroutes) or bool(vals)
            appended_gaps.append(dict(N=n,channel_key=rr.channel_key,route=rr.route,
                reason='not_present_in_original_legacy_series',scope='legacy_profile',gap_profiles='legacy_profile',
                legacy_profile_missing_size=True,legacy_profile_gap_reason='not_present_in_original_legacy_series',
                legacy_profile_missing_route_ids=json.dumps([rr.legacy_route_id]),
                observed_sizes=';'.join(map(str,sorted(observed))),usable_sizes=';'.join(map(str,sorted(observed))),
                channel_available_any_route=bool(nroutes),available_routes=nroutes,
                gap_level='route_only' if available else 'coefficient_missing_or_unresolved',
                coefficient_available_any_protocol=available,available_legacy_values=json.dumps(clean_json(vals),ensure_ascii=False),
                available_legacy_routes=';'.join(sorted({r['route'] for r in vals},key=PREFERENCE.get)),
                legacy_availability_status='no_matching_legacy_channel' if not vals else 'legacy_value_known_same_N_verified' if all(r['identity_status']=='same_N_mode_Delta_verified' for r in vals) else 'legacy_value_known_identity_uncertain',
                original_new_protocol_gap_level='not_a_new_protocol_missing_record',
                combined_gap_level='value_known_in_at_least_one_protocol' if available else 'coefficient_missing_or_unresolved_all_protocols',
                per_size_expected_scope_status='legacy_profile_series_missing_size_no_physical_absence_inferred'))
    if appended_gaps: missing=pd.concat([missing,pd.DataFrame(appended_gaps)],ignore_index=True)
    # All legacy routes are preserved per N, including shared channels. No historical
    # point is inserted into a new-protocol fit or into its original missing ledger.
    newper=newrows[newrows.channel_key.isin(new_keys)].copy(); newper['source_profile']=NEW_PROFILE
    newper['combined_origin']='vetted_new_default'; newper['normalization_orientation']='canonical_A_B_to_C'
    newper['lambda_iso_raw_route']=newper.lambda_iso
    newper['lambda_iso']=newper.lambda_iso_canonical
    oldper=per.copy(); oldper['combined_origin']='legacy_diagnostic_reference'
    comparisons=[]
    for r in per.itertuples():
        q=newper[(newper.N==r.N)&(newper.channel_key==r.channel_key)&(newper.route==r.route)]
        if q.empty: continue
        t=q.iloc[0]; comparisons.append(dict(N=r.N,channel_key=r.channel_key,route=r.route,
            legacy_lambda_3j=r.lambda_3j,new_lambda_3j=t.lambda_3j,
            magnitude_difference=abs(abs(r.lambda_3j)-abs(t.lambda_3j)),legacy_source_profile=r.source_profile,
            legacy_identity_status=r.identity_status,legacy_raw_row_id=r.legacy_raw_row_id,new_raw_row_id=t.raw_row_id,
            use='diagnostic_only_not_added_to_new_protocol_errors_or_fits'))
    write_csv(pd.DataFrame(route_map),output/'legacy_route_map.csv')
    write_csv(per,output/'legacy_per_N.csv'); write_csv(routes,output/'legacy_routes.csv')
    write_csv(legacy_default,output/'legacy_default.csv'); write_csv(addition,output/'legacy_only_appended.csv')
    write_csv(master,output/'final.csv'); write_csv(missing,output/'missing_channels.csv')
    write_csv(pd.concat([newper,oldper],ignore_index=True),output/'per_N_diagnostics.csv')
    write_csv(pd.DataFrame(comparisons),output/'protocol_comparison.csv')
    write_csv(pd.concat([newroutes.assign(source_profile=NEW_PROFILE),routes],ignore_index=True),output/'routes_by_protocol.csv')
    for name,digest in original_new_hashes.items():
        if sha(root/'tables'/name)!=digest: raise AssertionError(f'Vetted new protocol was modified: {name}')
    summary=dict(status='combined_without_replacing_new_protocol_defaults',archives=evidence,
        cg_sha256=sha(cgpath),new_protocol_hashes=original_new_hashes,legacy_original_route_count=len(old),
        legacy_original_raw_rows=len(raw),legacy_selected_original_rows=int((per.source_profile==PROFILE).sum()),
        legacy_cached_extension_rows=int((per.source_profile!=PROFILE).sum()),legacy_per_N_rows=len(per),
        legacy_route_count=len(routes),legacy_physical_channel_count=len(legacy_default),
        legacy_route_rows_absent_new=int((~pd.DataFrame(route_map).present_in_new_default).sum()),
        new_default_channel_count=len(new),appended_legacy_physical_channels=len(addition),combined_channel_count=len(master),
        legacy_uncertain_identity_per_N_rows=int((per.identity_status!='same_N_mode_Delta_verified').sum()),
        appended_formal_only_identity_uncertain=int(addition.state_flags.str.contains('legacy_same_N_identity_uncertain').sum()),
        legacy_missing_N5=int((~per.groupby('legacy_route_id').N.apply(lambda n:5 in set(n))).sum()),
        legacy_missing_N10=int((~per.groupby('legacy_route_id').N.apply(lambda n:10 in set(n))).sum()),
        legacy_original_missing_N10_before_cached_extension=int((~per[per.source_profile==PROFILE].groupby('legacy_route_id').N.apply(lambda n:10 in set(n))).sum()),
        legacy_profile_missing_size_records=profile_gap_count,legacy_profile_missing_records_appended=len(appended_gaps),
        legacy_profile_missing_records_annotated_existing=annotated_gaps,
        new_gap_rows_with_known_legacy_values=int((missing.legacy_availability_status!='no_matching_legacy_channel').sum()),
        normalization='Original legacy lambda is trace; multiply by canonical trace_K for 3j; divide by sqrt(dim canonical C) for iso; all errors scaled explicitly',
        error_definition='Same main/linear-window/quadratic-separate definitions as vetted pipeline; route differences only within legacy protocol family on common actual N6..11 sizes',
        identity_policy=f'N11 exact catalogue anchor, same-N old actual Delta checked at {tol:g}; discrepancies retained as historical-track hypotheses with physical_inf blank',
        source_policy='Original full saved L0 scalar window is distinct from new source<=5/target<=6.6/tail<=1e-6; explicit cached N10 profile is recorded per point and original-only fit retained',
        missing_policy='Existing new-protocol gap ledger unchanged in root/tables; combined copy annotates historical value availability without silently filling new-protocol points',
        zero_policy='No strict zeros or parity projections inferred from N11 identity; numerical near-zero is distinct from exact zero; same-N verified parity used only as residual diagnostic')
    json_write(output/'summary.json',summary)
    print(json.dumps({k:summary[k] for k in ['new_default_channel_count','appended_legacy_physical_channels','combined_channel_count','legacy_route_count','legacy_per_N_rows','legacy_missing_N5','legacy_missing_N10']},indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--root',type=Path,required=True)
    p.add_argument('--old-dir',type=Path); p.add_argument('--match-tolerance',type=float,default=1e-7)
    a=p.parse_args(); run(a.root,a.old_dir,a.match_tolerance)
