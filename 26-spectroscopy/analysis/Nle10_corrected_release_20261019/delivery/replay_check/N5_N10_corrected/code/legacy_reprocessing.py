"""Account for every historically affected curve using exact finite-N components.

Historical curves are comparison inputs only. Corrected numerical values always
come from newly reduced full-Q rows. N11 is documented but never enters N<=10 fits.
"""
from __future__ import annotations
import argparse,csv,hashlib,json,math,sys
from pathlib import Path
import pandas as pd
from fit_policy import extrapolate_policy,finite,fit_model

COMPONENT_KEY=['N','sector','insertion','rank','X_label','Z_label']

def truth(v):return str(v).lower() in ('true','1','1.0')
def key(r):return (int(r['N']),str(r['sector']),str(r['insertion']),int(r['rank']),str(r['X_label']),str(r['Z_label']))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return pd.read_csv(p,low_memory=False).fillna('')

def checked_index(rows,field):
    result={}
    for r in rows:
        k=field(r)
        if k in result:raise ValueError('Ambiguous exact component key: '+str(k))
        result[k]=r
    return result

def prepare_reference(affected_file,old_final,old_selected,out):
    affected=read(affected_file);old=read(old_final);selected=read(old_selected)
    checked_index(affected.to_dict('records'),lambda r:r['channel_key'])
    old_index=checked_index(old.to_dict('records'),lambda r:r['channel_key'])
    selected_index=checked_index(selected.to_dict('records'),lambda r:r['raw_row_id'])
    refs=[];parts=[]
    for r in affected.to_dict('records'):
        if r['channel_key'] not in old_index:raise ValueError('Affected channel absent from historical final')
        f=old_index[r['channel_key']]
        refs.append({**f,'historical_preferred_route':f['route'],'affected_preferred_raw_row_ids':r['affected_preferred_raw_row_ids'],
            'historical_final_sha256':sha(old_final),'reference_role':'historical_comparison_only_never_corrected_fit_input'})
        ids=[x for x in str(f['raw_rows']).split(';') if x]
        for rid in ids:
            if rid not in selected_index:raise ValueError('Historical preferred component cannot be uniquely located: '+rid)
            p=selected_index[rid]
            if p['channel_key']!=r['channel_key']:raise ValueError('Historical component channel conflict')
            parts.append({**{k:p.get(k,'') for k in COMPONENT_KEY},'historical_channel_key':r['channel_key'],
                'historical_preferred_route':f['route'],'old_raw_row_id':rid,'old_me_1':p['me_1'],'old_me_2':p['me_2'],
                'old_lambda_3j':p.get('lambda_3j',''),'old_source_profile':p.get('source_profile',''),
                'reference_role':'historical_comparison_only_never_corrected_fit_input'})
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(refs).to_csv(out/'affected_reference.csv',index=False)
    pd.DataFrame(parts).to_csv(out/'preferred_components.csv',index=False)
    (out/'binding.json').write_text(json.dumps({'affected_channels':len(refs),'historical_components':len(parts),
        'source_final_sha256':sha(old_final),'source_selected_sha256':sha(old_selected),'historical_N11_is_not_a_fit_input':True},indent=2)+'\n',encoding='utf-8')

def component_match(old,new_index,sizes):
    if int(old['N']) not in sizes:return None,'excluded_size_not_in_current_fit_scope'
    current=new_index.get(key(old))
    if current is None:raise ValueError('Missing fullQ component: '+str(key(old)))
    if current.get('namespace')!='integer_KK':raise ValueError('Wrong numerical namespace')
    if not finite(current.get('source_discarded_weight')) or float(current['source_discarded_weight'])!=0:
        raise ValueError('Corrected source must retain the complete saved Q')
    if 'full_saved_KK_Q' not in str(current.get('source_profile','')):raise ValueError('Clipped or unproven source profile')
    for part in ('me_1','me_2'):
        if not finite(current.get(part)):raise ValueError('Non-finite primitive component')
    return current,'matched_exact_fullQ_component'

def outside_scope_curve(ref,excluded,config):
    return {'channel_key':ref['channel_key'],'historical_channel':ref['channel'],
        'historical_preferred_route':ref['historical_preferred_route'],'corrected_channel_key':'','corrected_directed_route_keys':'',
        'status':'historical_N11_only_outside_N_le_10_release','scope_Ns':'',
        'excluded_historical_Ns':';'.join(map(str,sorted(set(excluded)))),'excluded_N11_reason':'not_in_N_le_10_release_or_fit',
        'normalization_statuses':'no_historical_component_in_requested_sizes','sign_convention':'not_applicable',
        'source_policy':'outside_requested_sizes_no_fabricated_values','CFT_OPE_certified':False,
        'matching_scope':'no_cross_N_identity_assumed_from_N11_only_reference',**extrapolate_policy({},config),
        **{f'lambda_3j_N{n}':float('nan') for n in config['sizes']}}

def process_legacy(out,reference_dir,config):
    out=Path(out);folder=out/'historical_97';folder.mkdir(parents=True,exist_ok=True)
    refs=read(Path(reference_dir)/'affected_reference.csv');parts=read(Path(reference_dir)/'preferred_components.csv')
    frame=read(out/'ope/per_N_rows.csv');integer=frame[frame.namespace=='integer_KK']
    selected=read(out/'ope/per_N_selected.csv');selected=selected[selected.namespace=='integer_KK']
    routes=read(out/'ope/routes.csv');routes=routes[routes.namespace=='integer_KK']
    index=checked_index(integer.to_dict('records'),key)
    sizes=set(map(int,config['sizes']));points=[];curves=[];fit_points=[]
    for ref in refs.to_dict('records'):
        channel=ref['channel_key'];oldparts=parts[parts.historical_channel_key==channel]
        if oldparts.empty:raise ValueError('No historical preferred components for '+channel)
        current_rows=[];excluded=[]
        for old in oldparts.to_dict('records'):
            new,status=component_match(old,index,sizes)
            if new is None:
                excluded.append(int(old['N']));continue
            r={**{k:old[k] for k in COMPONENT_KEY},'historical_channel_key':channel,
                'old_raw_row_id':old['old_raw_row_id'],'corrected_raw_row_id':new['raw_row_id'],
                'corrected_channel_key':new.get('channel_key',''),'corrected_directed_route_key':new.get('directed_route_key',''),
                'old_me_1':old['old_me_1'],'fullQ_me_1':new['me_1'],'old_me_2':old['old_me_2'],'fullQ_me_2':new['me_2'],
                'old_lambda_3j':old['old_lambda_3j'],'corrected_lambda_3j':new.get('lambda_3j',''),
                'normalization_status':new.get('normalization_status',''),'value_status':new.get('value_status',''),
                'sign_convention':new.get('sign_convention',''),'physical_publication_status':new.get('physical_publication_status',''),
                'tensor_sign_status':new.get('tensor_sign_status',''),'source_profile':new['source_profile'],
                'source_discarded_weight':new['source_discarded_weight'],'source_file':new.get('source_file',''),
                'fullQ_join_status':status,'numeric_input_role':'corrected_fullQ_only'}
            for f in ('cg_iso','cg_iso_signed','cg_sign','signed_cg_status','global_CFT_primary_certified','PD_certification_status'):
                if f in new:r[f]=new[f]
            points.append(r);current_rows.append(new)
        if not current_rows:
            if all(int(n) not in sizes for n in oldparts.N):
                curves.append(outside_scope_curve(ref,excluded,config));continue
            raise ValueError('No N<=10 components for affected historical channel: '+channel)
        checked_index(current_rows,lambda r:int(r['N']))
        groups={r.get('channel_key') for r in current_rows}
        if len(groups)!=1:raise ValueError('Historical channel maps to multiple new identity keys')
        # Extend the historical curve with all now-available fullQ sizes on the
        # same current directed rank-track. This is not an inter-size identity proof.
        directions={r.get('directed_route_key','') for r in current_rows}
        if len(directions)!=1:raise ValueError('Historical preferred curve contains multiple current directed identities')
        curve_by_N={int(r['N']):r for r in current_rows}
        if len(directions)==1:
            extra=selected[(selected.channel_key==next(iter(groups))) & (selected.directed_route_key==next(iter(directions))) & selected.N.isin(sizes)]
            checked_index(extra.to_dict('records'),lambda r:int(r['N']))
            for r in extra.to_dict('records'):
                component_match(r,index,sizes);curve_by_N[int(r['N'])]=r
        curve_rows=[curve_by_N[n] for n in sorted(curve_by_N)]
        conventions={str(r.get('sign_convention','')) for r in curve_rows}
        if len(conventions)!=1:raise ValueError('Mixed sign conventions within historical preferred curve')
        vals={int(r['N']):float(r['lambda_3j']) for r in curve_rows if finite(r.get('lambda_3j'))}
        for r in curve_rows:
            fit_points.append({'historical_channel_key':channel,'N':int(r['N']),'corrected_raw_row_id':r['raw_row_id'],
                'channel_key':r['channel_key'],'directed_route_key':r['directed_route_key'],'lambda_3j':r.get('lambda_3j',''),
                'source_profile':r['source_profile'],'source_discarded_weight':r['source_discarded_weight'],
                'curve_point_scope':'current_fullQ_selected_directed_rank_track;not_cross_N_wavefunction_identity'})
        if len(vals)!=len({int(r['N']) for r in curve_rows if finite(r.get('lambda_3j'))}):raise ValueError('Ambiguous per-size curve')
        f=extrapolate_policy(vals,config)
        old_values={n:float(ref[f'lambda_3j_N{n}']) for n in sizes if finite(ref.get(f'lambda_3j_N{n}'))}
        comparison_ns=[int(n) for n in config['main_sizes'] if int(n) in old_values and int(n) in vals]
        historical_comparison_fit=fit_model(comparison_ns,[old_values[n] for n in comparison_ns])
        corrected_comparison_fit=fit_model(comparison_ns,[vals[n] for n in comparison_ns])
        unsafe_odd=any(str(r.get('route'))=='T' and int(r['rank'])%2 for r in curve_rows)
        forbidden=all('forbidden' in str(r.get('value_status','')) for r in curve_rows)
        magnitude=all('magnitude' in str(r.get('sign_convention','')) for r in curve_rows)
        negative=magnitude and finite(f['lambda_3j_inf']) and f['lambda_3j_inf']<0
        unsupported=not vals
        status='fullQ_primitive_present_CG_unresolved' if unsupported else 'recomputed_fullQ_insufficient_fit_sizes' if f['fit_status']!='ok' else 'recomputed_fullQ_diagnostic_only' if unsafe_odd or forbidden or negative else 'recomputed_fullQ_finite_window_estimate'
        curve={'channel_key':channel,'historical_channel':ref['channel'],'historical_preferred_route':ref['historical_preferred_route'],
            'corrected_channel_key':next(iter(groups)),'corrected_directed_route_keys':';'.join(sorted({r.get('directed_route_key','') for r in current_rows})),
            'status':status,'scope_Ns':';'.join(map(str,sorted({int(r['N']) for r in curve_rows}))),
            'excluded_historical_Ns':';'.join(map(str,sorted(set(excluded)))),'excluded_N11_reason':'not_in_N_le_10_release_or_fit',
            'normalization_statuses':';'.join(sorted({str(r.get('normalization_status','')) for r in curve_rows})),
            'sign_convention':next(iter(conventions)),'source_policy':'full_saved_KK_Q_only_no_historical_numeric_fallback',
            'CFT_OPE_certified':False,'matching_scope':'historical_points_exact_same_N_component;new_sizes_current_directed_rank_track_hypothesis;no_nearest_energy_join',**f}
        curve.update(historical_same_window_intercept=historical_comparison_fit['value'],
            corrected_same_window_comparison_intercept=corrected_comparison_fit['value'],
            historical_same_window_fit_Ns=';'.join(map(str,comparison_ns)),
            old_to_new_comparison_status='available' if historical_comparison_fit['status']=='ok' and corrected_comparison_fit['status']=='ok' else 'insufficient_common_sizes',
            historical_original_fit_Ns=ref.get('fit_Ns',''),historical_original_intercept=ref.get('lambda_3j_inf',''),
            correction_comparison_scope='same_Ns_comparison_includes_fullQ_and_normalization_changes;not_N11_removal',
            same_window_old_to_corrected_shift=corrected_comparison_fit['value']-historical_comparison_fit['value'] if finite(corrected_comparison_fit['value']) and finite(historical_comparison_fit['value']) else float('nan'))
        alternatives=routes[(routes.channel_key==next(iter(groups))) & routes.directed_route_key.isin(directions)]
        curve['route_diff']=max([float(x) for x in alternatives.route_diff if finite(x)],default=float('nan'))
        curve['route_diff_status']='available_current_directed_route_common_Ns' if finite(curve['route_diff']) else 'no_comparable_alternative_route'
        curve['error_units']='lambda_3j'
        for n in sorted(sizes):curve[f'lambda_3j_N{n}']=vals.get(n,float('nan'))
        curves.append(curve)
    pd.DataFrame(points).to_csv(folder/'point_reprocessing.csv',index=False)
    pd.DataFrame(fit_points).to_csv(folder/'curve_points.csv',index=False)
    pd.DataFrame(curves).to_csv(folder/'channel_reprocessing.csv',index=False)
    summary={'historical_affected_channels':len(refs),'accounted_channels':len(curves),'fullQ_exact_points':len(points),
        'unmatched_components':0,'no_historical_numeric_fallback':True,'N11_included_in_current_fits':False,
        'curve_fit_points':len(fit_points),'historical_N11_only_outside_requested_scope':sum(r['status']=='historical_N11_only_outside_N_le_10_release' for r in curves),
        'status_counts':pd.Series([r['status'] for r in curves]).value_counts().to_dict()}
    (folder/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    return summary

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--affected',type=Path,required=True);p.add_argument('--old-final',type=Path,required=True)
    p.add_argument('--old-selected',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    prepare_reference(a.affected,a.old_final,a.old_selected,a.out)
