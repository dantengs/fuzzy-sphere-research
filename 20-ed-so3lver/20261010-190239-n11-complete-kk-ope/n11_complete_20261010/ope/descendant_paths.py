"""Join signed lowering paths by exact states; preserve unguarded-source status.

The two-step quantity is a coherent m=0 path through stored L1 states. It is
explicitly NOT the complete norm of a two-generator SO(3) descendant image.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
from atlas_join import Atlas,rows,write_csv,sha,close,validate_export_manifest

def run(atlasroot,kk,out):
    atlas=Atlas(atlasroot);kk=Path(kk);out=Path(out)
    if out.exists(): raise ValueError('output must be new')
    validate_export_manifest(kk)
    links=rows(kk/'generator_links.csv');m={};checked=0
    for x in links:
        pair=x['pair'];li,lf=int(x['source_L']),int(x['target_L']);i,j=int(x['source_index']),int(x['target_index'])
        a=atlas.states[pair,li,i];b=atlas.states[pair,lf,j]
        if a['eig_sha']!=x['source_eig_sha'] or b['eig_sha']!=x['target_eig_sha']: raise ValueError('lowering path gauge mismatch')
        if not math.isfinite(float(x['amplitude'])): raise ValueError('nonfinite link')
        key=(pair,li,lf)
        if key not in m:m[key]=np.full((len(atlas.block(pair,lf)),len(atlas.block(pair,li))),np.nan)
        if np.isfinite(m[key][j-1,i-1]): raise ValueError('duplicate link')
        m[key][j-1,i-1]=float(x['amplitude']) if x['strictly_lowering'].lower()=='true' and x['same_C2'].lower()=='true' else 0.
        if x['strictly_lowering'].lower()=='true' and b['energy']>=a['energy']-1e-10: raise ValueError('false lowering flag')
        checked+=1
    if not all(np.isfinite(a).all() for a in m.values()): raise ValueError('incomplete generator matrix')
    pp=json.loads((kk/'projections.json').read_text());channel=next(x for x in pp if x['pair']=='s0_s0' and x['L']==0 and x['C2']==0 and x['threshold']==.25)
    forward=m['s0_s0',0,1];reverse=m['s0_s0',1,0];two_reduced=reverse@forward;two=-two_reduced/math.sqrt(3)
    e0=atlas.states['s0_s0',0,1]['energy'];cal=json.loads((kk/'calibration.json').read_text());scale=(cal['current_energy']-e0)/2
    diagnostics=[];paths=[]
    for s in atlas.block('s0_s0',0):
        if abs(s['C2'])>1e-5:continue
        i=s['index'];guarded=i in channel['source_indices'];f=forward[:,i-1]
        diagnostics.append(dict(state_key=s['state_key'],index=i,energy=s['energy'],delta=(s['energy']-e0)/scale,scalar_K2_diagonal_saved=3*float(np.vdot(f,f).real),coherent_reduced_two_step_saved_norm2=float(np.vdot(two_reduced[:,i-1],two_reduced[:,i-1]).real),coherent_reduced_two_step_to_S=float(two_reduced[4,i-1]),coherent_m0_two_step_saved_norm2=float(np.vdot(two[:,i-1],two[:,i-1]).real),coherent_m0_two_step_to_S=float(two[4,i-1]),m0_CG_product=-1/math.sqrt(3),included_in_historical_guard=guarded,target_frontier=channel['target_ceiling'],status='finite_window_lowering_evidence' if guarded else 'not_guarded_extend_L1_targets_before_identity'))
        for j,a in enumerate(f):
            for k,b in enumerate(reverse[:,j]):
                if abs(a*b)<=1e-12: continue
                middle=atlas.states['s0_s0',1,j+1];target=atlas.states['s0_s0',0,k+1]
                paths.append(dict(source_key=s['state_key'],middle_key=middle['state_key'],target_key=target['state_key'],source_index=i,middle_index=j+1,target_index=k+1,first_reduced_signed_amplitude=a,second_reduced_signed_amplitude=b,reduced_path_product=a*b,m0_CG_product=-1/math.sqrt(3),m0_signed_path_product=-a*b/math.sqrt(3),total_delta_drop=(s['energy']-target['energy'])/scale,interpretation='individual_m0_strict_lowering_path; sum_interferes; not_primary_label'))
    out.mkdir(parents=True);write_csv(out/'singlet_scalar_lowering_diagnostics.csv',diagnostics);write_csv(out/'singlet_two_step_paths.csv',paths)
    report=dict(generator_links_checked=checked,original_singlet_count=len(diagnostics),unguarded_original_singlet_indices=[r['index'] for r in diagnostics if not r['included_in_historical_guard']],first_action='extend_L1_target_frontier_past_max_original_L0_energy_then_reproject_all_original_states',deeper_L0_source='conditional_only_if_third_nonzero_candidate_still_absent_after_original_source_guard_complete',script_sha=sha(__file__),generator_links_sha=sha(kk/'generator_links.csv'))
    (out/'report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--atlas',required=True);p.add_argument('--kk',required=True);p.add_argument('--output',required=True);a=p.parse_args();run(a.atlas,a.kk,a.output)
