"""One read-only post-audit entry point for N11 original-739 completion analysis."""
import argparse,json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from atlas_join import run as ope_run,rows,sha,THRESHOLDS,write_csv
from new_target_identity import Identity,need

def completion(identity,ope,out):
    need(identity.manifest['status']=='numerical_pass_finite_window' and identity.manifest['N']==11 and len(identity.original)==739 and not identity.smoke,'completion label requires actual audited all739 N11 production')
    guarded=all(str(r['globally_guarded']).lower()=='true' for r in identity.metrics.values())
    need(guarded,'completion label requires every angular target guard')
    ope_report=json.loads((ope/'report.json').read_text())
    need(ope_report['projection_manifest_sha']==sha(identity.root/'audit.json'),'identity/OPE must use the same audited Q bundle')
    tower=rows(ope/'projected_towers.csv');counts=[];matches=[]
    for th in THRESHOLDS:
        scalar=[r for r in tower if int(r['L'])==0 and int(r['C2'])==0 and r['is_identity_anchor'].lower()!='true' and float(r['threshold'])==th]
        for cutoff in (1e-8,1e-6,1e-4):
            for hcut in (.01,.025,.05,.1):
                eligible=sorted([r for r in scalar if float(r['finite_N_magnitude'])>cutoff and float(r['H_mixing_delta'])<=hcut],key=lambda r:float(r['energy']))
                counts.append(dict(K2_threshold=th,coupling_nonzero_cutoff=cutoff,H_mixing_delta_cutoff=hcut,nonzero_scalar_candidate_count=len(eligible),third_nonzero_projection_id=eligible[2]['state_key'] if len(eligible)>=3 else '',third_nonzero_delta=eligible[2]['delta'] if len(eligible)>=3 else '',third_nonzero_coupling=eligible[2]['finite_N_magnitude'] if len(eligible)>=3 else '',identity_status='finite_window_conditional_candidates_no_Sprime_labels'))
    # Match candidate identities by coefficient-vector overlap in one exact source gauge.
    for t1,t2 in zip(THRESHOLDS[:-1],THRESHOLDS[1:]):
        a=[r for r in tower if r['L']=='0' and r['C2']=='0' and float(r['threshold'])==t1]
        b=[r for r in tower if r['L']=='0' and r['C2']=='0' and float(r['threshold'])==t2]
        for r in a:
            if not b:continue
            overlaps=[abs(np.vdot(identity.Q[r['state_key']],identity.Q[s['state_key']]))**2 for s in b];j=int(np.argmax(overlaps))
            matches.append(dict(source_threshold=t1,target_threshold=t2,source_projection_id=r['state_key'],target_projection_id=b[j]['state_key'],coefficient_overlap_squared=float(overlaps[j]),status='same_candidate_supported_by_Q_overlap' if overlaps[j]>=.9 else 'threshold_sensitive_subspace_mixing'))
    nominal=[r for r in counts if r['coupling_nonzero_cutoff']==1e-6 and r['H_mixing_delta_cutoff']==.05]
    third=all(r['nonzero_scalar_candidate_count']>=3 for r in nominal)
    report=dict(status='original739_finite_window_analysis_complete',N=11,original_state_count=len(identity.original),all_original_sources_guarded=guarded,third_nonzero_scalar_candidate_present_at_all_four_K2_thresholds=third,nominal_coupling_nonzero_cutoff=1e-6,nominal_H_mixing_delta_cutoff=.05,third_candidate_identity='conditional_finite_N_low_K_candidate_not_certified_CFT_primary',zero_coupling_candidates_retained=True,next_source_extension='not_requested_by_this_postprocessor' if third else 'consider_separate_deeper_L0_source_and_matched_target_window; third_nonzero_candidate_unresolved',threshold_matching='Q_coefficient_overlap_in_exact_original_gauge; never energy-nearest',input_audit_sha=sha(identity.root/'audit.json'),script_sha=sha(__file__))
    write_csv(out/'scalar_candidate_sensitivity.csv',counts);write_csv(out/'scalar_threshold_identity_overlaps.csv',matches);(out/'completion.json').write_text(json.dumps(report,indent=2));return report

def main():
    p=argparse.ArgumentParser();p.add_argument('--kk',required=True);p.add_argument('--atlas',required=True);p.add_argument('--anchors',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    out=Path(a.output);need(not out.exists(),'output must be a new directory')
    identity=Identity(a.kk).run();out.mkdir(parents=True)
    identity.write(out/'identity',a.atlas)
    ope_run(SimpleNamespace(atlas=a.atlas,anchors=a.anchors,kk=a.kk,output=str(out/'ope')))
    print(json.dumps(completion(identity,out/'ope',out),indent=2))
if __name__=='__main__':main()
