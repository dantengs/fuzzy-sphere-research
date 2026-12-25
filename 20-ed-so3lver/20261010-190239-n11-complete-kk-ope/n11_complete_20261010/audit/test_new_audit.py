"""Fail-closed mutations of actual new-production smoke checkpoint exports."""
import argparse,copy,json
from pathlib import Path
from audit_new import NewAudit,sha
from audit_v1 import save_json

def main():
    h=Path(__file__).resolve().parent;p=argparse.ArgumentParser();p.add_argument('export',type=Path);p.add_argument('profile',type=Path);p.add_argument('output',type=Path);p.add_argument('--code',type=Path,default=h.parent/'production/code');a=p.parse_args()
    original=json.loads(a.export.read_text(encoding='utf-8-sig'));good=NewAudit(copy.deepcopy(original),a.profile,a.code,h/'results_final',True).run();tests=[]
    def trial(name,mutate):
        d=copy.deepcopy(original);mutate(d)
        try:NewAudit(d,a.profile,a.code,h/'results_final',True).run()
        except (ValueError,KeyError,IndexError) as e:tests.append(dict(name=name,status='rejected',reason=str(e)));return
        raise AssertionError('Mutation accepted '+name)
    def edge(d,li,lf):return next(e for e in d['edges'] if e['li']==li and e['lf']==lf)
    def ch(d):return next(c for r in d['projections'] for _,cc in r['threshold_channels'] for c in cc if c.get('Q') and c['Q'][0])
    trial('missing_L3_edge',lambda d:d['edges'].remove(edge(d,2,3)))
    trial('wrong_target_SHA',lambda d:d['targets'][0].__setitem__('sha','0'*64))
    trial('wrong_original_SHA',lambda d:d['originals'][0].__setitem__('eig_sha','0'*64))
    trial('wrong_current_block',lambda d:d['calibration_current']['diagnostics']['meta'].__setitem__('l',0))
    trial('bad_source_action_C2',lambda d:d['witnesses'][0]['data'].__setitem__('max_C2_label_difference',1e-3))
    trial('false_global_frontier',lambda d:edge(d,2,3).__setitem__('target_frontier',0.))
    trial('target_C2_relabel',lambda d:d['targets'][0]['data']['d']['C2'].__setitem__(0,999.))
    trial('basis_overlap_corruption',lambda d:edge(d,1,1)['basis_overlap'][0].__setitem__(0,2.))
    def flip_reverse(d):
        e=edge(d,2,1);e['overlaps']=[[[-v for v in row] for row in m] for m in e['overlaps']]
    trial('wrong_signed_reverse',flip_reverse)
    trial('wrong_projection_Q',lambda d:ch(d)['Q'][0].__setitem__(0,2.))
    trial('wrong_projection_K2',lambda d:ch(d)['K2'][0].__setitem__(0,2.))
    trial('wrong_projection_source_index',lambda d:ch(d)['source_ids'].__setitem__(0,999))
    trial('wrong_generator_coefficients',lambda d:d['calibration']['coefficients'].__setitem__(0,0.))
    def negative_gram(d):
        g=edge(d,0,1)['image_gram'][0];c=d['calibration']['coefficients']
        raw=sum(c[i]*g[i][j]*c[j] for i in range(2) for j in range(2))
        # N6 has positive physical vacuum leakage. Force the calibrated norm
        # below zero, rather than relying on the N4 near-null fixture scale.
        g[0][0]-=(max(raw,0.)+1e-10)/(c[0]*c[0])
    trial('Gram_negative_beyond_arithmetic_roundoff',negative_gram)
    result=dict(N=original['N'],status='passed',positive=dict(original_states=len(good.states),edges=len(good.edges),modes=len(good.modes)),negative=tests,input_export_sha256=sha(a.export),profile_sha256=sha(a.profile),verifier_sha256=sha(h/'audit_new.py'),test_sha256=sha(__file__))
    save_json(a.output,result);print(json.dumps(dict(N=original['N'],positive=result['positive'],negative_rejected=len(tests))))
if __name__=='__main__':main()
