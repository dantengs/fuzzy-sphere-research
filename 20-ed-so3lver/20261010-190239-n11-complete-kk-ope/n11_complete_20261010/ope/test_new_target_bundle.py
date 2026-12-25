"""Negative tests on an ACTUAL independently audited low-N new-target export."""
import argparse,json,shutil,tempfile
from pathlib import Path
from atlas_join import rows,write_csv,sha
from new_target_identity import Identity

def main():
    p=argparse.ArgumentParser();p.add_argument('--kk',required=True);p.add_argument('--output',required=True);a=p.parse_args();source=Path(a.kk);out=Path(a.output)
    if out.exists():raise ValueError('preserve previous test evidence')
    Identity(source,True).run();out.mkdir(parents=True);cases=[]
    for name in ('map_negative_index','map_wrong_target_sha','map_wrong_norm','map_source_phase_without_matching_operator','new_link_wrong_target_gauge','new_link_wrong_lowering_mask','image_norm_too_small','Q_wrong_energy','Q_negative_source_index'):
        d=Path(tempfile.mkdtemp(prefix=name+'_',dir=out));manifest=json.loads((source/'audit.json').read_text())
        for f in manifest['output_sha256']:shutil.copy2(source/f,d/f)
        if name.startswith('map_'):
            f='target_basis_maps.csv';rr=rows(d/f)
            if name=='map_negative_index':rr[0]['target_index']='-1'
            elif name=='map_wrong_target_sha':rr[0]['target_eig_sha']='0'*64
            elif name=='map_wrong_norm':
                r=max(rr,key=lambda r:abs(float(r['real'])));r['real']=str(float(r['real'])+.2)
            else:
                chosen=rr[0];group=(chosen['pair'],chosen['L'],chosen['original_index'])
                for r in rr:
                    if (r['pair'],r['L'],r['original_index'])==group:r['real']=str(-float(r['real']));r['imag']=str(-float(r['imag']))
        elif name.startswith('new_link_'):
            f='generator_links.csv';rr=rows(d/f)
            if name=='new_link_wrong_target_gauge':rr[0]['target_eig_sha']='0'*64
            else:rr[0]['strictly_lowering']='False' if rr[0]['strictly_lowering'].lower()=='true' else 'True'
        elif name=='image_norm_too_small':
            f='edge_metrics.csv';rr=rows(d/f);r=max(rr,key=lambda r:float(r['saved_target_capture_norm2']));r['full_image_norm2']='0'
        elif name=='Q_wrong_energy':
            f='projected_states.csv';rr=rows(d/f);rr[0]['energy']=str(float(rr[0]['energy'])+.1)
        else:f='projection_coefficients.csv';rr=rows(d/f);rr[0]['source_index']='-1'
        write_csv(d/f,rr);manifest['output_sha256'][f]=sha(d/f);(d/'audit.json').write_text(json.dumps(manifest))
        try:Identity(d,True).run()
        except (ValueError,KeyError,IndexError) as e:cases.append(dict(case=name,status='rejected',reason=str(e)))
        else:raise AssertionError('tampered actual bundle accepted '+name)
    result=dict(status='pass',original_actual_audit_sha=sha(source/'audit.json'),cases=cases,script_sha=sha(__file__))
    (out/'report.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':main()
