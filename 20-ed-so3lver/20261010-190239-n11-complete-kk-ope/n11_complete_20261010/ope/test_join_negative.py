"""Reject tampered real N11 export bundles, including negative Python indices."""
import argparse,json,shutil,tempfile
from pathlib import Path
from atlas_join import Atlas,load_projections,rows,write_csv,sha

def run(atlas,source,out):
    atlas=Atlas(atlas);source=Path(source);out=Path(out);out.mkdir(parents=True,exist_ok=True);results=[]
    cases=('manifest_status','run_identity','basis_identity','unbound_Q_mutation','zero_index','negative_index','duplicate_coefficient','wrong_gauge','wrong_state_key','nonfinite_coefficient')
    for case in cases:
        directory=Path(tempfile.mkdtemp(prefix=case+'_',dir=out))
        manifest=json.loads((source/'audit.json').read_text())
        for name in manifest['output_sha256']:shutil.copy2(source/name,directory/name)
        if case=='manifest_status': manifest['status']='unverified'
        elif case=='run_identity': manifest['run_payload_sha256']='0'*64
        elif case=='basis_identity': manifest['basis_payload_sha256']='0'*64
        else:
            name='projection_coefficients.csv';rr=rows(directory/name)
            if case=='unbound_Q_mutation':rr[0]['real']='0.1'
            elif case=='zero_index':rr[0]['source_index']='0'
            elif case=='negative_index':rr[0]['source_index']='-1'
            elif case=='duplicate_coefficient':rr.append(rr[0])
            elif case=='wrong_state_key':rr[0]['source_state_key']='wrong'
            elif case=='nonfinite_coefficient':rr[0]['real']='nan'
            elif case=='wrong_gauge':
                name='projected_states.csv';rr=rows(directory/name);rr[0]['source_eig_sha']='0'*64
            write_csv(directory/name,rr)
            # Exercise semantic gates separately from digest protection.
            if case!='unbound_Q_mutation':manifest['output_sha256'][name]=sha(directory/name)
        (directory/'audit.json').write_text(json.dumps(manifest))
        try:load_projections(directory,atlas)
        except (ValueError,KeyError,IndexError) as e:results.append(dict(case=case,rejected=True,reason=str(e)))
        else:raise AssertionError('bad bundle accepted '+case)
    result=dict(status='pass',negative_cases=results,script_sha=sha(__file__))
    (out/'result.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--atlas',required=True);p.add_argument('--source',required=True);p.add_argument('--output',required=True);a=p.parse_args();run(a.atlas,a.source,a.output)
