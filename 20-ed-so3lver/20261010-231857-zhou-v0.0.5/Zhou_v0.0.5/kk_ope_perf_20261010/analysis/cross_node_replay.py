"""Full-array same-policy comparison between the two benchmark hosts."""
import json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
from compare_share import Run,certify,diff,need,sha,CHUNK

def cross_pair(a,b):
    common=('N','g','mode','package_sha','comp_sha','segment_sha','basis_sha','source_run_sha','julia_version','julia_threads','native_threads','blas_threads','action_threads','random_count','script_sha','generator_sha','projection_targets','machine','architecture','blas_config')
    for key in common:need(a.i[key]==b.i[key],'Cross-node configuration mismatch '+key)
    need(a.i['mode']=='shared' and set(a.spec)==set(b.spec),'Cross-node workload mismatch')
    inputs={k:{'identical_sha':a.spec[k]['sha256']==b.spec[k]['sha256'],'scaled_difference':diff(a[k],b[k])}
            for k in ('X0','X1','projection_basis0','projection_basis1')}
    need(all(v['scaled_difference']<=2e-14 for v in inputs.values()),'Non-equivalent cross-node inputs')
    err=max(diff(a[k],b[k]) for k in a.spec);need(err<=1e-10,'Cross-node physical arrays differ')
    cancellation={}
    for tag in ('cold','warm'):
        for direction in ('01','10'):
            aa=[a[f'{tag}_{direction}_Y{p}'] for p in (1,2)];bb=[b[f'{tag}_{direction}_Y{p}'] for p in (1,2)]
            num=den=0.0
            for i in range(0,aa[0].shape[0],CHUNK):
                x=-831.8*aa[0][i:i+CHUNK]+842.4*aa[1][i:i+CHUNK]
                y=-831.8*bb[0][i:i+CHUNK]+842.4*bb[1][i:i+CHUNK]
                num+=float(np.sum((x-y)**2));den+=float(np.sum(x*x))
            value=(num/max(1.,den))**.5;need(value<=1e-10,'Cross-node cancellation stress failed')
            cancellation[tag+'_'+direction]=value
    def times(r,tag):
        ps=[p for p in r.r['phases'] if p['label'].startswith(tag+'_')]
        d={c:sum(p['wall_seconds'] for p in ps if c in p['label'] and 'cross_random' not in p['label'] and 'validation' not in p['label'])
           for c in ('terms_generation','BuildSegOperators','BuildCompOperator','action','projection','Gramdot')}
        d['matched_core_total']=sum(d.values());d['explicit_cleanup_GC']=sum(p['wall_seconds'] for p in ps if p['label'].endswith('_GC'))
        d['matched_core_plus_cleanup_GC']=d['matched_core_total']+d['explicit_cleanup_GC'];return d
    rates={}
    for tag in ('cold','warm'):
        x=times(a,tag);y=times(b,tag)
        rates[tag]={k:{'baseline_wall':x[k],'shared_wall':y[k],'speedup':x[k]/y[k] if y[k]>0 else None} for k in x}
    return dict(maximum_full_array_scaled_error=err,numerical_cancellation_stress=cancellation,timings=rates,
                hardware={'xeon_cpu_name':a.i['cpu_name'],'epyc_cpu_name':b.i['cpu_name']},input_equivalence=inputs)

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);rows=[]
    for n in (8,10):
        for node in ('epyc','xeon'):
            receipt=root/node/f'N{n}'/'ABBA.json'
            need(json.loads(receipt.read_text())['status']=='passed_full_array_SG_sharing_ABBA','Node ABBA not passed')
        for trial in ('B1','B2'):
            xeon=Run(root/'xeon'/f'N{n}'/trial);epyc=Run(root/'epyc'/f'N{n}'/trial)
            certify(xeon);certify(epyc)
            r=cross_pair(xeon,epyc)
            rows.append(dict(N=n,trial=trial,maximum_full_array_scaled_error=r['maximum_full_array_scaled_error'],
                cancellation_stress=r['numerical_cancellation_stress'],
                hardware=r['hardware'],input_equivalence=r['input_equivalence'],
                timings={tag:{cat:{'xeon_wall':v['baseline_wall'],'epyc_wall':v['shared_wall'],'xeon_over_epyc_speed_ratio':v['speedup']}
                             for cat,v in cats.items()} for tag,cats in r['timings'].items()},
                input_metadata_sha256={str(run.path):{f:sha(run.path/f) for f in ('identity.toml','arrays.toml','result.toml')} for run in (xeon,epyc)}))
    result=dict(status='passed_same_policy_cross_node_full_array_replay',rows=rows,
        scope='Both are shared-SG runs at the same64-core pool/native8/BLAS64/action64 policy. CPU-specific dispatch is part of the hardware comparison. No N12 performance claim.')
    need(not out.exists(),'No overwrite');out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],maximum_error=max(r['maximum_full_array_scaled_error'] for r in rows))))
if __name__=='__main__':main()
