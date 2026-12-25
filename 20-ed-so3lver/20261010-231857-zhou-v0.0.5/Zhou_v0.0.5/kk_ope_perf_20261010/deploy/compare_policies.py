"""Validate changed thread policies against a certified same-basis shared run."""
import json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
from compare_share import Run,certify,diff,need

def times(run):
    rows=[p for p in run.r['phases'] if p['label'].startswith('warm_')]
    categories={}
    for cat in ('terms_generation','BuildSegOperators','BuildCompOperator','action','projection','Gramdot'):
        selected=[p for p in rows if cat in p['label'] and 'cross_random' not in p['label'] and 'validation' not in p['label']]
        categories[cat]=sum(p['wall_seconds'] for p in selected)
    categories['compute_total']=sum(categories.values())
    categories['explicit_cleanup_GC']=sum(p['wall_seconds'] for p in rows if 'cleanup_GC' in p['label'] or 'between_pass_GC' in p['label'])
    categories['compute_plus_explicit_GC']=categories['compute_total']+categories['explicit_cleanup_GC']
    return categories

def main():
    ref=Run(sys.argv[1]);output=Path(sys.argv[2]);runs=[ref]+[Run(p) for p in sys.argv[3:]]
    keys=('N','g','package_sha','comp_sha','segment_sha','basis_sha','source_run_sha','julia_version','julia_threads','random_count','script_sha','generator_sha','projection_targets')
    rows=[]
    for run in runs:
        for key in keys:need(run.i[key]==ref.i[key],'Thread-test physical identity mismatch '+key)
        need(run.i['mode']=='shared','Thread sweep requires shared mode')
        checks=certify(run)
        need(set(run.spec)==set(ref.spec),'Different array coverage')
        error=max(diff(ref[k],run[k]) for k in ref.spec)
        need(error<=1e-10,'Thread policy changed physical arrays')
        cancellation_error=0.0
        for tag in ('cold','warm'):
            for direction in ('01','10'):
                aa=[ref[f'{tag}_{direction}_Y{p}'] for p in (1,2)]
                bb=[run[f'{tag}_{direction}_Y{p}'] for p in (1,2)]
                num=den=0.0
                for start in range(0,aa[0].shape[0],131072):
                    sl=slice(start,start+131072)
                    x=-831.7965187236872*aa[0][sl]+842.4090797466838*aa[1][sl]
                    y=-831.7965187236872*bb[0][sl]+842.4090797466838*bb[1][sl]
                    num+=float(np.sum((x-y)**2));den+=float(np.sum(x*x))
                cancellation_error=max(cancellation_error,(num/max(1.0,den))**.5)
        need(cancellation_error<=1e-10,'Thread policy changed cancellation-stress images')
        rows.append(dict(path=str(run.path),native=run.i['native_threads'],blas=run.i['blas_threads'],action=run.i['action_threads'],
            full_array_scaled_error=error,numerical_cancellation_stress_error=cancellation_error,
            warm=times(run),maximum_recorded_HWM_kib=max(p['hwm_after_kib'] for p in run.r['phases']),checks=checks))
    best=min(rows,key=lambda r:r['warm']['compute_plus_explicit_GC'])
    result=dict(status='passed_same_basis_thread_policy_comparison',N=ref.i['N'],rows=rows,best_observed_policy={k:best[k] for k in ('native','blas','action','path')},
        limits='Single fresh process per non-reference policy; cold and warm are distinct. Ranking is descriptive; close differences require repeat confirmation. No N12 speedup inference.')
    need(not output.exists(),'No overwrite')
    output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],N=result['N'],policies=len(rows),best=result['best_observed_policy'])))
if __name__=='__main__':main()
