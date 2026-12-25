import csv,json,tomllib
from pathlib import Path
root=Path(__file__).resolve().parent
rows=list(csv.DictReader((root/'3067/job3067-scan.tsv').open(),delimiter='\t'))
first,last=rows[0],rows[-1]
elapsed=float(last['unix_time'])-float(first['unix_time'])
cpu=float(last['cpu_seconds'])-float(first['cpu_seconds'])
recent=next(r for r in rows if float(r['unix_time'])>=float(last['unix_time'])-900)
summary={'job3067':{'sample_epoch':float(last['unix_time']),'stage_wall_seconds':elapsed,
 'process_CPU_seconds':cpu,'average_busy_cores':cpu/elapsed,'percent_of_96_physical_cores':100*cpu/elapsed/96,
 'recent_15min_busy_cores':(float(last['cpu_seconds'])-float(recent['cpu_seconds']))/(float(last['unix_time'])-float(recent['unix_time'])),
 'observed_peak_process_GiB':max(float(r['hwm_kib']) for r in rows)/2**20,
 'scope':'N12 scan process since startup; excludes preceding N6 smoke and batch wrappers'},'experiments':{}}
for variant in ('tiled','alloc'):
    summary['experiments'][variant]={}
    for n in (8,10):
        data=json.loads((root/variant/f'N{n}/independent_comparison.json').read_text(encoding='utf-8-sig'))
        out={'status':data['status'],'phase_speedups':{},'eigensolver_aggregate':{}}
        for name,ratios in data['paired_speedups'].items():
            if name.startswith('eig_') or name in ('cold_prepare_all','warm_prepare_all','kk_candidate_action'):
                out['phase_speedups'][name]=ratios
        for direction in ('forward','reverse'):
            phases={k:v for k,v in data[direction]['timings'].items() if k.startswith('eig_')}
            a=sum(v['baseline_wall'] for v in phases.values());b=sum(v['candidate_wall'] for v in phases.values())
            out['eigensolver_aggregate'][direction]={'baseline_seconds':a,'candidate_seconds':b,'speedup':a/b,'wall_reduction_percent':100*(1-b/a)}
        out['maximum_original_H_residual']=max(s['maximum_original_H_residual'] for r in data['original_baseline_residual_checks'].values() for s in r.values())
        summary['experiments'][variant][str(n)]=out
bench=tomllib.loads((root/'3067/blas_benchmark.toml').read_text(encoding='utf-8'))
scores={}
for row in bench['measurements']:
    if row['kernel']=='OpMat_times_basis_columns':
        key=str(row['worker_threads']);scores[key]=scores.get(key,0)+row['median_wall_seconds']
summary['previous_N12_native_probe_summed_median_seconds']=scores
summary['previous_N12_selected_BLAS_threads']=bench['selected_threads']
(root/'summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
print(json.dumps(summary,indent=2))
