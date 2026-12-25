"""Create an import/cutover gate only from full real-N11 paired measurements."""
from __future__ import annotations
import argparse,hashlib,json,math,statistics,tomllib
from pathlib import Path

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def need(ok,msg):
    if not ok:raise ValueError(msg)
def tree(root):return hashlib.sha256('\n'.join(str(p.relative_to(root)).replace('\\','/')+':'+sha(p) for p in sorted(root.rglob('*.jl'))).encode()).hexdigest()
def dump_toml(data):
    def value(x):
        if isinstance(x,bool):return 'true' if x else 'false'
        if isinstance(x,str):return json.dumps(x)
        if isinstance(x,(list,tuple)):return '['+', '.join(value(y) for y in x)+']'
        if isinstance(x,(int,float)):return str(x)
        raise TypeError(type(x))
    lines=[]
    for k,v in data.items():
        if not isinstance(v,dict):lines.append(json.dumps(k)+' = '+value(v))
    for k,v in data.items():
        if isinstance(v,dict):
            lines.extend(['','['+json.dumps(k)+']'])
            lines.extend(json.dumps(a)+' = '+value(b) for a,b in v.items())
    return '\n'.join(lines)+'\n'
def main():
    p=argparse.ArgumentParser();p.add_argument('measurements',type=Path);p.add_argument('comparisons',type=Path);p.add_argument('scientific_acceptance',type=Path);p.add_argument('output',type=Path);p.add_argument('--candidate-code',type=Path,required=True);p.add_argument('--reference-code',type=Path,required=True);p.add_argument('--old-profile',type=Path,required=True);p.add_argument('--minimum-speedup',type=float,default=1.03);args=p.parse_args()
    need(not args.output.exists(),'Preserve existing gate');run=json.loads((args.measurements/'run_receipt.json').read_text());need(run.get('status')=='completed_measurements_require_independent_physics_and_performance_gates' and not run['pilot'] and run['mode']=='full' and run['N']==11,'Full actual N11 solver benchmark required')
    need(run['selected_distinct_physical_cores']==run['allocated_physical_core_denominator']==256,'Full distinct 256-core allocation required')
    need(run['pair']==[0,0],'Mandatory actual N11 pair00 full-solver case is missing')
    expected=[('baseline',64,'forward'),('candidate',64,'forward'),('candidate',128,'forward'),('candidate',256,'forward'),('candidate',256,'reverse'),('candidate',128,'reverse'),('candidate',64,'reverse'),('baseline',64,'reverse')]
    need([(r['implementation'],r['native_threads'],r['order']) for r in run['cases']]==expected,'Balanced forward/reverse case sequence')
    helper=args.candidate_code.parent.parent/'migration/CheckpointImport.jl';candidate=hashlib.sha256((tree(args.candidate_code)+'|import='+sha(helper)).encode()).hexdigest();reference=tree(args.reference_code)
    scientific=tomllib.loads(args.scientific_acceptance.read_text());need(scientific['status']=='passed' and scientific['candidate_code_sha256']==candidate,'Current release scientific acceptance')
    for field in ('N4_complete_equivalence','N6_complete_equivalence','source_gauge_KK_Q_Hmix_OPE_pass','readonly_shared_segments_pass'):need(scientific.get(field) is True,'Missing scientific gate '+field)
    reports={};baselines={};checks={}
    for r in run['cases']:
        case=args.measurements/r['case_id'];m=tomllib.loads((case/'measurement.toml').read_text());need(r['exit_code']==0 and not r['memory_abort'] and m['status']=='passed_kernel_and_solver_physics','Failed resource/physics case')
        need(m['N']==11 and m['g']==.9753477137817606 and [m['a'],m['b']]==run['pair'] and m['mode']=='full' and m['julia_threads']==256 and m['native_threads']==r['native_threads'],'Case physical/thread policy')
        need(m['code_sha']==(reference if r['implementation']=='baseline' else candidate),'Case source differs from release')
        need(len(m['kernel_repetitions'])>=3 and m['solver_converged']>=48 and m['solver_max_H_residual']<=1e-6 and m['solver_max_C2_residual']<=1e-6,'Case work/residual contract')
        reports[r['case_id']]=(r,m)
        if r['implementation']=='baseline':baselines[r['order']]=(r,m)
        checks['measurement_'+r['case_id']]=sha(case/'measurement.toml')
    candidates={}
    for r,m in reports.values():
        if r['implementation']=='baseline':continue
        proof=args.comparisons/(r['case_id']+'.toml');q=tomllib.loads(proof.read_text());b,bm=baselines[r['order']]
        need(q['status']=='numerical_benchmark_equivalence_pass' and q['mode']=='full' and q['solver']['verified'] is True,'Missing independent full-solver proof')
        need(q['reviewer_sha256']==sha(args.candidate_code.parent.parent/'review/compare_results.jl'),'Stale or different independent reviewer')
        need(Path(q['baseline_case']).name==b['case_id'] and Path(q['optimized_case']).name==r['case_id'],'Comparison pair identity')
        for label,caseid in [('baseline',b['case_id']),('optimized',r['case_id'])]:
            for name in ('measurements','solver'):need(q['input_payload_sha256'][label][name]==sha(args.measurements/caseid/(name+'.ckpt')/'payload.jls'),'Comparison bound to different arrays')
        checks['comparison_'+r['case_id']]=sha(proof)
        candidates.setdefault(r['native_threads'],[]).append(dict(order=r['order'],solver_speedup=bm['solver_wall_s']/m['solver_wall_s'],whole_case_speedup=b['wall_s']/r['wall_s'],kernel_speedup=statistics.median(x['kernel_wall_s'] for x in bm['kernel_repetitions'])/statistics.median(x['kernel_wall_s'] for x in m['kernel_repetitions']),peak_memory_bytes=r['sampled_job_memory_peak_bytes'],solver_callbacks=m['solver_callback_count'],solver_callback_wall_s=m['solver_callback_wall_s'],policy=m['execution_policy'],semantic=m['semantic_identity'],semantic_sha=m['semantic_sha256']))
    scores={n:dict(solver_geomean=math.prod(x['solver_speedup'] for x in rr)**.5,whole_case_geomean=math.prod(x['whole_case_speedup'] for x in rr)**.5,min_ordered_solver=min(x['solver_speedup'] for x in rr),min_ordered_whole=min(x['whole_case_speedup'] for x in rr)) for n,rr in candidates.items()}
    eligible=[n for n,s in scores.items() if s['solver_geomean']>=args.minimum_speedup and s['whole_case_geomean']>=args.minimum_speedup and s['min_ordered_solver']>1 and s['min_ordered_whole']>1]
    need(eligible,'No policy improves both paired full-solver and complete-case wall time; preserve old run')
    selected=max(eligible,key=lambda n:min(scores[n]['solver_geomean'],scores[n]['whole_case_geomean']));chosen=candidates[selected][0];sem=chosen['semantic'];need(scientific['semantic_sha256']==chosen['semantic_sha'],'Scientific acceptance physical contract differs')
    need(all(x['semantic_sha']==chosen['semantic_sha'] and x['semantic']==sem for rr in candidates.values() for x in rr),'Mixed benchmark semantics')
    old=tomllib.loads(args.old_profile.read_text());need(old['N']==sem['N'] and old['g']==sem['g'] and old['source_run_sha256']==sem['source_run_sha'] and old['basis_sha256']==sem['basis_sha'],'Old producer profile physical mismatch')
    gate=dict(schema='n11-cpu-opt-acceptance-v1',status='passed',checkpoint_reuse_authorized=True,candidate_code_sha256=candidate,semantic_sha256=chosen['semantic_sha'],source_run_sha256=sem['source_run_sha'],basis_sha256=sem['basis_sha'],accepted_producer_code_sha256=[reference],accepted_producer_profile_sha256=[sha(args.old_profile)],accepted_producer_runner_sha256=[sha(args.reference_code/f) for f in ('extend_targets.jl','run_kk.jl')],selected_action_threads=selected,minimum_speedup=args.minimum_speedup,solver_geomean_speedup=scores[selected]['solver_geomean'],whole_case_geomean_speedup=scores[selected]['whole_case_geomean'],benchmark_receipt_sha256=sha(args.measurements/'run_receipt.json'),scientific_acceptance_sha256=sha(args.scientific_acceptance),assessor_sha256=sha(__file__),selected_execution_policy=chosen['policy'],input_sha256=checks)
    gate.update(real_N11_full_solver_performance_pass=True,N4_N6_full_scientific_equivalence_pass=True,benchmark_receipt_path=str((args.measurements/'run_receipt.json').resolve()),scientific_acceptance_path=str(args.scientific_acceptance.resolve()))
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(dump_toml(gate));args.output.with_suffix('.details.json').write_text(json.dumps(dict(scores=scores,candidates=candidates,selected=selected),indent=2)+'\n');print(json.dumps(dict(status='passed',selected_action_threads=selected,scores=scores)))
if __name__=='__main__':main()
