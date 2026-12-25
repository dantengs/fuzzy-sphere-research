"""Bounded per-N optimization, serial channel workers, hash-bound restart."""
import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import signal
import sys
import time
import tomllib
from objective import CHANNELS,BOUNDS,MIN_STEP,MAX_POINTS,best,boundary,key,next_batch,objective

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('o5_resource_controller',HERE.parent/'o5_v0.0.6/serial_controller.py')
core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)

def write_config(path,cfg):
    lines=[]
    for k,v in cfg.items():
        if k=='points':continue
        lines.append(f'{k} = '+(json.dumps(v) if isinstance(v,str) else str(v).lower()))
    for point in cfg['points']:
        lines.append('\n[[points]]')
        lines.extend(f'{k} = '+(json.dumps(v) if isinstance(v,str) else repr(v)) for k,v in point.items())
    data='\n'.join(lines)+'\n'
    if path.exists():
        if path.read_text(encoding='utf-8')!=data:raise ValueError('existing block config changed')
    else:path.write_text(data,encoding='utf-8',newline='\n')

def validate(report,cfg,expected_sources):
    data=tomllib.loads(report.read_text(encoding='utf-8'))
    side=Path(str(report)+'.sha256')
    if not side.exists() or side.read_text(encoding='utf-8').strip()!=core.sha_file(report):raise ValueError('worker receipt SHA mismatch')
    if data.get('status')!='complete' or data.get('config')!=cfg:raise ValueError('worker not complete or config mismatch')
    provenance=data.get('source_sha256',{})
    if not provenance:raise ValueError('worker source identity missing')
    worker_path=str((HERE/'worker.jl').resolve())
    if worker_path not in provenance:raise ValueError('worker source identity incomplete')
    for path,digest in provenance.items():
        if expected_sources.get(path)!=digest:raise ValueError('worker source identity differs')
    rows=data.get('points',[])
    if len(rows)!=len(cfg['points']):raise ValueError('missing candidate point')
    for row,point in zip(rows,cfg['points']):
        if any(row[k]!=point[k] for k in ('id','U1','h1')) or row.get('status')!='accepted':raise ValueError('candidate identity/status mismatch')
        es=row['energies']
        if len(es)!=cfg['count'] or not all(math.isfinite(x) for x in es):raise ValueError('invalid selected energies')
        for field,limit in (('max_H_residual',1e-8),('max_C2_residual',1e-6),('orthogonality',1e-8),('independent_energy_error',1e-8)):
            x=row[field]
            if not math.isfinite(x) or not 0<=x<limit:raise ValueError(f'failed certificate {field}')
        if not math.isfinite(row['span_min_singular_value']) or not 1-1e-7<=row['span_min_singular_value']<=1+1e-8:raise ValueError('independent target subspace mismatch')
        if row['method'] not in ('dense_exact_irrep','dual_block_certified'):raise ValueError('unvalidated solver')
    return data

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--threads',type=int,required=True)
    p.add_argument('--julia',required=True);p.add_argument('--project',required=True);p.add_argument('--output',required=True)
    p.add_argument('--memory-gib',type=float,required=True);p.add_argument('--seconds-per-block',type=float,default=86400)
    p.add_argument('--smoke',action='store_true');p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    if args.n not in range(5,11):p.error('N must be 5..10')
    if args.threads<1 or not math.isfinite(args.memory_gib) or args.memory_gib<=0 or not math.isfinite(args.seconds_per_block) or args.seconds_per_block<=0:p.error('invalid resource request')
    output=Path(args.output).resolve();output.mkdir(parents=True,exist_ok=True)
    def sources():
        result=core.source_snapshot(HERE.parent/'o5_v0.0.6',args.project)
        result.update({str(f.resolve()):core.sha_file(f) for f in sorted(HERE.iterdir()) if f.suffix in ('.py','.jl')})
        result[str((HERE/'dimensions.json').resolve())]=core.sha_file(HERE/'dimensions.json')
        return result
    snapshot=sources()
    dimensions=json.loads((HERE/'dimensions.json').read_text())['dimensions'][str(args.n)]
    identity={'n':args.n,'threads':args.threads,'source_sha256':snapshot,'bounds':BOUNDS,'minimum_steps':MIN_STEP,
              'max_points':MAX_POINTS,'primary':'single_N_Q_protected','smoke':args.smoke}
    fingerprint=core.json_hash(identity);manifest=output/'input_manifest.json';state_path=output/'fit_state.json'
    if manifest.exists():
        if not args.resume or json.loads(manifest.read_text())['fingerprint']!=fingerprint:raise ValueError('resume identity differs')
    else:core.atomic_json(manifest,{'fingerprint':fingerprint,'identity':identity})
    state={'status':'running','N':args.n,'rows':[],'batches':[],'fingerprint':fingerprint,'started_unix':time.time()}
    if state_path.exists():
        if not args.resume:raise ValueError('existing state requires resume')
        old=json.loads(state_path.read_text())
        if old['fingerprint']!=fingerprint:raise ValueError('state fingerprint differs')
        state['rows']=old['rows'];state['batches']=old['batches'];state['previous_started_unix']=old['started_unix']
    def checkpoint():state['updated_unix']=time.time();core.atomic_json(state_path,state)
    def unchanged():
        if sources()!=snapshot:raise ValueError('source changed during fit')
    def stopped(signum,frame):raise core.StopRequested(f'signal {signum}')
    signal.signal(signal.SIGTERM,stopped)
    try:
        # State JSON is an index, not scientific evidence. Revalidate every old
        # selected energy against its frozen per-channel receipt on --resume.
        all_ids=[k for batch in state['batches'] for k in batch['points']]
        if sorted(all_ids)!=sorted(r['id'] for r in state['rows']) or len(set(all_ids))!=len(all_ids):
            raise ValueError('saved batch/point index inconsistent')
        for oldrow in state['rows']:
            E={};error=0.
            for name,L,q1,q2,parity,c2,count in CHANNELS:
                proof=oldrow['proofs'][name];report=Path(proof['receipt'])
                core.below(report,output)
                if core.sha_file(report)!=proof['sha256']:raise ValueError('saved scientific receipt changed')
                cfg=tomllib.loads(Path(str(report).removesuffix('.result.toml')+'.toml').read_text(encoding='utf-8'))
                if (cfg['n'],cfg['threads'],cfg['L'],cfg['q1'],cfg['q2'],cfg['p'],cfg['c2'],cfg['count'])!=(args.n,args.threads,L,q1,q2,parity,c2,count):
                    raise ValueError('saved channel physics/config differs')
                data=validate(report,cfg,snapshot)
                matches=[r for r in data['points'] if r['id']==oldrow['id'] and r['U1']==oldrow['U1'] and r['h1']==oldrow['h1']]
                if len(matches)!=1:raise ValueError('saved point identity differs')
                r=matches[0]
                if name=='vacuum_S':E.update(vacuum=r['energies'][0],S=r['energies'][1])
                else:E[name]=r['energies'][0]
                error=max(error,r['max_H_residual'],r['independent_energy_error'])
            score=objective(E)
            if E!=oldrow['energies'] or score!=oldrow['objective']:raise ValueError('saved fit state was altered')
            from score_bound import score_error_bound
            bound=score_error_bound(E,error)
            if oldrow['score_resolution']!=10*bound or oldrow['score_error_bound']!=bound:raise ValueError('saved numerical resolution differs')
        affinity=core.establish_affinity(args.threads,args.n,require_epyc9755=True)
        state['affinity']=affinity;checkpoint()
        while True:
            points,search=next_batch(state['rows'])
            if args.smoke:
                points=[] if state['rows'] else [(0.197,-0.0985)]
                search={'reason':'smoke_only','converged_local':False,'boundary':False}
            if not points:break
            index=len(state['batches']);batch=output/f'batch_{index:03d}';batch.mkdir(exist_ok=True)
            state['active_batch']=index;state['search']=search;checkpoint()
            energies={key(point):{} for point in points};proofs={key(point):{} for point in points}
            error_bound={key(point):0. for point in points}
            for name,L,q1,q2,parity,c2,count in CHANNELS:
                unchanged()
                cfg={'n':args.n,'L':L,'q1':q1,'q2':q2,'p':parity,'c2':c2,'count':count,
                     'threads':args.threads,'workers':args.threads,'native_threads':args.threads,
                     'dense_limit':2500,'assembly_guard_gib':args.memory_gib,
                     'expected_dimension':dimensions[name],
                     'cache_dir':str(output/'cache'/name),
                     'points':[{'id':key(v),'U1':v[0],'h1':v[1]} for v in points]}
                config=batch/(name+'.toml');report=batch/(name+'.result.toml');accept=batch/(name+'.accepted.json')
                write_config(config,cfg)
                if accept.exists():
                    old=json.loads(accept.read_text())
                    if not old.get('accepted') or old['fingerprint']!=fingerprint or old['report_sha256']!=core.sha_file(report):raise ValueError('cached result changed')
                    result=validate(report,cfg,snapshot)
                else:
                    # An incomplete prior attempt gets a new receipt path. Completed
                    # channel evidence and immutable component caches stay in place.
                    attempt=0
                    while (batch/f'{name}.attempt{attempt}.resources.json').exists():attempt+=1
                    if report.exists():
                        report.rename(batch/f'{name}.incomplete{attempt}.toml')
                        side=Path(str(report)+'.sha256')
                        if side.exists():side.rename(batch/f'{name}.incomplete{attempt}.toml.sha256')
                    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS=str(args.threads),
                        JULIA_NUM_THREADS=str(args.threads),JULIA_PKG_PRECOMPILE_AUTO='0')
                    state['active_channel']=name;checkpoint()
                    cmd=[args.julia,'--startup-file=no','--compiled-modules=no',f'--threads={args.threads}',
                         f'--project={args.project}',str(HERE/'worker.jl'),str(config),str(report)]
                    telemetry=core.run_child(cmd,log_path=batch/f'{name}.attempt{attempt}.log',
                        telemetry_path=batch/f'{name}.attempt{attempt}.resources.json',seconds_limit=args.seconds_per_block,
                        memory_bytes=int(args.memory_gib*1024**3),physical_cores=args.threads,env=env,
                        affinity=affinity['selected_logical_cpus'])
                    if telemetry['status']!='complete':raise ValueError(f'{name}: {telemetry["status"]}')
                    unchanged();result=validate(report,cfg,snapshot)
                    core.atomic_json(accept,{'fingerprint':fingerprint,'report_sha256':core.sha_file(report),'accepted':True})
                for row in result['points']:
                    point_id=row['id'];es=row['energies']
                    if name=='vacuum_S':energies[point_id].update(vacuum=es[0],S=es[1])
                    else:energies[point_id][name]=es[0]
                    proofs[point_id][name]={'receipt':str(report),'sha256':core.sha_file(report),'method':row['method']}
                    error_bound[point_id]=max(error_bound[point_id],row['max_H_residual'],row['independent_energy_error'])
            for u,h in points:
                point_id=key((u,h));E=energies[point_id];score=objective(E)
                from score_bound import score_error_bound
                bound=score_error_bound(E,error_bound[point_id])
                state['rows'].append({'id':point_id,'U1':u,'h1':h,'energies':E,'objective':score,'proofs':proofs[point_id],
                                      'score_error_bound':bound,'score_resolution':10*bound})
            state['batches'].append({'index':index,'points':[key(v) for v in points]});checkpoint()
        selected=next(r for r in state['rows'] if r['id']==search['selected_id']) if 'selected_id' in search else best(state['rows'])
        search.setdefault('boundary',boundary((selected['U1'],selected['h1'])))
        search.setdefault('converged_local',False)
        summary={'status':'complete' if search['converged_local'] else 'bounded_search_complete',
                 'N':args.n,'selected':selected,'search':search,'evaluated_points':len(state['rows']),
                 'all_points':state['rows'],'primary_objective':'single_N_Q_protected',
                 'cross_N_objective_used':False,'critical_cft_accepted':False,'production_coupling_changed':False,
                 'descendant_candidate_by_lowest_energy':True,'fingerprint':fingerprint}
        unchanged();core.atomic_json(output/'fit_summary.json',summary)
        state.update(status=summary['status'],active_channel=None,finished_unix=time.time());checkpoint()
        print(json.dumps({'N':args.n,'status':summary['status'],'selected':selected['id'],'search':search}))
    except BaseException as exc:
        state.update(status='failed',error=str(exc),finished_unix=time.time());checkpoint();raise

if __name__=='__main__':main()
