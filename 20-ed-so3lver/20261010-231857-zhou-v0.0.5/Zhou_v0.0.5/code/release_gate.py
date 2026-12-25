"""Independent cross-process physics and elapsed-time gate before N12 tuning."""
import hashlib,json,math,sys,tomllib
from pathlib import Path
import numpy as np

ROOT=Path(sys.argv[1]).resolve()
N12_BASIS='470e0d7418e3238d1fdf23ee01f778a1617bf2890d32f6980e555aa792d1f777'
N12_RUN='7dc58101afb93de0a1ccc87d8fc01e6def1c81b4deaf2240c951a7a0a46c6b90'
def need(ok,text):
    if not ok:raise AssertionError(text)
def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()
def write(path,value):
    text=json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n'
    if path.exists():need(path.read_text()==text,'Refusing changed release receipt')
    else:path.write_text(text)
def vector(s):
    p=Path(s['vector_path']);n=int(s['vector_dimension'])
    need(n==int(s['dimension']) and p.stat().st_size==8*n,'Wrong selected-vector dimension')
    need(sha(p)==s['vector_sha256'],'Selected vector SHA mismatch')
    return np.memmap(p,mode='r',dtype='<f8',shape=(n,))
def overlap(a,b):
    x,y=vector(a),vector(b);need(x.shape==y.shape,'Basis dimensions differ')
    dot=nx=ny=0.
    for i in range(0,len(x),262144):
        xx=x[i:i+262144];yy=y[i:i+262144]
        dot+=float(xx@yy);nx+=float(xx@xx);ny+=float(yy@yy)
    need(abs(nx-1)<1e-7 and abs(ny-1)<1e-7,'Vector norms changed')
    value=abs(dot)/(nx*ny)**.5
    need(value>=1-1e-7,'Cross-configuration anchor overlap fails')
    return value
def validate(run,n,mode,code):
    need(run['status']=='passed' and run['N']==n and run['mode']==mode,'Wrong benchmark mode/status')
    need(not run['local_functional_test'],'Local functional tests cannot release production')
    need(run['code_sha256']==code,'Benchmark code differs from deployed code')
    need(len(run['points'])==3 and len(set(run['g_values']))==3,'Need three fresh g evaluations')
    need(run['g_values']==[.9437,.943651,.9447] and all(math.isfinite(g) and .90<=g<=1.12 for g in run['g_values']),'Unexpected benchmark couplings')
    need(len(run['point_wall_seconds'])==3 and all(math.isfinite(t) and t>0 for t in run['point_wall_seconds']),'Invalid point timings')
    need(math.isfinite(run['prepare_wall_seconds']) and run['prepare_wall_seconds']>0,'Invalid preparation timing')
    need(run['resources']['reserved_physical_cores']==96 and not run['resources']['guard_triggered'],'Resource/topology gate')
    need(all(w['exit_code']==0 for w in run['resources']['workers']),'Worker failed')
    need(run['cross_locked'] is not None,'Independent solver comparison missing')
    layout=run['layout'];roles={'all'} if mode=='single' else {'00','01'}
    need(set(layout)==roles and len(set(x for v in layout.values() for x in v))==96,'Physical-core partition mismatch')
    need(all(len(v)==(96 if mode=='single' else 48) for v in layout.values()),'Wrong worker core count')
    worker_map={w['role']:w for w in run['workers']}
    need(set(worker_map)==roles,'Worker role set differs')
    for p,g in zip(run['points'],run['g_values']):
        need(p['g']==g and set(p['targets'])=={'ground','current','stress'},'Point identity/coverage')
        for name,c2 in (('ground',0.),('current',3.),('stress',0.)):
            s=p['targets'][name]
            need(s['cache_hit'] is False,'Cached point is not a performance measurement')
            need(abs(s['c2']-c2)<=1e-5 and s['absolute_h_residual']<=1e-7 and s['absolute_c2_residual']<=1e-6,'Target residual/C2 gate')
            need(s['orthogonality_frobenius']<=1e-7 and s['returned']>=s['requested'],'Orthogonality/count gate')
            es=np.asarray(s['energies']);hs=np.asarray(s['H_residuals']);cs=np.asarray(s['C2_values']);cr=np.asarray(s['C2_residuals'])
            k=int(s['returned']);j=int(s['selected_index'])-1
            need(all(v.shape==(k,) and np.all(np.isfinite(v)) for v in (es,hs,cs,cr)),'Incomplete/nonfinite window diagnostics')
            need(np.all(hs>=0) and hs.max()<=1e-7 and s['reported_converged']>=s['requested'],'Unconverged returned window')
            need(np.all(np.diff(es)>=0) and 0<=j<k and (j<k-1 or k==s['dimension']),'Wrong target index or terminal target')
            need(np.all(cr>=0) and cr[:j+1].max()<=1e-6 and np.max(np.abs(cs[:j+1]-np.rint(cs[:j+1])))<=1e-5,'Unresolved lower Casimir states')
            ids=np.where((np.abs(cs-c2)<=1e-5)&(cr<=1e-6))[0]
            need(len(ids)>0 and ids[0]==j and abs(es[j]-s['energy'])<1e-10 and abs(cs[j]-s['c2'])<1e-10,'Not the lowest target-C2 state')
            need(s['returned']==s['dimension'] or s['boundary_gap']>1e-6,'Window not closed')
            vp=Path(s['vector_path']);vm=tomllib.loads((vp.parent/'vector.toml').read_text())
            role='all' if mode=='single' else '01' if name=='current' else '00'
            worker=worker_map[role]
            expected={'N':n,'g':g,'role':role,'target':name,'solver':'ordinary','revision':'bench','dtype':'<f8',
                      'source_fingerprint':run['source_fingerprint'],'worker_fingerprint':worker['worker_fingerprint']}
            need(all(vm.get(k)==v for k,v in expected.items()),'Raw vector origin mismatch')
            need(vm['dimension']==s['dimension'] and vm['vector_sha256']==s['vector_sha256'] and vm['energy']==s['energy'],'Raw vector metadata mismatch')
            need(vm['payload_sha256']==s['checkpoint_sha256']==sha(vp.parent/'payload.jls'),'Selected-state payload SHA mismatch')
        e=p['targets'];need(e['current']['energy']>e['ground']['energy'],'Nonpositive current gap')
        F=2*(e['stress']['energy']-e['ground']['energy'])/(e['current']['energy']-e['ground']['energy'])-3
        need(abs(F-p['F'])<1e-12,'Root-function replay mismatch')
    need(math.isclose(run['warm_evaluate_wall_seconds'],sum(run['point_wall_seconds'][1:]),rel_tol=1e-12),'Warm time mismatch')
    need(math.isclose(run['comparable_prepare_plus_evaluations_seconds'],run['prepare_wall_seconds']+sum(run['point_wall_seconds']),rel_tol=1e-12),'Full timing mismatch')

def main():
    code={n:sha(ROOT/'code'/n) for n in ('coordinator.py','launch_worker.py','sector_worker.jl')}
    benchmark={'abba':True,'same_node':True};configs=None;evidence={};hostname=None
    for n in (8,10):
        runs={r:json.loads((ROOT/f'results/benchmark/N{n}/{r}/summary.json').read_text()) for r in ('A1','B1','B2','A2')}
        for r,d in runs.items():validate(d,n,'single' if r.startswith('A') else 'parallel',code)
        for d in runs.values():
            if hostname is None:hostname=d['hostname']
            need(d['hostname']==hostname and hostname in ('xeon8488c-1536-0','xeon8488c-1536-0.cluster.home.arpa'),'Benchmark hardware host differs')
        for key in ('basis_sha256','source_fingerprint','g_values'):
            need(all(d[key]==runs['A1'][key] for d in runs.values()),f'Unmatched source {key}')
        for r in ('B1','B2'):
            cfg={w['role']:w['configuration'] for w in runs[r]['workers']}
            if configs is None:configs=cfg
            need(cfg==configs,'Parallel policy differs across repetitions/sizes')
        comparisons=[]
        for a,b in (('A1','B1'),('A2','B2')):
            A,B=runs[a],runs[b];points=[]
            for pa,pb in zip(A['points'],B['points']):
                row={'g':pa['g'],'targets':{}}
                for target in ('ground','current','stress'):
                    x,y=pa['targets'][target],pb['targets'][target]
                    need(abs(x['energy']-y['energy'])<=1e-6,'Cross-configuration energy mismatch')
                    k=min(len(x['energies']),len(y['energies']))
                    need(max(abs(a-b) for a,b in zip(x['energies'][:k],y['energies'][:k]))<=1e-6,'Common low-energy spectrum differs')
                    for k in ('requested','seed','active_dimension'):
                        need(x[k]==y[k],f'Mismatched eigensolver policy: {k}')
                    row['targets'][target]={'energy_difference':abs(x['energy']-y['energy']),'overlap':overlap(x,y)}
                points.append(row)
            comparisons.append({'baseline':a,'candidate':b,'points':points,
                'warm_speedup':A['warm_evaluate_wall_seconds']/B['warm_evaluate_wall_seconds'],
                'workflow_speedup':A['comparable_prepare_plus_evaluations_seconds']/B['comparable_prepare_plus_evaluations_seconds']})
        warm=[p['warm_speedup'] for p in comparisons];total=[p['workflow_speedup']>=1 for p in comparisons]
        benchmark[f'N{n}']={'accepted':True,'warm_speedup_pairs':warm,'workflow_no_regression_pairs':total}
        evidence[f'N{n}']={'comparisons':comparisons,'summary_sha256':{r:sha(ROOT/f'results/benchmark/N{n}/{r}/summary.json') for r in runs}}
    write(ROOT/'results/benchmark_verification.json',{'status':'numerical_pass','code_sha256':code,'benchmark':benchmark,'evidence':evidence})
    need(all(r>=1.05 for r in benchmark['N10']['warm_speedup_pairs']) and benchmark['N10']['workflow_no_regression_pairs']==[True,True],
         'Parallel candidate has not demonstrated paired N10 warm gain plus total nonregression')
    # The production basis has its own identity; benchmark N8/N10 basis identities are never reused for N12.
    need((ROOT/'inputs/N12/segment_spaces.ckpt/sha256.txt').read_text().strip()==N12_BASIS,'Wrong N12 source sidecar')
    need(sha(ROOT/'inputs/N12/run.ckpt/payload.jls')==N12_RUN,'Wrong N12 run identity')
    result={'schema':'zhou-v005-release-v1','status':'accepted','selected_mode':'parallel','code_sha256':code,
        'deployment_manifest_sha256':sha(ROOT/'deployment.sha256'),
        'sources':{'package_sha256':'673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1','comp_sha256':'93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600','solver_sha256':'7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad','basis_package_sha256':'5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b'},
        'runtime_policy':{'reserved_physical_cores':96,'sockets':2,'cores_per_socket':48},'approved_hostname':hostname,'benchmark':benchmark,
        'selected_worker_configs':configs,'approved_scan_sources':{'12':{'basis_sha256':N12_BASIS,'source_run_sha256':N12_RUN}},
        'evidence':evidence,'scope':'Two persistent socket-bound workers versus one process; timing includes geometry preparation and all three evaluations, not extra validation.'}
    write(ROOT/'results/release_profile.json',result)
    print(json.dumps({'status':'accepted','benchmark':benchmark}))

if __name__=='__main__':
    try:main()
    except BaseException as e:
        (ROOT/'results/release_failure.json').write_text(json.dumps({'status':'not_released','error':str(e)},indent=2)+'\n')
        raise
