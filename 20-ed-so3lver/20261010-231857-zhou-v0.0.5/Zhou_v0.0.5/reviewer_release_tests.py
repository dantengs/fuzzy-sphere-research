"""Synthetic-only tests of the unmodified release_gate CLI.

No Julia worker runs here. Tiny synthetic vectors/receipts exercise acceptance
and rejection. The real pinned 635-byte N12 run header is copied only to test
its digest gate. Temporary release profiles are deleted; no physical result
or production authorization is created by this fixture test.
"""
import copy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import uuid
import numpy as np

ROOT=Path(__file__).resolve().parent
GATE=ROOT/'code/release_gate.py'
CODE=('coordinator.py','launch_worker.py','sector_worker.jl')
GS=[.9437,.943651,.9447]
N12_BASIS='470e0d7418e3238d1fdf23ee01f778a1617bf2890d32f6980e555aa792d1f777'

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def hashed(s):return hashlib.sha256(s.encode()).hexdigest()
def dump(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,indent=2)+'\n')
def toml(p,x):
    def v(z):
        if isinstance(z,bool):return str(z).lower()
        return json.dumps(z) if isinstance(z,(str,list)) else repr(z)
    p.write_text(''.join(f'{k} = {v(y)}\n' for k,y in x.items()))

def fixture(root,case):
    (root/'code').mkdir();(root/'results').mkdir()
    (root/'SYNTHETIC_FIXTURE_ONLY.txt').write_text('NOT PHYSICAL DATA. NOT A PRODUCTION RELEASE.\n')
    for name in CODE:shutil.copyfile(ROOT/'code'/name,root/'code'/name)
    code={name:sha(root/'code'/name) for name in CODE}
    base=root/'inputs/N12';(base/'segment_spaces.ckpt').mkdir(parents=True);(base/'run.ckpt').mkdir()
    (base/'segment_spaces.ckpt/sha256.txt').write_text(N12_BASIS+'\n')
    shutil.copyfile(ROOT/'receipts/reference_N12_run.jls',base/'run.ckpt/payload.jls')
    (root/'deployment.sha256').write_text('# SYNTHETIC FIXTURE MANIFEST; not deployable\n')
    runs={};vectors={}
    for n in (8,10):
        sf=hashed(f'SYNTHETIC source N{n}')
        for label in ('A1','B1','B2','A2'):
            mode='single' if label.startswith('A') else 'parallel'
            roles=['all'] if mode=='single' else ['00','01']
            layout={'all':list(range(96))} if mode=='single' else {'00':list(range(48)),'01':list(range(48,96))}
            workers=[]
            for role in roles:
                cfg={'role':role,'julia_threads':96 if role=='all' else 48,'build_native':8,
                     'build_blas':64 if role=='all' else 24,'action_blas':1,
                     'action_workers':({'ground':16,'current':64,'stress':32} if role=='all' else
                                       {'ground':16,'stress':32} if role=='00' else {'current':32}),
                     'initial_k':8,'maximum_k':24,'tolerance':1e-9,'maxiter':500,'row_cache_bytes':268435456}
                workers.append({'role':role,'configuration':cfg,'worker_fingerprint':hashed(sf+json.dumps(cfg,sort_keys=True))})
            wm={w['role']:w for w in workers}; points=[]
            for pi,g in enumerate(GS):
                targets={}
                for target,c2,delta in [('ground',0,0),('current',3,2),('stress',0,3)]:
                    role='all' if mode=='single' else '01' if target=='current' else '00'
                    en=n+delta-5*(g-GS[0]);d=root/f'raw/N{n}/{label}/{pi}/{target}';d.mkdir(parents=True)
                    vp=d/'vector.f64';np.array([1.,0.,0.,0.],dtype='<f8').tofile(vp)
                    payload=d/'payload.jls';payload.write_bytes(b'SYNTHETIC SELECTED VECTOR RECORD - NOT JULIA PHYSICS')
                    s=dict(energy=en,c2=float(c2),absolute_h_residual=0.,absolute_c2_residual=0.,
                        orthogonality_frobenius=0.,cache_hit=False,requested=2,returned=3,reported_converged=3,
                        dimension=4,boundary_gap=1.,selected_index=1,energies=[en,en+1,en+2],
                        H_residuals=[0.,0.,0.],C2_values=[float(c2),float(c2+2),float(c2+5)],C2_residuals=[0.,0.,0.],
                        vector_path=str(vp),vector_dimension=4,vector_sha256=sha(vp),checkpoint_sha256=sha(payload),
                        seed=20261006,active_dimension=4)
                    vm=dict(N=n,g=g,role=role,target=target,solver='ordinary',revision='bench',dtype='<f8',
                        source_fingerprint=sf,worker_fingerprint=wm[role]['worker_fingerprint'],dimension=4,
                        vector_sha256=s['vector_sha256'],energy=en,payload_sha256=s['checkpoint_sha256'])
                    targets[target]=s;vectors[(n,label,pi,target)]=(d,vm)
                p=dict(g=g,F=0.,solver='ordinary',revision='bench',targets=targets);points.append(p)
            durations=[10.,10.,10.] if mode=='single' else [8.,8.,8.]
            r=dict(status='passed',N=n,mode=mode,local_functional_test=False,code_sha256=code,
                hostname='xeon8488c-1536-0',layout=layout,workers=workers,basis_sha256=hashed(f'SYNTHETIC BASIS {n}'),
                source_fingerprint=sf,g_values=list(GS),points=points,prepare_wall_seconds=10. if mode=='single' else 8.,
                point_wall_seconds=durations,cross_locked={'overlaps':{'ground':1.,'current':1.,'stress':1.},
                    'energy_differences':{'ground':0.,'current':0.,'stress':0.}},
                resources={'reserved_physical_cores':96,'guard_triggered':False,'workers':[{'exit_code':0} for _ in roles]})
            runs[(n,label)]=r

    r=runs[(10,'B1')];s=r['points'][0]['targets']['ground'];d,vm=vectors[(10,'B1',0,'ground')]
    if case=='warm_regression':r['point_wall_seconds']=[8.,9.6,9.6]
    if case=='total_regression':r['prepare_wall_seconds']=100.
    if case=='N8_slow_allowed':
        for label in ('B1','B2'):runs[(8,label)]['point_wall_seconds']=[30.,30.,30.]
    if case=='cache':s['cache_hit']=True
    if case=='basis':r['basis_sha256']=hashed('WRONG BASIS')
    if case=='code':r['code_sha256']=dict(r['code_sha256'],**{'sector_worker.jl':'0'*64})
    if case=='raw_sha':(d/'vector.f64').write_bytes(b'corrupt')
    if case=='raw_norm':
        np.array([2.,0.,0.,0.],dtype='<f8').tofile(d/'vector.f64');s['vector_sha256']=sha(d/'vector.f64');vm['vector_sha256']=s['vector_sha256']
    if case=='raw_origin':vm['g']+=.001
    if case=='all_H_residual':s['H_residuals'][1]=1e-3
    if case=='boundary':s['boundary_gap']=0.
    if case=='lowest_C2':
        s['selected_index']=2;s['C2_values'][1]=s['c2'];s['energy']=s['energies'][1];vm['energy']=s['energy']
    if case=='host':r['hostname']='another-host'
    if case=='valid_fqdn':
        for rr in runs.values():rr['hostname']='xeon8488c-1536-0.cluster.home.arpa'
    if case=='layout':r['layout']['01']=r['layout']['00'].copy()
    if case=='N12_run':(base/'run.ckpt/payload.jls').write_bytes(b'SYNTHETIC WRONG RUN')
    if case=='worker_exit':r['resources']['workers'][0]['exit_code']=1
    if case=='cross_locked_missing':r['cross_locked']=None
    if case=='negative_times':
        for rr in runs.values():
            rr['point_wall_seconds']=[-10.,-10.,-10.] if rr['mode']=='single' else [-8.,-8.,-8.]
            rr['prepare_wall_seconds']=.1
    if case=='negative_gap':
        for (n,label),rr in runs.items():
            for pi,p in enumerate(rr['points']):
                q=p['targets']['current'];q['energy']=p['targets']['ground']['energy']-1
                q['energies']=[q['energy']+i for i in range(3)];vectors[(n,label,pi,'current')][1]['energy']=q['energy']
    if case=='out_of_bounds':
        for (n,label),rr in runs.items():
            rr['g_values'][0]=rr['points'][0]['g']=1.2
            for name in ('ground','current','stress'):vectors[(n,label,0,name)][1]['g']=1.2
    for (_,_,_,_), (path,meta) in vectors.items():toml(path/'vector.toml',meta)
    for (n,label),rr in runs.items():
        for p in rr['points']:
            t=p['targets'];p['F']=2*(t['stress']['energy']-t['ground']['energy'])/(t['current']['energy']-t['ground']['energy'])-3
        rr['warm_evaluate_wall_seconds']=sum(rr['point_wall_seconds'][1:])
        rr['comparable_prepare_plus_evaluations_seconds']=rr['prepare_wall_seconds']+sum(rr['point_wall_seconds'])
        dump(root/f'results/benchmark/N{n}/{label}/summary.json',rr)


def main():
    cases=['valid','valid_fqdn','N8_slow_allowed','warm_regression','total_regression','cache','basis','code','raw_sha','raw_norm',
           'raw_origin','all_H_residual','boundary','lowest_C2','host','layout','N12_run','worker_exit',
           'cross_locked_missing','negative_times','negative_gap','out_of_bounds']
    parent=(ROOT/'reviewer_fixtures').resolve();parent.mkdir(exist_ok=True)
    results=[];gate_sha_before=sha(GATE)
    for case in cases:
        path=parent/('release_'+uuid.uuid4().hex);path.mkdir()
        try:
            fixture(path,case)
            process=subprocess.run([sys.executable,str(GATE),str(path)],capture_output=True,text=True)
            accepted=process.returncode==0;expected=case in ('valid','valid_fqdn','N8_slow_allowed')
            row=dict(case=case,expected_acceptance=expected,accepted=accepted,passed=accepted==expected)
            if expected and not accepted:row['error']=process.stderr[-1400:]
            if case in ('warm_regression','total_regression'):
                row['numerical_receipt_preserved']=(path/'results/benchmark_verification.json').is_file()
                row['passed'] &= row['numerical_receipt_preserved']
            results.append(row)
        finally:
            resolved=path.resolve();assert resolved.parent==parent and resolved.name.startswith('release_') and not path.is_symlink()
            shutil.rmtree(resolved)
    assert sha(GATE)==gate_sha_before,'Release gate changed during fixture tests; rerun against frozen source'
    report=dict(status='PASS' if all(r['passed'] for r in results) else 'FAIL',
        scope='SYNTHETIC release schema/control-flow tests only; no physics or performance acceptance, no retained release profiles.',
        release_gate_sha256=sha(GATE),reference_N12_run_sha256=sha(ROOT/'receipts/reference_N12_run.jls'),
        reviewer_sha256=sha(__file__),fixtures_deleted=True,cases=results)
    dump(ROOT/'receipts/reviewer_release_tests.json',report);print(json.dumps(report,indent=2))
    return 0 if report['status']=='PASS' else 1

if __name__=='__main__':raise SystemExit(main())
