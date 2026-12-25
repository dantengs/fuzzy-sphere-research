#!/usr/bin/env python3
"""N6 file-RPC, cache-resume, revision and cross-role raw-vector functional checks."""
import os,sys,time,json,tomllib,hashlib,subprocess
from pathlib import Path
import numpy as np

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write_toml(path,d):
    text=''.join(f'{k} = '+(json.dumps(v) if isinstance(v,str) else str(v).lower())+'\n' for k,v in d.items())
    tmp=path.with_suffix('.pending');tmp.write_text(text,encoding="utf-8");tmp.replace(path)

def main(argv):
    if len(argv)!=6:raise SystemExit('worker_tests_rpc.py JULIA PROJECT SOURCE PHYSICS OUTPUT WORKER')
    julia,project,source,phys,out,worker=argv;out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    worker=Path(worker).resolve();processes=[];logs=[];counter=0
    def waitfile(p,proc,seconds=300):
        end=time.monotonic()+seconds
        while not p.exists():
            if proc.poll() is not None:raise RuntimeError(f'worker exited {proc.returncode}, waiting {p}')
            if time.monotonic()>end:raise TimeoutError(str(p))
            time.sleep(.1)
        return tomllib.loads(p.read_text(encoding="utf-8"))
    def launch(role,suffix,threads,cache=None):
        rpc=out/suffix;rpc.mkdir();log=(out/(suffix+'.log')).open('w');logs.append(log)
        env=os.environ.copy();env['ZHOU_POINT_CACHE_ROOT']=str(cache or out/('cache_'+role))
        env.update(ZHOU_BUILD_NATIVE='2',ZHOU_BUILD_BLAS='2',ZHOU_ACTION_THREADS='2')
        flags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0
        p=subprocess.Popen([julia,'--startup-file=no','--compiled-modules=no',f'--threads={threads}',f'--project={project}',str(worker),'6',role,source,str(rpc),phys,str(threads)],stdout=log,stderr=subprocess.STDOUT,env=env,creationflags=flags)
        processes.append(p);ready=waitfile(rpc/'ready.toml',p)
        assert ready['N']==6 and ready['role']==role and ready['status']=='ready'
        return p,rpc,ready
    def call(w,command,expect='ok',**kw):
        nonlocal counter
        p,rpc,r=w;counter+=1;id=f'r{counter:05}'
        req={'id':id,'session_id':r['session_id'],'role':r['role'],'N':6,'command':command,**kw}
        path=rpc/'requests'/f'{id}.toml';write_toml(path,req)
        reply=waitfile(rpc/'replies'/f'{id}.toml',p)
        assert reply['id']==id and reply['request_sha256']==sha(path)
        assert reply['session_id']==r['session_id'] and reply['worker_fingerprint']==r['worker_fingerprint'] and reply['source_fingerprint']==r['source_fingerprint']
        assert reply['status']==expect,reply
        return reply.get('result',reply)
    def stop(w):
        call(w,'shutdown');assert w[0].wait(timeout=30)==0
    report={'status':'running','worker_sha256':sha(worker)}
    try:
        a=launch('all','rpc_all',4)
        baseline=call(a,'evaluate',g=.9437,solver='ordinary')
        near=call(a,'evaluate',g=.9447,solver='ordinary')
        continuity=call(a,'compare',g1=.9437,g2=.9447)
        assert min(continuity['overlaps'].values())>.95
        locked=call(a,'evaluate',g=.9437,solver='locked')
        algorithms=call(a,'compare',g1=.9437,g2=.9437,solver1='ordinary',solver2='locked')
        assert max(algorithms['energy_differences'].values())<1e-6 and min(algorithms['overlaps'].values())>.95
        fresh=call(a,'evaluate',g=.9437,solver='ordinary',revision='ordinary_final')
        assert all(fresh['targets'][t]['seed']!=baseline['targets'][t]['seed'] for t in baseline['targets'])
        freshcheck=call(a,'compare',g1=.9437,g2=.9437,revision1='main',revision2='ordinary_final')
        assert max(freshcheck['energy_differences'].values())<1e-6 and min(freshcheck['overlaps'].values())>.95
        call(a,'evaluate',expect='error',g=.89)
        call(a,'evaluate',expect='error',g=.9437,session_id='stale-session')
        stop(a)
        b0=launch('00','rpc_00',2);b1=launch('01','rpc_01',2)
        assert a[2]['source_fingerprint']==b0[2]['source_fingerprint']==b1[2]['source_fingerprint']
        merged={**call(b0,'evaluate',g=.9437)['targets'],**call(b1,'evaluate',g=.9437)['targets']}
        cross={}
        for target,base in baseline['targets'].items():
            other=merged[target];assert sha(base['vector_path'])==base['vector_sha256'] and sha(other['vector_path'])==other['vector_sha256']
            x=np.memmap(base['vector_path'],dtype='<f8',mode='r');y=np.memmap(other['vector_path'],dtype='<f8',mode='r')
            overlap=abs(float(x@y))/(np.linalg.norm(x)*np.linalg.norm(y));de=abs(base['energy']-other['energy'])
            assert overlap>.999999 and de<1e-6
            assert Path(base['checkpoint_path'],'payload.jls').stat().st_size<65536,'JLS must not duplicate large vector'
            cross[target]={'overlap':float(overlap),'energy_difference':de,'dimension':len(x)}
        stop(b0);stop(b1)
        a2=launch('all','rpc_restart',4)
        cached=call(a2,'evaluate',g=.9437)
        assert all(v['cache_hit'] for v in cached['targets'].values())
        assert {t:v['vector_sha256'] for t,v in cached['targets'].items()}=={t:v['vector_sha256'] for t,v in baseline['targets'].items()}
        assert 'eig_' not in (a2[1]/'phases.toml').read_text(encoding="utf-8")
        stop(a2)
        report.update(status='passed',source_fingerprint=a[2]['source_fingerprint'],baseline=baseline,parallel_crosscheck=cross,continuity=continuity,ordinary_locked=algorithms,fresh_ordinary=freshcheck,resume_vector_bytes_unchanged=True,negative_out_of_range_and_stale_session_passed=True,large_vector_not_duplicated_in_JLS=True)
        (out/'worker_test_summary.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
        print(json.dumps({'status':'passed','cross_roles':cross,'min_nearby_overlap':min(continuity['overlaps'].values()),'worker_sha256':report['worker_sha256']}))
    finally:
        for p in processes:
            if p.poll() is None:p.terminate()
        for p in processes:
            try:p.wait(timeout=20)
            except subprocess.TimeoutExpired:p.kill()
        for log in logs:log.close()
if __name__=='__main__':main(sys.argv[1:])
