"""Single-process, single-core WSL comparison; do not report speed for failed parity."""
import os
import sys
sys.dont_write_bytecode=True
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
import argparse
import ctypes as ct
import hashlib
import json
import platform
import statistics
import time
from pathlib import Path
from wrapper import HERE, Engine, library_path, np, replay_inputs
from reference import reference,compare
from scipy import __version__ as scipy_version
from scipy.linalg import expm,solve
from so5_sphere_qmc.resources import PhaseTimer


def environment():
    if os.environ.get('DQCP_AUDIT_NEW')=='1':raise RuntimeError('Benchmark the release library, not the allocation audit build')
    core=min(os.sched_getaffinity(0));os.sched_setaffinity(0,{core})
    eye=np.eye(4,dtype=complex);np.linalg.svd(eye);solve(eye,eye);expm(eye);np.dot(eye,eye)
    from wrapper import load_lib
    load_lib()
    maps=Path('/proc/self/maps').read_text().splitlines()
    libs=sorted({Path(line.split()[-1]).resolve() for line in maps if '/' in line and
                 any(token in line.split()[-1].lower() for token in ('openblas','libmkl','libblis','libblas.so','liblapack.so'))})
    cpp_lib=Path(library_path()).resolve()
    if cpp_lib not in libs:
        raise RuntimeError(f'C++ BLAS library {cpp_lib} not shared with Python process: {libs}')
    lib_threads={}
    for lib_path in libs:
        handle=ct.CDLL(str(lib_path))
        getter=None
        for symbol in ('scipy_openblas_get_num_threads64_','scipy_openblas_get_num_threads','openblas_get_num_threads'):
            if hasattr(handle,symbol):
                getter=getattr(handle,symbol);getter.restype=ct.c_int;break
        if getter is None or getter()!=1:
            raise RuntimeError(f'BLAS {lib_path} did not confirm single-thread execution (threads={None if getter is None else getter()})')
        lib_threads[str(lib_path)]=int(getter())
    cpu=next((line.split(':')[-1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if line.startswith('model name')),None)
    return dict(cpu=cpu,core=core,system=platform.platform(),python=sys.version,numpy=np.__version__,scipy=scipy_version,
                cpp_library=str(cpp_lib),loaded_libraries=lib_threads,threads=1,
                engine_sha256=hashlib.sha256((HERE/'libdqcp_cpu.so').read_bytes()).hexdigest())


def case(n,length,chains,method,bw,deep,repeat):
    g=1.;dt=.04;warmup=1 if deep else 0;sweeps=2 if deep else 1
    seed=8100+n;inputs=replay_inputs(n,g,dt,length,chains,warmup+sweeps,seed)
    lags=sorted({0,1,2,length//4,length//2}) if deep else [0,2]
    opts=dict(warmup=warmup,method=method,step=.15,bridge_weight=bw,tau_steps=lags,n_anchors=1)
    elapsed={'cpp':[],'python':[]};maxerr={}
    for trial in range(repeat):
        outputs={}
        for side in (('cpp','python') if trial%2==0 else ('python','cpp')):
            start=time.perf_counter()
            if side=='cpp':out=Engine(n,g,dt).run(*inputs,**opts)
            else:out=reference(n,g,dt,*inputs,**opts)
            elapsed[side].append(time.perf_counter()-start);outputs[side]=out
        errors=compare(outputs['cpp'],outputs['python'])
        for key,val in errors.items():maxerr[key]=max(maxerr.get(key,0.),val)
    from contextlib import contextmanager
    from unittest.mock import patch
    from so5_sphere_qmc.correlators import CorrelatorAccumulator
    class SweepTimer(PhaseTimer):
        boundary=None
        update=0.
        @contextmanager
        def phase(self,name):
            with super().phase(name):
                yield
            now=time.perf_counter()
            if name=='init':self.boundary=now
            elif name=='qr_left':
                self.update+=now-self.boundary
                self.boundary=now
    py_timer=SweepTimer()
    original=CorrelatorAccumulator.accumulate
    def timed_accumulate(accumulator,*args,**kwargs):
        original(accumulator,*args,**kwargs)
        py_timer.boundary=time.perf_counter()
    with patch.object(CorrelatorAccumulator,'accumulate',timed_accumulate):
        py=reference(n,g,dt,*inputs,timer=py_timer,**opts)
    cpp=outputs['cpp'];compare(cpp,py)
    phases=py_timer.to_dict();phase=lambda name: phases.get(name,{}).get('seconds',0.)
    update=py_timer.update
    pair=phase('correlator_greens')+phase('correlator_wick');pairs=len(cpp['pairs']);den=(warmup+sweeps)*length*chains
    return dict(seed=seed,g=g,theta=length*dt,dt=dt,warmup=warmup,sweeps=sweeps,tau_steps=lags,
                n_anchors=1,method=method,bridge_weight=bw,n=n,length=length,chains=chains,production_depth=deep,
                wall_seconds=elapsed,speedup=statistics.median(elapsed['python'])/statistics.median(elapsed['cpp']),
                phase_ms_slice_chain=dict(python=1000*update/den,cpp=1000*cpp['times'][0]/den),
                phase_ms_pair_chain=dict(python=1000*pair/(pairs*sweeps*chains),cpp=1000*cpp['times'][2]/(pairs*sweeps*chains)),
                python_phases=phases,cpp_phases=cpp['times'].tolist(),max_abs_errors=maxerr)


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--suite',choices=['smoke','all','depth','short'],default='all');parser.add_argument('--repeat',type=int,default=3)
    parser.add_argument('--output',default='benchmark_results.json',help='JSON filename inside cpp_cpu');args=parser.parse_args()
    if Path(args.output).name!=args.output or not args.output.endswith('.json'):parser.error('--output requires a local .json filename')
    if args.repeat<1:parser.error('--repeat must be positive')
    path=HERE/args.output;report={'status':'running','suite':args.suite,'repeat':args.repeat,'cases':[]}
    def save():
        tmp=path.with_suffix('.json.tmp');tmp.write_text(json.dumps(report,indent=2,allow_nan=False));tmp.replace(path)
    try:
        report['environment']=environment();jobs=[]
        if args.suite=='smoke':jobs=[(5,4,1,'pcn',.25,False)]
        if args.suite in ('all','short'):
            jobs.extend((n,4 if n==48 else 6,c,method,bw,False) for n in (5,8,12,16,24,32,48) for c in (1,4,8) for bw in (.25,0.) for method in ('pcn','mala'))
        if args.suite in ('all','depth'):
            jobs.extend((n,length,c,'pcn',.25,True) for n,length in [(5,130),(8,164),(12,200)] for c in (1,4,8))
        for job in jobs:
            print('Running',job,flush=True);report['current_case']=job;save();report['cases'].append(case(*job,args.repeat));save()
        report.pop('current_case',None);report['status']='passed';save()
    except Exception as exc:
        report.update(status='failed',error=repr(exc));save();raise

if __name__=='__main__':main()
