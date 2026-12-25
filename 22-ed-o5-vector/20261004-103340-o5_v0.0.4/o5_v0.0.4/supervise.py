"""Bound a single scaling worker by wall time, private memory and physical RAM.

Terminates only the Julia child created here. Checkpoints survive interruption;
supervisor status is authoritative when the child cannot run its finalizer.
"""
from pathlib import Path
import argparse,ctypes,hashlib,json,os,subprocess,time,uuid
from ctypes import wintypes as w
ROOT=Path(__file__).resolve().parent

class ProcessMemory(ctypes.Structure):
    _fields_=[('cb',w.DWORD),('faults',w.DWORD)]+[(n,ctypes.c_size_t) for n in
        ('peak_rss','rss','peak_paged','paged','peak_nonpaged','nonpaged','pagefile','peak_pagefile','private')]
class SystemMemory(ctypes.Structure):
    _fields_=[('length',w.DWORD),('load',w.DWORD)]+[(n,ctypes.c_ulonglong) for n in
        ('total','available','total_page','available_page','total_virtual','available_virtual','extended')]

def snapshot(child):
    p=ProcessMemory();p.cb=ctypes.sizeof(p)
    ok=ctypes.windll.psapi.GetProcessMemoryInfo(w.HANDLE(int(child._handle)),ctypes.byref(p),p.cb)
    if not ok: raise ctypes.WinError()
    s=SystemMemory();s.length=ctypes.sizeof(s)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s)):raise ctypes.WinError()
    return dict(rss_bytes=p.rss,peak_rss_bytes=p.peak_rss,private_bytes=p.private,
                peak_pagefile_bytes=p.peak_pagefile,host_available_bytes=s.available)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('n',type=int,choices=[6,8,9,10]);ap.add_argument('mode',choices=['spectrum','operator','basis'])
    ap.add_argument('--seconds',type=int,default=600);ap.add_argument('--memory-gib',type=float,default=24)
    args=ap.parse_args()
    import tomllib
    point=tomllib.loads((ROOT/'couplings.toml').read_text(encoding='utf8'))
    audit_file=ROOT/'coupling_audit.json'
    audit=json.loads(audit_file.read_text(encoding='utf8'))
    assert hashlib.sha256(audit_file.read_bytes()).hexdigest()==point['audit_sha256']
    assert audit['history_grid_tuned'] and point['history_grid_tuned']
    assert (point['U1'],point['h1'])==(.197,-.0985)
    assert audit['production_coupling']=={'U1':point['U1'],'h1':point['h1']}
    runtime=ROOT.parent/'o5_v0.0.2/runtime'
    out=ROOT/'results'/f'n{args.n}_{args.mode}.toml';out.parent.mkdir(exist_ok=True)
    env=os.environ.copy();cache=env.get('O5_JULIA_DEPOT_CACHE','E:/CodeXFiles/fuzzy sphere计算优化/.julia-depot')
    env.update(JULIA_DEPOT_PATH=';'.join([str(runtime/'depot'),cache]),JULIA_PKG_PRECOMPILE_AUTO='0',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='2')
    command=['E:/CodeXFiles/O5 vector model fuzzy sphere/.runtime/julia-1.11.7/bin/julia.exe',
        '--startup-file=no','--compiled-modules=no','--threads=8',f'--project={runtime}',
        str(ROOT/'scale_run.jl'),str(out),str(args.n),args.mode]
    start=time.monotonic();samples=[];status='running';child=None;code=None;failure=None
    run_id=str(uuid.uuid4())
    receipt=out.with_suffix('.supervisor.json')
    def persist():
        result=dict(status=status,exit_code=code,Norb=args.n,mode=args.mode,run_id=run_id,
            elapsed_seconds=time.monotonic()-start,wall_limit_seconds=args.seconds,memory_limit_gib=args.memory_gib,
            enforcement='one-second sampled soft guard plus peak RSS/pagefile; not an OS hard allocation cap',
            minimum_host_free_gib=8,command=command,samples=samples,error=failure,
            supervisor_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        tmp=receipt.with_suffix('.tmp');tmp.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
        tmp.replace(receipt)
        return result
    persist() # supersede any old successful receipt before starting a new run
    try:
        with out.with_suffix('.log').open('w',encoding='utf8') as log:
            child=subprocess.Popen(command,env=env,stdout=log,stderr=subprocess.STDOUT,creationflags=subprocess.CREATE_NO_WINDOW)
            while child.poll() is None:
                elapsed=time.monotonic()-start
                try: sample=snapshot(child)
                except OSError:
                    if child.poll() is not None:break
                    raise
                sample['seconds']=elapsed
                samples.append(sample)
                if elapsed>args.seconds:status='wall_limit'
                elif max(sample['peak_rss_bytes'],sample['private_bytes'],sample['peak_pagefile_bytes'])>args.memory_gib*2**30:status='memory_limit'
                elif sample['host_available_bytes']<8*2**30:status='host_free_memory_limit'
                if status!='running':child.kill();break
                time.sleep(1)
            code=child.wait()
        if status=='running':status='complete' if code==0 else 'failed'
        if status=='complete' and out.exists():
            import tomllib
            recorded=tomllib.loads(out.read_text(encoding='utf8'))
            if recorded.get('status')!='complete':status='incomplete_worker_receipt'
            if recorded.get('latest_memory',{}).get('peak_rss_bytes',0)>args.memory_gib*2**30:status='recorded_memory_limit'
    except BaseException as exc:
        status='interrupted' if isinstance(exc,KeyboardInterrupt) else 'supervisor_error'
        failure=repr(exc)
        if child is not None:
            if child.poll() is None:child.kill()
            code=child.wait()
    finally:
        result=persist()
    print(json.dumps({k:v for k,v in result.items() if k not in ('samples','command')},ensure_ascii=False),flush=True)
    return 0 if status=='complete' else 1

if __name__=='__main__':raise SystemExit(main())
