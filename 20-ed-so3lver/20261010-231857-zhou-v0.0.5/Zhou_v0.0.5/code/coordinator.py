"""Persistent, isolated sector workers; fixed-policy benchmarks and bounded g tuning.

No operator/eigenvector payload crosses RPC. Only small TOML/JSON receipts do.
Worker checkpoint caches remain on disk after controller failure or timeout.
"""
from __future__ import annotations
import argparse,hashlib,json,math,os,signal,socket,subprocess,sys,time,tomllib,uuid
from pathlib import Path
from launch_worker import topology,select_layout

HERE=Path(__file__).resolve().parent
PACKAGE='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'
COMP='93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600'
SOLVER='7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad'
BASIS_PACKAGE='5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b'
TARGETS={'ground':0.,'current':3.,'stress':0.}
ROLE_TARGETS={'all':set(TARGETS),'00':{'ground','stress'},'01':{'current'}}
ANCHORS12={'ground':15.356198897678741,'current':18.416864416605975,'stress':19.958677688921846}

def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda:stream.read(8*1024**2),b''):digest.update(chunk)
    return digest.hexdigest()
def atomic(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():
        if path.read_bytes()!=data:raise RuntimeError(f'Immutable receipt differs: {path}')
        return
    tmp=path.with_name(path.name+'.'+uuid.uuid4().hex+'.pending')
    try:tmp.write_bytes(data);os.replace(tmp,path)
    finally:
        if tmp.exists():tmp.unlink()
def save(path,obj):atomic(path,(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+'\n').encode())
def toml_request(data):
    def value(v):
        if isinstance(v,bool):return 'true' if v else 'false'
        if isinstance(v,int):return str(v)
        if isinstance(v,float):
            if not math.isfinite(v):raise ValueError('Nonfinite RPC number')
            return repr(v)
        if isinstance(v,str):return json.dumps(v,ensure_ascii=False)
        raise TypeError(type(v))
    return ''.join(f'{k} = {value(v)}\n' for k,v in sorted(data.items())).encode('utf-8')
def finite(x):return isinstance(x,(int,float)) and math.isfinite(x)

def validate_targets(targets):
    if set(targets)!=set(TARGETS):raise RuntimeError('Missing/duplicate aggregate targets')
    for name,c in TARGETS.items():
        s=targets[name]
        for key in ('energy','c2','absolute_h_residual','absolute_c2_residual','orthogonality_frobenius'):
            if not finite(s.get(key)):raise RuntimeError(f'Invalid target {name}.{key}')
        if abs(s['c2']-c)>1e-5 or not 0<=s['absolute_h_residual']<=1e-7 or not 0<=s['absolute_c2_residual']<=1e-6 or not 0<=s['orthogonality_frobenius']<=1e-7:
            raise RuntimeError(f'Physics gate failed for {name}')
        k,d=s['returned'],s['dimension']
        if not (1<=s['requested']<=k<=d) or s.get('reported_converged',-1)<s['requested']:raise RuntimeError('Insufficient/invalid state count')
        if k<d and (not finite(s.get('boundary_gap')) or s['boundary_gap']<=1e-6):raise RuntimeError('Unclosed eigenstate window')
        for field in ('energies','C2_values','H_residuals','C2_residuals'):
            if len(s.get(field,[]))!=k or any(not finite(v) for v in s[field]):raise RuntimeError('Nonfinite/missing diagnostic array')
        if s['energies']!=sorted(s['energies']) or any(not 0<=v<=1e-7 for v in s['H_residuals']) or any(v<0 for v in s['C2_residuals']):raise RuntimeError('All-state H residual/diagnostic gate failed')
        i=s.get('selected_index',0)
        if not 1<=i<=k or (i==k and k<d):raise RuntimeError('Selected anchor lacks an upper guard')
        if abs(s['energy']-s['energies'][i-1])>1e-12 or abs(s['c2']-s['C2_values'][i-1])>1e-12:raise RuntimeError('Anchor/index diagnostic mismatch')
        if any(s['C2_residuals'][j]>1e-6 or abs(s['C2_values'][j]-round(s['C2_values'][j]))>1e-5 for j in range(i)):
            raise RuntimeError('Unresolved lower Casimir state could hide the target')
    e0=targets['ground']['energy'];ej=targets['current']['energy'];et=targets['stress']['energy']
    if ej<=e0:raise RuntimeError('Nonpositive current gap')
    return 2*(et-e0)/(ej-e0)-3

def find_root(evaluate,start,*,bounds=(.90,1.12),maxpoints=16,ftol=1e-5,xtol=1e-4):
    """Pure bounded controller; every accepted best lies inside its current bracket."""
    lo,hi=bounds;points={}
    def record(g):
        g=float(g)
        if not lo<=g<=hi:raise RuntimeError('g outside authorized bounds')
        if g not in points:
            if len(points)>=maxpoints:raise RuntimeError('Distinct-g point budget exhausted')
            f=float(evaluate(g))
            if not math.isfinite(f):raise RuntimeError('Nonfinite root residual')
            points[g]=f
        return points[g]
    def brackets():
        gs=sorted(points)
        return [(a,b) for a,b in zip(gs,gs[1:]) if points[a]==0 or points[b]==0 or (points[a]<0)!=(points[b]<0)]
    record(start)
    trials=[]
    if abs(points[start])<=ftol:trials.extend((start-.49*xtol,start+.49*xtol))
    for step in (.005,.015,.035,.075):trials.extend((start-step,start+step))
    trials.extend((lo,hi))
    for g in trials:
        if brackets():break
        record(min(hi,max(lo,g)))
    options=brackets()
    if not options:raise RuntimeError('No signed bracket within bounds and point budget')
    a,b=min(options,key=lambda ab:ab[1]-ab[0])
    while True:
        best=min((g for g in points if a<=g<=b),key=lambda g:(abs(points[g]),g))
        if abs(points[best])<=ftol and b-a<=xtol:break
        if len(points)>=maxpoints:raise RuntimeError('Point budget exhausted before F AND width tolerances')
        if abs(points[best])<=ftol and b-a>xtol and len(points)<=maxpoints-2:
            left=max(a,best-.49*xtol);right=min(b,best+.49*xtol)
            record(left);record(right)
            if points[left]==0 or points[right]==0 or (points[left]<0)!=(points[right]<0):
                a,b=left,right;continue
        fa,fb=points[a],points[b]
        trial=(a*fb-b*fa)/(fb-fa) if fb!=fa else (a+b)/2
        margin=1e-6*(b-a);trial=min(b-margin,max(a+margin,trial))
        if trial in points or not a<trial<b:trial=(a+b)/2
        fp=record(trial)
        if fa==0 or fp==0 or (fa<0)!=(fp<0):b=trial
        else:a=trial
    others=[g for g in points if g!=best]
    if not others:raise RuntimeError('No distinct-g continuity point')
    neighbor=min(others,key=lambda g:(abs(g-best),g))
    return dict(g=best,F=points[best],bracket=[a,b],bracket_width=b-a,neighbor_g=neighbor,
                physical_points=len(points),points=[{'g':g,'F':points[g]} for g in sorted(points)])

def code_identity():return {name:sha(HERE/name) for name in ('coordinator.py','launch_worker.py','sector_worker.jl')}
def check_release(path,N,basis_sha,mode=None,source_run_sha=None):
    d=json.loads(Path(path).read_text(encoding='utf-8'))
    if d.get('schema')!='zhou-v005-release-v1' or d.get('status')!='accepted':raise RuntimeError('Release gate did not accept this candidate')
    if d.get('approved_hostname') not in (None,socket.gethostname()):raise RuntimeError('Current node differs from released benchmark node')
    if d.get('code_sha256')!=code_identity():raise RuntimeError('Release code fingerprints changed')
    expected=dict(package_sha256=PACKAGE,comp_sha256=COMP,solver_sha256=SOLVER,basis_package_sha256=BASIS_PACKAGE)
    if d.get('sources')!=expected:raise RuntimeError('Release source fingerprints changed')
    if d.get('runtime_policy')!={'reserved_physical_cores':96,'sockets':2,'cores_per_socket':48}:raise RuntimeError('Release topology policy mismatch')
    approved=d.get('approved_scan_sources',{}).get(str(N),{})
    if approved.get('basis_sha256')!=basis_sha:raise RuntimeError('This scan basis was not separately approved')
    if source_run_sha is None or approved.get('source_run_sha256')!=source_run_sha:raise RuntimeError('This scan run identity was not separately approved')
    bench=d.get('benchmark',{})
    if not bench.get('abba') or not bench.get('same_node'):raise RuntimeError('Unmatched benchmark release')
    if any(not bench.get(f'N{n}',{}).get('accepted') for n in (8,10)):raise RuntimeError('N8/N10 numerical gate missing')
    selected=d.get('selected_mode')
    if selected not in ('single','parallel') or mode not in (None,selected):raise RuntimeError('Requested mode differs from released selection')
    if selected=='parallel':
        ratios=bench['N10'].get('warm_speedup_pairs',[])
        total=bench['N10'].get('workflow_no_regression_pairs',[])
        if len(ratios)!=2 or any(not finite(x) or x<1.05 for x in ratios) or total!=[True,True]:
            raise RuntimeError('Parallel mode lacks paired N10 warm benefit and full-workflow nonregression')
    if set(d.get('selected_worker_configs',{}))!=({'all'} if selected=='single' else {'00','01'}):
        raise RuntimeError('Released worker configuration is missing')
    return selected,d

class Worker:
    def __init__(self,role,proc,folder,log):
        self.role,self.proc,self.folder,self.log=role,proc,folder,log
        self.ready=None;self.cpu=0.;self.rss=0;self.peak_rss=0;self.final_cpu=None
    def poll(self):
        if self.proc.returncode is not None:return self.proc.returncode
        if sys.platform.startswith('linux'):
            pid,status,usage=os.wait4(self.proc.pid,os.WNOHANG)
            if pid:
                self.proc.returncode=os.waitstatus_to_exitcode(status)
                self.final_cpu=usage.ru_utime+usage.ru_stime
        else:self.proc.poll()
        return self.proc.returncode

def linux_process_tree(pid):
    """RSS sums process address spaces (shared pages can be counted twice)."""
    seen=set();todo=[pid];rss=0;cpu=0.
    while todo:
        p=todo.pop()
        if p in seen:continue
        seen.add(p)
        try:
            status=Path(f'/proc/{p}/status').read_text()
            fields={r.split(':',1)[0]:r.split()[1] for r in status.splitlines() if r.startswith('VmRSS:')}
            rss+=int(fields.get('VmRSS',0))*1024
            st=Path(f'/proc/{p}/stat').read_text().rsplit(')',1)[1].split()
            cpu+=(int(st[11])+int(st[12]))/os.sysconf('SC_CLK_TCK')
            for children in Path(f'/proc/{p}/task').glob('*/children'):
                try:todo.extend(map(int,children.read_text().split()))
                except FileNotFoundError:pass
        except FileNotFoundError:continue
    return rss,cpu

def windows_process(pid):
    """Stdlib-only local functional-test sampling; production uses Linux trees."""
    import ctypes
    from ctypes import wintypes
    class Counters(ctypes.Structure):
        _fields_=[('cb',wintypes.DWORD),('faults',wintypes.DWORD)]+[(k,ctypes.c_size_t) for k in
            ('peak','working','peak_paged','paged','peak_nonpaged','nonpaged','pagefile','peak_pagefile')]
    kernel=ctypes.WinDLL('kernel32',use_last_error=True);psapi=ctypes.WinDLL('psapi',use_last_error=True)
    kernel.OpenProcess.argtypes=[wintypes.DWORD,wintypes.BOOL,wintypes.DWORD];kernel.OpenProcess.restype=wintypes.HANDLE
    kernel.CloseHandle.argtypes=[wintypes.HANDLE]
    kernel.GetProcessTimes.argtypes=[wintypes.HANDLE,*([ctypes.POINTER(ctypes.c_ulonglong)]*4)]
    psapi.GetProcessMemoryInfo.argtypes=[wintypes.HANDLE,ctypes.POINTER(Counters),wintypes.DWORD]
    handle=kernel.OpenProcess(0x0400|0x0010,False,pid)
    if not handle:
        if ctypes.get_last_error()==87:return 0,0.
        raise ctypes.WinError(ctypes.get_last_error())
    try:
        times=[ctypes.c_ulonglong() for _ in range(4)];mem=Counters();mem.cb=ctypes.sizeof(mem)
        if not kernel.GetProcessTimes(handle,*map(ctypes.byref,times)):raise ctypes.WinError(ctypes.get_last_error())
        if not psapi.GetProcessMemoryInfo(handle,ctypes.byref(mem),mem.cb):raise ctypes.WinError(ctypes.get_last_error())
        return mem.working,(times[2].value+times[3].value)/1e7
    finally:kernel.CloseHandle(handle)

class Controller:
    def __init__(self,args,mode,release=None):
        self.args=args;self.mode=mode;self.out=Path(args.output).resolve()
        source=Path(args.source_root).resolve()
        if self.out==source or self.out.is_relative_to(source):raise RuntimeError('Output must not modify the protected source tree')
        self.out.mkdir(parents=True,exist_ok=True)
        self.session=uuid.uuid4().hex;self.start=time.monotonic();self.workers=[];self.peak_rss=0;self.last_sample=0.
        self.resource_log=(self.out/f'resources_{self.session}.tsv').open('w',encoding='utf-8')
        self.resource_log.write('unix_time\trole\tpid\trss_bytes\tcpu_seconds\n')
        self.reserved=args.local_test_cores or 96;self.basis_sha=args.basis_sha256;self.run_sha=args.source_run_sha256
        self.identity=code_identity();self.points={};self.timings=[];self.guard_triggered=False;self.release=release
    def launch(self):
        a=self.args
        if a.local_test_cores:
            if a.N>8 or a.local_test_cores<2:raise RuntimeError('Local functional mode only supports N<=8 and >=2 cores')
            self.layout={'all':list(range(a.local_test_cores))} if self.mode=='single' else {'00':list(range(a.local_test_cores//2)),'01':list(range(a.local_test_cores//2,a.local_test_cores))}
        else:
            if not sys.platform.startswith('linux'):raise RuntimeError('Production affinity/guard requires Linux')
            self.layout=select_layout(self.mode,topology())
        for role,cpus in self.layout.items():
            folder=self.out/'rpc'/self.session/role;folder.mkdir(parents=True)
            env=os.environ.copy();env['ZHOU_POINT_CACHE_ROOT']=str(self.out/'cache'/role)
            env['JULIA_NUM_THREADS']=str(len(cpus));env['OPENBLAS_NUM_THREADS']='1'
            command=[a.julia,'--startup-file=no',f'--threads={len(cpus)}',f'--project={a.project}',str(HERE/'sector_worker.jl'),
                     str(a.N),role,str(Path(a.source_root).resolve()),str(folder),str(Path(a.physics_dir).resolve()),str(len(cpus))]
            if a.local_test_cores:command.insert(2,'--compiled-modules=no')
            if not a.local_test_cores:
                command=[sys.executable,str(HERE/'launch_worker.py'),'--cpus',','.join(map(str,cpus)),
                         '--receipt',str(folder/'affinity.json'),'--',*command]
            log=(folder/'worker.log').open('wb')
            proc=subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,env=env,start_new_session=True)
            self.workers.append(Worker(role,proc,folder,log))
        deadline=time.monotonic()+a.ready_timeout
        while not all(w.ready for w in self.workers):
            self.health(deadline)
            for w in self.workers:
                p=w.folder/'ready.toml'
                if w.ready is None and p.exists():
                    r=tomllib.loads(p.read_text(encoding='utf-8'))
                    if r.get('role')!=w.role or r.get('N')!=a.N or r.get('pid')!=w.proc.pid or not r.get('session_id'):raise RuntimeError('Worker ready identity mismatch')
                    for key,value in (('package_sha',PACKAGE),('comp_sha',COMP),('locked_solver_sha',SOLVER),('basis_sha',self.basis_sha),('source_run_sha',self.run_sha)):
                        if r.get(key)!=value:raise RuntimeError(f'Worker ready {key} mismatch')
                    if not r.get('source_fingerprint') or not r.get('worker_fingerprint'):raise RuntimeError('Worker fingerprints absent')
                    if self.release and r.get('configuration')!=self.release['selected_worker_configs'][w.role]:raise RuntimeError('Worker thread/config policy differs from released profile')
                    w.ready=r
            time.sleep(.05)
        if len({w.ready['source_fingerprint'] for w in self.workers})!=1:raise RuntimeError('Workers use different physical sources')
        self.prepare_wall=time.monotonic()-self.start
        save(self.out/f'launch_{self.session}.json',dict(N=a.N,mode=self.mode,session=self.session,basis_sha256=self.basis_sha,
            code_sha256=self.identity,workers=[w.ready for w in self.workers],layout=self.layout,reserved_physical_cores=self.reserved,
            local_functional_test=bool(a.local_test_cores),prepare_wall_seconds=self.prepare_wall))
    def health(self,deadline=None,allow_exit=False):
        now=time.monotonic()
        if now-self.start>self.args.total_timeout:raise TimeoutError('Controller total time limit')
        if deadline is not None and now>deadline:raise TimeoutError('Worker ready/RPC deadline')
        if now-self.last_sample>=.25:
            total=0
            for w in self.workers:
                if sys.platform.startswith('linux'):
                    w.rss,cpu=linux_process_tree(w.proc.pid);w.cpu=max(w.cpu,cpu)
                else:
                    try:
                        w.rss,cpu=windows_process(w.proc.pid);w.cpu=max(w.cpu,cpu)
                    except Exception:
                        if w.proc.poll() is None:raise
                        w.rss=0
                w.peak_rss=max(w.peak_rss,w.rss);total+=w.rss
                self.resource_log.write(f'{time.time():.6f}\t{w.role}\t{w.proc.pid}\t{w.rss}\t{w.cpu:.6f}\n')
            self.resource_log.flush();self.peak_rss=max(self.peak_rss,total);self.last_sample=now
            if total>self.args.rss_cap_gib*1024**3:
                self.guard_triggered=True;raise MemoryError('Aggregate worker-process-tree RSS guard exceeded')
        for w in self.workers:
            rc=w.poll()
            if rc is not None and (not allow_exit or rc!=0):raise RuntimeError(f'Worker {w.role} exited {rc}; checkpoints preserved')
    def rpc(self,command,**fields):
        began=time.monotonic();pending={};results={}
        for w in self.workers:
            request=dict(schema='zhou-sector-rpc-v1',id=uuid.uuid4().hex,session_id=w.ready['session_id'],role=w.role,N=self.args.N,command=command,**fields)
            raw=toml_request(request);atomic(w.folder/'requests'/(request['id']+'.toml'),raw)
            pending[w.role]=(w,request,hashlib.sha256(raw).hexdigest())
        deadline=began+self.args.eval_timeout
        while pending:
            # A successful shutdown may exit immediately after its atomic reply.
            self.health(deadline,allow_exit=command=='shutdown')
            for role,(w,req,digest) in list(pending.items()):
                file=w.folder/'replies'/(req['id']+'.toml')
                if not file.exists():
                    if w.poll() is not None:raise RuntimeError('Worker exited without RPC reply')
                    continue
                reply=tomllib.loads(file.read_text(encoding='utf-8'))
                expected=dict(schema='zhou-sector-rpc-v1',id=req['id'],session_id=req['session_id'],request_sha256=digest,role=role,N=self.args.N,
                              source_fingerprint=w.ready['source_fingerprint'],worker_fingerprint=w.ready['worker_fingerprint'])
                if any(reply.get(k)!=v for k,v in expected.items()):raise RuntimeError('Stale, mixed-source, or wrong-request reply rejected')
                if reply.get('status')!='ok':raise RuntimeError(f'Worker {role} rejected {command}: {reply.get("error",reply)}')
                results[role]=reply.get('result',{});del pending[role]
            if pending:time.sleep(.05)
        self.timings.append(dict(command=command,fields=fields,wall_seconds=time.monotonic()-began))
        return results
    def evaluate(self,g,solver='ordinary',revision='main'):
        replies=self.rpc('evaluate',g=float(g),solver=solver,revision=revision);targets={}
        for role,result in replies.items():
            if result.get('g')!=float(g) or result.get('solver')!=solver or result.get('revision','main')!=revision:raise RuntimeError('Wrong g/solver/revision in reply')
            ts=result.get('targets',{})
            if set(ts)!=ROLE_TARGETS[role] or set(ts)&set(targets):raise RuntimeError('Worker target coverage mismatch')
            targets.update(ts)
        f=validate_targets(targets)
        point=dict(g=float(g),F=f,solver=solver,revision=revision,targets=targets)
        self.points[(float(g),solver,revision)]=point
        save(self.out/'points'/f'{float(g).hex()}_{solver}_{revision}.json',point)
        return point
    def compare(self,g1,g2,solver1='ordinary',solver2='ordinary',revision1='main',revision2='main',energy_gate=False):
        replies=self.rpc('compare',g1=float(g1),g2=float(g2),solver1=solver1,solver2=solver2,revision1=revision1,revision2=revision2)
        overlaps={};differences={}
        for role,r in replies.items():
            if r.get('g1')!=float(g1) or r.get('g2')!=float(g2):raise RuntimeError('Wrong compared g values')
            if any(r.get(k)!=v for k,v in (('solver1',solver1),('solver2',solver2),('revision1',revision1),('revision2',revision2))):raise RuntimeError('Wrong solver/revision comparison')
            o=r.get('overlaps',{});d=r.get('energy_differences',{})
            if set(o)!=ROLE_TARGETS[role] or set(d)!=ROLE_TARGETS[role]:raise RuntimeError('Missing comparison targets')
            overlaps.update(o);differences.update(d)
        if any(not finite(v) or v<.95 or v>1+1e-7 for v in overlaps.values()):raise RuntimeError('Anchor continuity overlap below 0.95')
        if energy_gate and any(not finite(v) or abs(v)>1e-6 for v in differences.values()):raise RuntimeError('Independent solver anchor energy mismatch')
        return dict(overlaps=overlaps,energy_differences=differences)
    def stop(self,clean=True):
        if clean and self.workers and all(w.ready and w.poll() is None for w in self.workers):
            self.rpc('shutdown')
        end=time.monotonic()+(self.args.shutdown_timeout if clean else 20);forced=[]
        while any(w.poll() is None for w in self.workers) and time.monotonic()<end:
            if not clean:
                for w in self.workers:
                    if w.poll() is None:
                        if sys.platform.startswith('linux'):os.killpg(w.proc.pid,signal.SIGTERM)
                        else:w.proc.terminate()
            time.sleep(.1)
        for w in self.workers:
            if w.poll() is None:
                forced.append(w.role)
                if sys.platform.startswith('linux'):os.killpg(w.proc.pid,signal.SIGKILL)
                else:w.proc.kill()
                while w.poll() is None:time.sleep(.05)
            w.log.close()
        self.resource_log.close()
        if clean and (forced or any(w.proc.returncode!=0 for w in self.workers)):
            raise RuntimeError(f'Unclean worker shutdown: forced={forced}, exit_codes={[w.proc.returncode for w in self.workers]}')
    def resource_summary(self):
        elapsed=time.monotonic()-self.start
        rows=[dict(role=w.role,pid=w.proc.pid,cpu_seconds=w.final_cpu if w.final_cpu is not None else w.cpu,
                   cpu_measurement='wait4_process_total' if w.final_cpu is not None else 'last_sample_lower_bound',
                   peak_sampled_process_tree_RSS_bytes=w.peak_rss,exit_code=w.proc.returncode,
                   assigned_physical_cores=len(self.layout[w.role])) for w in self.workers]
        cpu=sum(w['cpu_seconds'] for w in rows)
        return dict(wall_seconds=elapsed,cpu_seconds=cpu,average_busy_cores=cpu/elapsed,
            reserved_physical_cores=self.reserved,average_percent_reserved_physical_cores=100*cpu/elapsed/self.reserved,
            peak_sampled_aggregate_RSS_bytes=self.peak_rss,RSS_scope=('sum of worker process trees; shared pages may be counted multiple times' if sys.platform.startswith('linux') else 'local functional test: worker main-process working sets; no descendant coverage'),
            rss_cap_GiB=self.args.rss_cap_gib,guard_triggered=self.guard_triggered,workers=rows)

def benchmark(c,args):
    gs=[float(x) for x in args.g_values.split(',')]
    if len(gs)!=3 or len(set(gs))!=3 or any(not .90<=g<=1.12 for g in gs):raise RuntimeError('Benchmark needs exactly three distinct bounded g values')
    points=[];durations=[]
    for g in gs:
        t=time.monotonic();point=c.evaluate(g,revision='bench');durations.append(time.monotonic()-t)
        if any(s.get('cache_hit') is not False for s in point['targets'].values()):raise RuntimeError('Cached or unspecified benchmark evaluation cannot measure solve throughput')
        points.append(point)
    continuity=[c.compare(a,b,revision1='bench',revision2='bench') for a,b in zip(gs,gs[1:])]
    cross=None
    if args.cross_locked:
        c.evaluate(gs[0],solver='locked',revision='bench_locked')
        cross=c.compare(gs[0],gs[0],solver2='locked',revision1='bench',revision2='bench_locked',energy_gate=True)
    return dict(schema='zhou-v005-benchmark-v1',status='passed',N=args.N,mode=c.mode,local_functional_test=bool(args.local_test_cores),
        hostname=socket.gethostname(),layout=c.layout,
        basis_sha256=c.basis_sha,code_sha256=c.identity,source_fingerprint=c.workers[0].ready['source_fingerprint'],
        workers=[w.ready for w in c.workers],prepare_wall_seconds=c.prepare_wall,
        first_evaluate_wall_seconds=durations[0],warm_evaluate_wall_seconds=sum(durations[1:]),
        all_evaluate_wall_seconds=sum(durations),comparable_prepare_plus_evaluations_seconds=c.prepare_wall+sum(durations),
        timing_definition='First of three points may include solver JIT; warm sums subsequent points. Full workflow sums worker preparation and all evaluations; comparison/cross-solver validation excluded.',
        point_wall_seconds=durations,g_values=gs,points=points,continuity=continuity,cross_locked=cross)

def scan(c,args,release):
    start=.9437 if args.N==10 else .9753477137817606
    initial=c.evaluate(start)
    if args.N==12 and any(abs(initial['targets'][k]['energy']-v)>1e-6 for k,v in ANCHORS12.items()):raise RuntimeError('N12 original frozen anchor mismatch')
    c.evaluate(start,'locked','locked_initial')
    initial_compare=c.compare(start,start,solver2='locked',revision2='locked_initial',energy_gate=True)
    def f(g):
        return c.points[(g,'ordinary','main')]['F'] if (g,'ordinary','main') in c.points else c.evaluate(g)['F']
    result=find_root(f,start,maxpoints=args.max_points)
    g=result['g'];neighbor=result['neighbor_g']
    continuity=c.compare(g,neighbor)
    # Independently seeded ordinary final check and repaired Locked check.
    final=c.evaluate(g,'ordinary','ordinary_final');c.evaluate(g,'locked','locked_final')
    fresh=c.compare(g,g,revision2='ordinary_final',energy_gate=True)
    final_compare=c.compare(g,g,solver2='locked',revision1='ordinary_final',revision2='locked_final',energy_gate=True)
    if abs(final['F'])>1e-5:raise RuntimeError('Independent final solve misses root tolerance')
    result['search_F']=result['F'];result['F']=final['F']
    result.update(schema='zhou-v005-selected-g-v1',status='finite_N_tuned_condition_validated',N=args.N,mode=c.mode,
        basis_sha256=c.basis_sha,code_sha256=c.identity,release_profile_sha256=sha(args.release_profile),
        source_fingerprint=c.workers[0].ready['source_fingerprint'],initial_comparison=initial_compare,
        final_comparison=final_compare,fresh_ordinary_comparison=fresh,distinct_g_continuity=continuity,final=final,
        claim='finite-N stress/current-gap matching only; not a CFT critical point',
        ground_scope='lowest C2=0 within s0_s0_L0; not certified global ground over all sectors')
    return result

def parser():
    p=argparse.ArgumentParser();p.add_argument('command',choices=('benchmark','scan'))
    for name in ('source-root','output','physics-dir','julia','project'):p.add_argument('--'+name,required=True)
    p.add_argument('--N',type=int,required=True);p.add_argument('--mode',choices=('single','parallel'))
    p.add_argument('--release-profile');p.add_argument('--g-values',default='.9437,.943651,.9447')
    p.add_argument('--cross-locked',action='store_true');p.add_argument('--local-test-cores',type=int,default=0)
    p.add_argument('--ready-timeout',type=float);p.add_argument('--eval-timeout',type=float,default=86400)
    p.add_argument('--shutdown-timeout',type=float,default=300)
    p.add_argument('--total-timeout',type=float,default=5*86400);p.add_argument('--rss-cap-gib',type=float,default=1350)
    p.add_argument('--max-points',type=int,default=16);return p
def main(argv=None):
    args=parser().parse_args(argv)
    if args.N not in (6,8,10,12) or not 2<=args.max_points<=16 or not 0<args.rss_cap_gib<=1350:raise ValueError('Invalid bounded configuration')
    args.ready_timeout=args.ready_timeout or (7200 if args.command=='benchmark' else 36*3600)
    args.basis_sha256=sha(Path(args.source_root)/'segment_spaces.ckpt'/'payload.jls')
    args.source_run_sha256=sha(Path(args.source_root)/'run.ckpt'/'payload.jls')
    release=None
    if args.command=='scan':
        if args.N not in (10,12) or args.local_test_cores or not args.release_profile:raise RuntimeError('Production scan requires N10/N12 approved release and topology')
        mode,release=check_release(args.release_profile,args.N,args.basis_sha256,args.mode,args.source_run_sha256)
    else:mode=args.mode or 'single'
    if args.command=='benchmark' and (Path(args.output)/'cache').exists():raise RuntimeError('Benchmark requires a fresh controller output/cache; use a new output directory')
    c=Controller(args,mode,release)
    def interrupted(sig,frame):raise InterruptedError(f'Controller signal {sig}')
    signal.signal(signal.SIGTERM,interrupted)
    try:
        c.launch();result=benchmark(c,args) if args.command=='benchmark' else scan(c,args,release)
        c.stop();result['resources']=c.resource_summary();result['rpc_timings']=c.timings
        save(c.out/('summary.json' if args.command=='benchmark' else 'selected_g.json'),result)
        print(json.dumps({'status':result['status'],'output':str(c.out),'mode':mode}));return 0
    except BaseException as e:
        try:c.stop(clean=False)
        finally:save(c.out/f'failure_{c.session}.json',dict(status='failed_closed',error=f'{type(e).__name__}: {e}',resources=c.resource_summary(),checkpoints_preserved=True))
        raise
if __name__=='__main__':raise SystemExit(main())
