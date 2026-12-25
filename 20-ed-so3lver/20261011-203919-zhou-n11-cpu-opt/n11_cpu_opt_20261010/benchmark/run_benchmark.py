"""Allocation-only fresh-process N11 benchmark driver; never submits/stops jobs."""
from __future__ import annotations
import argparse,hashlib,json,os,subprocess,time,signal,tomllib
from pathlib import Path

def read_int(p,default=None):
    try:return int(Path(p).read_text().strip())
    except (OSError,ValueError):return default
def balanced_cpus(count):
    allowed=sorted(os.sched_getaffinity(0));groups={}
    for cpu in allowed:
        p=Path(f'/sys/devices/system/cpu/cpu{cpu}');nodes=list(p.glob('node[0-9]*'));node=int(nodes[0].name[4:]) if nodes else read_int(p/'topology/physical_package_id',0)
        core=(read_int(p/'topology/physical_package_id',0),read_int(p/'topology/core_id',cpu))
        groups.setdefault(node,{}).setdefault(core,[]).append(cpu)
    queues={}
    for node,cores in groups.items():
        ordered=[cores[k] for k in sorted(cores)];queues[node]=[siblings[level] for level in range(max(map(len,ordered))) for siblings in ordered if level<len(siblings)]
    selected=[]
    while len(selected)<count:
        for node in sorted(queues):
            if queues[node] and len(selected)<count:selected.append(queues[node].pop(0))
        if all(not x for x in queues.values()) and len(selected)<count:raise RuntimeError('Allocation has fewer CPUs than requested pool')
    physical={(read_int(Path(f'/sys/devices/system/cpu/cpu{cpu}/topology/physical_package_id')),read_int(Path(f'/sys/devices/system/cpu/cpu{cpu}/topology/core_id'))) for cpu in selected}
    if len(physical)!=len(selected):raise RuntimeError('Selected CPU pool contains SMT siblings; request distinct physical cores')
    return selected,sorted(groups)
def cgroup_path():
    lines=Path('/proc/self/cgroup').read_text().splitlines()
    for line in lines:
        if line.startswith('0::'):return dict(version=2,unified=str(Path('/sys/fs/cgroup')/line[3:].lstrip('/')))
    paths={}
    for line in lines:
        _,controllers,relative=line.split(':',2)
        if 'memory' in controllers.split(','):paths['memory']=str(Path('/sys/fs/cgroup/memory')/relative.lstrip('/'))
        if 'cpuacct' in controllers.split(','):
            for mount in ('cpu,cpuacct','cpuacct,cpu','cpuacct'):
                q=Path('/sys/fs/cgroup')/mount/relative.lstrip('/')
                if q.exists():paths['cpuacct']=str(q);break
    if 'memory' not in paths or 'cpuacct' not in paths:raise RuntimeError('Authenticated cgroup CPU and whole-job memory counters unavailable')
    return dict(version=1,**paths)
def cgroup_usage(p):
    if p['version']==2:
        q=Path(p['unified']);d={k:int(v) for k,v in (line.split() for line in (q/'cpu.stat').read_text().splitlines())};d['memory_current']=read_int(q/'memory.current');d['memory_peak']=read_int(q/'memory.peak')
    else:
        m,c=Path(p['memory']),Path(p['cpuacct']);ns=read_int(c/'cpuacct.usage');d=dict(usage_usec=None if ns is None else ns/1000,memory_current=read_int(m/'memory.usage_in_bytes'),memory_peak=read_int(m/'memory.max_usage_in_bytes'))
    if d.get('usage_usec') is None or d['memory_current'] is None:raise RuntimeError('Missing cgroup accounting; refusing unguarded benchmark')
    return d
def process_status(pid):
    try:
        d={line.split(':',1)[0]:line.split(':',1)[1].strip() for line in Path(f'/proc/{pid}/status').read_text().splitlines() if ':' in line}
        return {k:int(d.get(k,'0 kB').split()[0])*1024 for k in ('VmRSS','VmHWM')}
    except (OSError,ValueError):return {'VmRSS':0,'VmHWM':0}
def stop_group(process):
    try:os.killpg(process.pid,signal.SIGTERM)
    except ProcessLookupError:return process.wait()
    deadline=time.monotonic()+15
    while time.monotonic()<deadline:
        process.poll()
        try:os.killpg(process.pid,0)
        except ProcessLookupError:return process.wait()
        time.sleep(.1)
    try:os.killpg(process.pid,signal.SIGKILL)
    except ProcessLookupError:pass
    return process.wait(timeout=15)
def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--profile',type=Path,required=True);p.add_argument('--julia',required=True);p.add_argument('--project',required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--pool',type=int,default=256);p.add_argument('--allocated-physical-cores',type=int,default=256);p.add_argument('--mode',choices=['kernel','full'],default='full');p.add_argument('--pair',default='0:0');p.add_argument('--memory-limit-gib',type=float,required=True);p.add_argument('--pilot',action='store_true');args=p.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Run only inside a root-managed compute allocation')
    if args.output.exists():raise RuntimeError('Refusing existing benchmark output')
    if args.pool<256 and not args.pilot:raise RuntimeError('Full N11 scaling requires the full 256-CPU pool')
    if args.allocated_physical_cores<args.pool:raise RuntimeError('Selected pool exceeds allocated physical cores')
    physical_profile=tomllib.loads(args.profile.read_text());N=physical_profile['N']
    if not args.pilot and N!=11:raise RuntimeError('Full performance gate requires real N11')
    cpus,nodes=balanced_cpus(args.pool);args.output.mkdir(parents=True);root=args.root.resolve();cg=cgroup_path();case_list=[('baseline',64,'forward'),('candidate',64,'forward'),('candidate',128,'forward'),('candidate',256,'forward'),('candidate',256,'reverse'),('candidate',128,'reverse'),('candidate',64,'reverse'),('baseline',64,'reverse')]
    if args.pilot:case_list=[('baseline',min(64,args.pool),'pilot'),('candidate',min(64,args.pool),'pilot')]
    a,b=map(int,args.pair.split(':'));cases=[];numactl=Path('/usr/bin/numactl');command_prefix=([str(numactl),'--interleave='+','.join(map(str,nodes)),'--physcpubind='+','.join(map(str,cpus))] if numactl.exists() else [])
    manifest=dict(schema='n11-balanced-benchmark-plan-v1',N=N,job_id=os.environ['SLURM_JOB_ID'],hostname=os.uname().nodename,cpu_pool=cpus,selected_distinct_physical_cores=len(cpus),allocated_physical_core_denominator=args.allocated_physical_cores,slurm_cpus_per_task=os.environ.get('SLURM_CPUS_PER_TASK'),numa_nodes=nodes,memory_policy='interleave_allocated_nodes' if command_prefix else 'OS_default_first_touch',mode=args.mode,pilot=args.pilot,pair=[a,b],case_order=case_list,profile_sha256=hashlib.sha256(args.profile.read_bytes()).hexdigest(),driver_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),cases=cases)
    (args.output/'plan.json').write_text(json.dumps(manifest,indent=2)+'\n')
    for ordinal,(impl,native,order) in enumerate(case_list,1):
        case_id=f'{ordinal:02d}_{impl}{native}_{order}';case=args.output/case_id;code=root/('reference/production/code' if impl=='baseline' else 'production/code');env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='32',OMP_NUM_THREADS='1',JULIA_EXCLUSIVE='0')
        cmd=command_prefix+['/usr/bin/time','-v','-o',str(args.output/(case_id+'.time')),args.julia,'--startup-file=no',f'--project={args.project}',f'--threads={args.pool}',str(root/'benchmark/run_case.jl'),str(code),str(args.profile),str(case),str(native),str(a),str(b),args.mode]
        before=cgroup_usage(cg);start=time.monotonic();rss_peak=0;group_peak=before.get('memory_current') or 0;memory_abort=False
        with (args.output/(case_id+'.log')).open('w') as log:
            process=subprocess.Popen(cmd,stdout=log,stderr=subprocess.STDOUT,env=env,start_new_session=True,preexec_fn=lambda:os.sched_setaffinity(0,set(cpus)))
            try:
                while process.poll() is None:
                    s=process_status(process.pid);rss_peak=max(rss_peak,s['VmRSS'],s['VmHWM']);usage=cgroup_usage(cg);group_peak=max(group_peak,usage.get('memory_current') or 0)
                    if group_peak>args.memory_limit_gib*2**30:
                        # Only this benchmark process group, never a Slurm job.
                        code_return=stop_group(process);memory_abort=True;break
                    time.sleep(.2)
                if not memory_abort:code_return=process.wait()
            except BaseException:
                stop_group(process)
                raise
        wall=time.monotonic()-start;after=cgroup_usage(cg);cpu_s=(after.get('usage_usec',0)-before.get('usage_usec',0))/1e6
        result=dict(case_id=case_id,implementation=impl,native_threads=native,order=order,command=cmd,exit_code=code_return,wall_s=wall,cgroup_cpu_core_seconds=cpu_s,mean_used_cores=cpu_s/wall,selected_pool_utilization=cpu_s/wall/len(cpus),allocated_physical_utilization=cpu_s/wall/args.allocated_physical_cores,sampled_job_memory_peak_bytes=group_peak,sampled_launcher_rss_peak_bytes=rss_peak,memory_limit_bytes=args.memory_limit_gib*2**30,memory_abort=memory_abort,cgroup=cg,cgroup_before=before,cgroup_after=after)
        cases.append(result);(args.output/'run_receipt.json').write_text(json.dumps(manifest,indent=2)+'\n')
        if code_return!=0 or memory_abort:raise RuntimeError(f'Benchmark case failed: {case_id}; retained all evidence')
    manifest['status']='completed_measurements_require_independent_physics_and_performance_gates';(args.output/'run_receipt.json').write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':main()
