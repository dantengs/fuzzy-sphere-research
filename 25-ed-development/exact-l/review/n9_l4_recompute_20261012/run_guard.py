"""Job-scoped CPU/RSS telemetry and bounded memory; never touches other jobs."""
import argparse,datetime,json,os,pathlib,resource,signal,subprocess,time
p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--cores',type=int,default=64);p.add_argument('--rss-gib',type=float,default=80);p.add_argument('command',nargs=argparse.REMAINDER);a=p.parse_args()
cmd=a.command[1:] if a.command and a.command[0]=='--' else a.command
out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
physical={}
for cpu in sorted(os.sched_getaffinity(0)):
    t=pathlib.Path('/sys/devices/system/cpu')/f'cpu{cpu}'/'topology'
    key=(int((t/'physical_package_id').read_text()),int((t/'core_id').read_text()))
    physical.setdefault(key,cpu)
if len(physical)!=a.cores:raise RuntimeError(f'expected {a.cores} physical cores, affinity has {len(physical)}')
representatives=set(physical.values());os.sched_setaffinity(0,representatives)
before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.monotonic();peak=0;reason=None
child=subprocess.Popen(cmd,start_new_session=True)
def stop(signum,*_):
    global reason
    reason=f'signal_{signum}'
    try:os.killpg(child.pid,signum)
    except ProcessLookupError:pass
for sig in (signal.SIGTERM,signal.SIGINT):signal.signal(sig,stop)
def snapshot():
    items={}
    for d in pathlib.Path('/proc').iterdir():
        if not d.name.isdigit():continue
        try:
            s=(d/'stat').read_text();fields=s[s.rfind(')')+2:].split();ppid=int(fields[1]);cpu=(int(fields[11])+int(fields[12]))/os.sysconf('SC_CLK_TCK')
            rss=int(fields[21])*os.sysconf('SC_PAGE_SIZE');items[int(d.name)]=(ppid,cpu,rss)
        except (OSError,ValueError,IndexError):continue
    live={child.pid};changed=True
    while changed:
        more={pid for pid,v in items.items() if v[0] in live};changed=not more<=live;live|=more
    return sum(items[x][1] for x in live if x in items),sum(items[x][2] for x in live if x in items),len(live)
with open(out/'samples.tsv','w',buffering=1) as f:
    f.write('elapsed_s\tcpu_s\trss_gib\tprocesses\n')
    while child.poll() is None:
        cpu,rss,n=snapshot();elapsed=time.monotonic()-start;peak=max(peak,rss)
        f.write(f'{elapsed:.3f}\t{cpu:.3f}\t{rss/2**30:.6f}\t{n}\n')
        (out/'latest.json').write_text(json.dumps(dict(elapsed_s=elapsed,cpu_s=cpu,rss_gib=rss/2**30,peak_sampled_rss_gib=peak/2**30,physical_cores=a.cores)))
        if rss>a.rss_gib*2**30:
            reason='RSS_guard_exceeded';stop(signal.SIGTERM)
            try:child.wait(timeout=10)
            except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL)
            reason='RSS_guard_exceeded';break
        time.sleep(2)
    rc=child.wait()
after=resource.getrusage(resource.RUSAGE_CHILDREN);elapsed=time.monotonic()-start
cpu=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime
summary=dict(exit_code=rc,stop_reason=reason,wall_s=elapsed,cpu_s=cpu,average_busy_cores=cpu/max(elapsed,1e-9),
    utilization_fraction=cpu/max(elapsed*a.cores,1e-9),physical_cores=a.cores,affinity_representatives=sorted(representatives),
    peak_sampled_tree_rss_gib=peak/2**30,max_child_rss_gib=after.ru_maxrss/2**20,rss_guard_gib=a.rss_gib,
    completed_at=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat())
(out/'final.json').write_text(json.dumps(summary,indent=2));print('RESOURCE_FINAL',json.dumps(summary),flush=True)
raise SystemExit(rc if rc>=0 else 128-rc)
