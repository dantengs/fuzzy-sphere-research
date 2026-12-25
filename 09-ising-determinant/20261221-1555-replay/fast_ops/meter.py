"""Record whole-process resource use without exposing either solver's stream."""
import os, sys, time, json
label=sys.argv[1]
args=sys.argv[2:]
assert args[0].startswith('/')
path='usage/'+label+'.json'
os.makedirs('usage', mode=0o700, exist_ok=True)
assert not os.path.exists(path)
start=time.perf_counter_ns()
p=os.posix_spawn(args[0],args,os.environ)
child,s,u=os.wait4(p,0)
elapsed=(time.perf_counter_ns()-start)*1e-9
code=os.waitstatus_to_exitcode(s)
with open(path,'x') as out:
    json.dump(dict(status=code,wall_s=elapsed,user_s=u.ru_utime,sys_s=u.ru_stime,
                   host=os.uname().nodename,threads=int(os.environ.get("OMP_NUM_THREADS","1")),
                   maxrss_kib=u.ru_maxrss,argv=args,
                   affinity=sorted(os.sched_getaffinity(0))),out)
sys.exit(code if code>=0 else 128-code)
