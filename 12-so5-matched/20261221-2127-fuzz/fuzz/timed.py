import sys,resource,json,time,subprocess
t=time.monotonic()
p=subprocess.run(sys.argv[2:])
u=resource.getrusage(resource.RUSAGE_CHILDREN)
with open(sys.argv[1],"x") as f:
    json.dump(dict(wall_s=time.monotonic()-t,user_s=u.ru_utime,sys_s=u.ru_stime,rss_kib=u.ru_maxrss,status=p.returncode),f)
sys.exit(p.returncode)
