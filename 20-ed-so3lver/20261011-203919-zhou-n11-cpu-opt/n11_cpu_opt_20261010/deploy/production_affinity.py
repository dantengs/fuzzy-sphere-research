import os,subprocess,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
from run_benchmark import balanced_cpus
cpus,nodes=balanced_cpus(256)
os.sched_setaffinity(0,set(cpus))
numactl=Path('/usr/bin/numactl')
command=([str(numactl),'--interleave='+','.join(map(str,nodes)),'--physcpubind='+','.join(map(str,cpus))] if numactl.exists() else [])+sys.argv[1:]
os.execvp(command[0],command)
