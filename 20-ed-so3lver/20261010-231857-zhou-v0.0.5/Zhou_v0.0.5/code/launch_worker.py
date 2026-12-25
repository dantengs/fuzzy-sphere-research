"""Exec one Julia worker on explicitly selected physical cores (Linux only)."""
import argparse,json,os
from pathlib import Path

def topology(allowed=None,sysroot=Path('/sys/devices/system/cpu')):
    allowed=sorted(os.sched_getaffinity(0) if allowed is None else allowed)
    cores={}
    for cpu in allowed:
        p=sysroot/f'cpu{cpu}'/'topology'
        key=(int((p/'physical_package_id').read_text()),int((p/'core_id').read_text()))
        cores.setdefault(key,cpu)
    return cores

def select_layout(mode,cores):
    sockets=sorted({p for p,_ in cores})
    if len(cores)!=96 or len(sockets)!=2 or any(sum(p==s for p,_ in cores)!=48 for s in sockets):
        raise ValueError('Expected exactly two sockets with 48 allocated physical cores each')
    if mode=='single':return {'all':sorted(cores.values())}
    if mode!='parallel':raise ValueError('Unknown mode')
    return {role:sorted(cpu for (p,_),cpu in cores.items() if p==s) for role,s in zip(('00','01'),sockets)}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--cpus',required=True);ap.add_argument('--receipt',required=True)
    ap.add_argument('command',nargs=argparse.REMAINDER);args=ap.parse_args()
    command=args.command[1:] if args.command[:1]==['--'] else args.command
    cpus=[int(x) for x in args.cpus.split(',')]
    if not command or len(set(cpus))!=len(cpus):raise ValueError('Invalid command/CPU list')
    available=os.sched_getaffinity(0)
    if not set(cpus)<=available:raise ValueError('CPU list escapes Slurm/current affinity')
    mapping=topology(cpus)
    if len(mapping)!=len(cpus):raise ValueError('More than one SMT sibling selected for a physical core')
    os.sched_setaffinity(0,cpus)
    actual=sorted(os.sched_getaffinity(0))
    if actual!=sorted(cpus):raise RuntimeError('Affinity application failed')
    path=Path(args.receipt);path.parent.mkdir(parents=True,exist_ok=True)
    data={'pid':os.getpid(),'logical_cpus':actual,'physical_cores':len(mapping),
          'sockets':sorted({p for p,_ in mapping}),'one_SMT_thread_per_core':True}
    temp=path.with_suffix('.pending');temp.write_text(json.dumps(data,indent=2)+'\n');os.replace(temp,path)
    os.execvpe(command[0],command,os.environ)
if __name__=='__main__':main()
