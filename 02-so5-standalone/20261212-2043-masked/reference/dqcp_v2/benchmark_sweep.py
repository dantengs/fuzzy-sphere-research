"""Reproducible whole-path pCN timing; no correlation measurements."""
import argparse
import json
import os
import time
import numpy as np
from .propagator import Strang2Sym
from .sampler import PCNSampler


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--chains',type=int,default=16)
    parser.add_argument('--slices',type=int,default=100)
    parser.add_argument('--sweeps',type=int,default=3)
    parser.add_argument('--dt',type=float,default=.04)
    parser.add_argument('--step',type=float,default=.1)
    parser.add_argument('--sizes',type=int,nargs='+',default=[4,5,8])
    args=parser.parse_args()
    if args.chains<1 or args.slices<1 or args.sweeps<1:parser.error('positive counts required')
    results=[]
    for n in args.sizes:
        p=Strang2Sym(n,1.,args.dt)
        sampler=PCNSampler(p,args.slices,700,'bench100',tuple(range(args.chains)),step=args.step)
        times=[];accept=[]
        for _ in range(args.sweeps):
            start=time.perf_counter();a=sampler.sweep();times.append(time.perf_counter()-start)
            accept.append(float(np.mean(a)))
        results.append({'N':n,'times_seconds':times,'median_seconds':float(np.median(times)),
                        'acceptance':accept,'status':sampler.status})
    print(json.dumps({'logical_cpus':os.cpu_count(),'threads':{k:os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')},
                      'chains':args.chains,'slices':args.slices,'dt':args.dt,'theta':args.slices*args.dt,
                      'g':1.,'step':args.step,'sweep':'one whole-path pCN proposal per chain',
                      'measurement':'none','results':results},indent=2))


if __name__=='__main__':main()
