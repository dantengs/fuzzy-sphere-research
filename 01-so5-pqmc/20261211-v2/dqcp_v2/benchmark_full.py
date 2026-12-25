"""Benchmark pCN plus implemented fixed-field observables for one lag."""
import argparse
import json
import os
import time
import numpy as np
from . import propagator,sampler,correlators,parallel


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chains',type=int,default=16);p.add_argument('--slices',type=int,default=100)
    p.add_argument('--repeats',type=int,default=3);p.add_argument('--sizes',type=int,nargs='+',default=[4,5,8])
    p.add_argument('--processes',type=int,default=0,help='also time chain workers, 0 skips')
    a=p.parse_args();records=[]
    if a.chains<1 or a.slices<4 or a.repeats<1 or a.processes<0:p.error('invalid counts')
    left=a.slices//2-1;right=a.slices-left;pairs=((left,right),)
    for n in a.sizes:
        engine=propagator.Strang2Sym(n,1.,.04)
        run=sampler.PCNSampler(engine,a.slices,300,'turn4bench',tuple(range(a.chains)),step=.1)
        timings=[]
        for _ in range(a.repeats):
            t=time.perf_counter();run.sweep();update=time.perf_counter()-t
            t=time.perf_counter();layers=np.array([engine.layer(run.fields[:,i,:]) for i in range(a.slices)]);rebuild=time.perf_counter()-t
            t=time.perf_counter();measured=correlators.measure_spin_all(layers,pairs,1.);measure=time.perf_counter()-t
            timings.append({'update_s':update,'rebuild_s':rebuild,'measure_s':measure,'total_s':update+rebuild+measure})
        record={'N':n,'batch_timings':timings,'median_total_s':float(np.median([x['total_s'] for x in timings])),
                'channels':list(measured['spin_channels'][0]['two_point']),
                'scope':measured['scope'],'status':measured['status']}
        if a.processes:
            t=time.perf_counter()
            run2=parallel.run_singlet_chains(n=n,g=1.,dt=.04,slices=a.slices,chain_ids=tuple(range(a.chains)),
                    root_seed=300,task_id='turn4_parallel',pairs=pairs,block_length=1,step=.1,
                    processes=a.processes,all_channels=True)
            record['parallel_sweep_mean_s']=(time.perf_counter()-t)/3
            record['parallel_scope']='three sweeps including spawn and setup; one chain per task'
            record['parallel_status']=run2['status']
        records.append(record)
    print(json.dumps({'logical_cpus':os.cpu_count(),'chains':a.chains,'slices':a.slices,'dt':.04,
        'theta':a.slices*.04,'pair_indices':pairs,'repeats':a.repeats,
        'threads':{k:os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')},
        'limitations':'one pair; M=0 spin channels; no anchor grid, statistical precision or certification',
        'results':records},indent=2))


if __name__=='__main__':main()
