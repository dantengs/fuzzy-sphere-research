"""Bounded per-slice-pCN, two-bridge, multiplet measurement pilot."""
import argparse,json,time
from .parallel import run_singlet_chains

def main():
    p=argparse.ArgumentParser();p.add_argument('--chains',type=int,default=8);p.add_argument('--processes',type=int,default=8)
    p.add_argument('--slices',type=int,default=40);p.add_argument('--block',type=int,default=2);p.add_argument('--dense',action='store_true')
    a=p.parse_args()
    pairs=(tuple(sorted({p for lag in range(0,31,3) for start in (12,20)
                         for p in ((start,start+lag),(a.slices-start-lag,a.slices-start))})) if a.dense else
           tuple(sorted({p for lag in (0,4,8,12,16) for p in ((6,6+lag),(a.slices-6-lag,a.slices-6))})))
    rows=[]
    for n in (4,5):
        t=time.perf_counter();r=run_singlet_chains(n=n,g=1.,dt=.04,slices=a.slices,chain_ids=tuple(range(a.chains)),
           root_seed=601,task_id='turn6_bench',pairs=pairs,block_length=a.block,warmup=1,step=.3,
           processes=a.processes,all_channels=True,sampler='slice_pcn',bridge_weight=.25)
        elapsed=time.perf_counter()-t;weights=[v for c in r['chains'] for v in c['series']['weight']]
        import numpy as np
        w=np.asarray(weights);rows.append({'N':n,'elapsed':elapsed,'seconds_per_aggregate_sweep_including_setup':elapsed/(3*a.block),
                  'acceptance':float(np.mean([v for c in r['chains'] for v in c['series']['accept']])),
                  'weight_ess_fraction':float(w.sum()**2/(len(w)*np.dot(w,w))),'weight_min':float(w.min()),'weight_max':float(w.max())})
    print(json.dumps({'slices':a.slices,'chains':a.chains,'processes':a.processes,'pairs':pairs,'results':rows},indent=2))

if __name__=='__main__':main()
