"""Timing probe for reflected, multi-lag, multiplet measurement and pCN."""
import argparse,json,time
from .parallel import run_singlet_chains

def main():
    p=argparse.ArgumentParser();p.add_argument('--chains',type=int,default=8)
    p.add_argument('--processes',type=int,default=8);p.add_argument('--slices',type=int,default=40)
    p.add_argument('--block',type=int,default=2);p.add_argument('--sizes',nargs='+',type=int,default=(4,5))
    a=p.parse_args();steps=a.slices
    pairs=tuple(sorted({pair for lag in (0,4,8,12,16) for pair in ((6,6+lag),(steps-6-lag,steps-6))}))
    records=[]
    for n in a.sizes:
        start=time.perf_counter()
        r=run_singlet_chains(n=n,g=1.,dt=.08,slices=steps,chain_ids=tuple(range(a.chains)),root_seed=32,
                             task_id='turn5_pilot',pairs=pairs,block_length=a.block,warmup=1,
                             processes=a.processes,step=.15,all_channels=True)
        elapsed=time.perf_counter()-start
        records.append({'N':n,'elapsed_s':elapsed,'seconds_per_aggregate_sweep_including_setup_and_warmup':elapsed/(3*a.block),
                        'acceptance':sum(c['series']['accept'].sum() for c in r['chains'])/(3*a.block*a.chains)})
    print(json.dumps({'pairs':pairs,'slices':steps,'chains':a.chains,'processes':a.processes,'results':records},indent=2))

if __name__=='__main__':main()
