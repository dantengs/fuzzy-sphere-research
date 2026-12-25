"""N=8 full-sweep local pCN/bridge + 40-anchor measurement timing."""
import argparse,json,time
from pathlib import Path
import numpy as np
from . import parallel
from .campaign_turn6 import four_anchor_pairs

def main():
    p=argparse.ArgumentParser();p.add_argument('--chains',type=int,default=16);p.add_argument('--processes',type=int,default=16)
    p.add_argument('--output',type=Path,default=Path('dqcp_v2/validation_turn8_n8_benchmark.json'));args=p.parse_args()
    pairs=four_anchor_pairs(160,tuple(range(0,19,2)),1);start=time.perf_counter()
    run=parallel.run_singlet_chains(n=8,g=1.,dt=.04,slices=160,chain_ids=tuple(range(args.chains)),root_seed=808,
        task_id='turn8_n8_pilot',pairs=pairs,block_length=1,warmup=1,step=.35,processes=args.processes,all_channels=True,
        sampler='slice_pcn',bridge_weight=.25,measure_every=1)
    elapsed=time.perf_counter()-start;w=np.concatenate([c['series']['weight'] for c in run['chains']]);acc=np.mean([c['series']['accept'].mean() for c in run['chains']])
    result={'N':8,'g':1.,'dt':.04,'theta':6.4,'slices':160,'chains':args.chains,'workers':args.processes,'warmup':1,
            'measurements_per_chain':3,'pair_count':len(pairs),'elapsed_s':elapsed,
            'seconds_per_aggregate_sweep_including_startup':elapsed/3,'acceptance':float(acc),
            'kish_weight_ess_fraction':float(w.sum()**2/(len(w)*np.dot(w,w))),
            'scope':'short timing pilot only; no thermalization or ED claim'}
    args.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
