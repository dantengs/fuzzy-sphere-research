"""Small fixed-Theta, bridged vs unbridged local-pCN ED check."""
import argparse,json,time
from pathlib import Path
from . import validate_ed
from .campaign_turn5 import _json

def main():
    p=argparse.ArgumentParser();p.add_argument('--chains',type=int,default=32);p.add_argument('--warmup',type=int,default=100)
    p.add_argument('--block',type=int,default=100);p.add_argument('--processes',type=int,default=16)
    a=p.parse_args();n=2;g=1.;dt=.05;slices=10;pairs=((2,8),);out=Path('dqcp_v2/validation_turn6_n2_raw');out.mkdir(exist_ok=True)
    doc={'description':'same finite Theta, independent chain streams; finite dt not extrapolated',
         'N':n,'g':g,'dt':dt,'theta':dt*slices,'chains':a.chains,'warmup':a.warmup,'block_length':a.block,'points':[]}
    for c in (0.,.25):
        t=time.perf_counter();task=f'turn6_n2_bridge_{c}'
        print('START',task,flush=True)
        result=validate_ed.run_singlet_smoke(n=n,g=g,dt=dt,slices=slices,chain_ids=tuple(range(a.chains)),root_seed=606,
            task_id=task,pairs=pairs,block_length=a.block,warmup=a.warmup,step=.35,processes=a.processes,
            output_dir=out/task,spotcheck=True,sampler='slice_pcn',bridge_weight=c)
        summary=validate_ed.summarize_validation_run(result,pairs,dt,fit_window=(.1,.4))
        row={'bridge_weight':c,'elapsed':time.perf_counter()-t,'summary':summary,'high_precision':result['high_precision'],
             'raw_path':result['raw_file'],'status':'UNRESOLVED_FINITE_DT_AND_SAMPLING_CONTROLS'}
        doc['points'].append(row)
        Path('dqcp_v2/validation_turn6_n2.json').write_text(json.dumps(_json(doc),indent=2,allow_nan=False)+'\n',encoding='utf8')
        print('DONE',task,'elapsed',row['elapsed'],flush=True)

if __name__=='__main__':main()
