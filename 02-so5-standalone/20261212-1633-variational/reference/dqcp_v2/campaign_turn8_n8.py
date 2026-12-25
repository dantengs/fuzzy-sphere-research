"""Time-bounded N=8 demonstration; not a converged production campaign."""
import argparse,json,time,traceback
from pathlib import Path
from . import parallel,validate_ed
from .campaign_turn5 import _json
from .campaign_turn6 import four_anchor_pairs
from .campaign_turn7 import checkpoint

def main():
    p=argparse.ArgumentParser();p.add_argument('--chains',type=int,default=16);p.add_argument('--batch',type=int,default=4)
    p.add_argument('--processes',type=int,default=4);p.add_argument('--warmup',type=int,default=100);p.add_argument('--block',type=int,default=15)
    p.add_argument('--start-id',type=int,default=0)
    p.add_argument('--output',type=Path,default=Path('dqcp_v2/validation_turn8_n8.json'));args=p.parse_args()
    paths=list(Path('E:/CodeXFiles').glob('fuzzy sphere*/DQCP_audit_Nle12_20261101/data/N08/unified/gscan_stfig5.csv'))
    if len(paths)!=1:raise FileNotFoundError('N=8 fixed-g external ED table missing or ambiguous')
    ed=validate_ed.load_gscan(paths[0],8,1.)
    if ed['status']!='AVAILABLE':raise ValueError('same-g ED reference unavailable')
    n=8;g=1.;dt=.04;slices=160;lags=tuple(range(0,19,2));pairs=four_anchor_pairs(slices,lags,1)
    task='turn8_N8_g1_exploratory';outdir=args.output.parent/(args.output.stem+'_raw');outdir.mkdir(parents=True,exist_ok=True)
    doc={'status':'RUNNING','scope':'resource-limited exploratory sample; no convergence claim','N':n,'g':g,'dt':dt,'theta':dt*slices,'slices':slices,
         'seed':20261211,'task_id':task,'planned_chain_ids':list(range(args.start_id,args.start_id+args.chains)),'completed_chain_ids':[],
         'warmup':args.warmup,'block_length':args.block,'measure_every':1,'pairs':pairs,'bridge_weight':.25,
         'bridge_theta0':.9,'bridge_geometry':'orbital_rotating','training_t0':.16,'training_td':.24,
         'fit_window':[.32,.64],'ED_reference':ed,'checkpoint_files':[]}
    def save():args.output.write_text(json.dumps(_json(doc),indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    save();start=time.perf_counter()
    try:
        for begin in range(args.start_id,args.start_id+args.chains,args.batch):
            batch=tuple(range(begin,min(args.start_id+args.chains,begin+args.batch)));print('START N8',batch[0],batch[-1],flush=True)
            run=parallel.run_singlet_chains(n=n,g=g,dt=dt,slices=slices,chain_ids=batch,root_seed=doc['seed'],task_id=task,
                pairs=pairs,block_length=args.block,warmup=args.warmup,step=.35,processes=min(args.processes,len(batch)),
                all_channels=True,sampler='slice_pcn',bridge_weight=.25,measure_every=1)
            q=outdir/f'checkpoint_{batch[0]:04d}_{batch[-1]:04d}.npz';checkpoint(run,q)
            doc['checkpoint_files'].append({'path':str(q),'chain_ids':batch});doc['completed_chain_ids'].extend(batch)
            doc['elapsed_s']=time.perf_counter()-start;save();print('DONE N8 chains',len(doc['completed_chain_ids']),'elapsed',round(doc['elapsed_s'],1),flush=True)
        doc['status']='COMPLETE_EXPLORATORY_UNRESOLVED';save()
    except Exception as e:
        doc.update({'status':'UNRESOLVED_EXCEPTION','error':str(e),'traceback':traceback.format_exc(),'elapsed_s':time.perf_counter()-start});save();raise

if __name__=='__main__':main()
