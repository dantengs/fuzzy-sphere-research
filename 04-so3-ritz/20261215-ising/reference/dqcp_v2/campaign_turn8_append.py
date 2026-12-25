"""Append new chain IDs to frozen Turn 7 sampling without rerunning old IDs."""
import argparse,json,hashlib,time,traceback
from pathlib import Path
import numpy as np
from . import parallel
from .campaign_turn5 import _json
from .campaign_turn7 import checkpoint


def verify_resume(doc,fresh,planned):
    """Check metadata and every archived batch before accepting a resume."""
    for key in ('N','source_sha256','source_raw_sha256','planned_new_ids','configuration'):
        if doc.get(key)!=fresh.get(key):raise ValueError(f'resume metadata mismatch: {key}')
    completed=tuple(map(int,doc['completed_new_ids']))
    if completed!=tuple(range(48,48+len(completed))) or len(completed)>len(planned):raise ValueError('invalid completed chain IDs')
    gathered=[]
    for row in doc['checkpoint_files']:
        q=Path(row['path'])
        if hashlib.sha256(q.read_bytes()).hexdigest()!=row['sha256']:raise ValueError('checkpoint SHA mismatch')
        z=np.load(q,allow_pickle=False);got=tuple(map(int,z['chain_ids']))
        if got!=tuple(row['chain_ids']):raise ValueError('checkpoint ID mismatch')
        gathered.extend(got)
    if tuple(gathered)!=completed:raise ValueError('checkpoint IDs do not match completed IDs')
    return completed


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,choices=(4,5),required=True)
    parser.add_argument('--batch',type=int,default=16);parser.add_argument('--processes',type=int,default=16)
    parser.add_argument('--resume',action='store_true',help='resume from validated completed checkpoint batches')
    parser.add_argument('--stop-id',type=int,default=144);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    original=Path(f'dqcp_v2/validation_turn7_n{args.n}.json');p=json.loads(original.read_text(encoding='utf8'))
    raw=Path(p['raw_path']);data=np.load(raw);ids=tuple(map(int,data['chain_ids']))
    meta=json.loads(raw.with_name('run_metadata.json').read_text(encoding='utf8'))
    if ids!=tuple(range(48)) or tuple(p['pairs'])!=tuple(meta['pairs']) or p['warmup']!=300 or p['block_length']!=100:
        raise ValueError('original checkpoint configuration not exactly as expected')
    if meta['task_id']!=f'turn7_N{args.n}_g1_deep' or meta['root_seed']!=p['seed'] or meta['sampler']!='slice_pcn':raise ValueError('seed/task/sampler mismatch')
    if not (p['bridge_weight']==.25 and p['bridge_theta0']==.9 and p['bridge_geometry']=='orbital_rotating'):raise ValueError('bridge mismatch')
    planned=tuple(range(48,args.stop_id))
    if not planned or args.stop_id>144 or args.batch<1 or set(ids)&set(planned):raise ValueError('invalid added chain IDs')
    outdir=args.output.parent/(args.output.stem+'_raw');outdir.mkdir(parents=True,exist_ok=True)
    fresh={'status':'RUNNING','N':args.n,'source':str(original),'source_sha256':hashlib.sha256(original.read_bytes()).hexdigest(),
         'source_raw':str(raw),'source_raw_sha256':hashlib.sha256(raw.read_bytes()).hexdigest(),
         'old_chain_ids':ids,'planned_new_ids':list(planned),'completed_new_ids':[],
         'configuration':{'task_id':meta['task_id'],'root_seed':p['seed'],'warmup':p['warmup'],'block_length':p['block_length'],
          'dt':p['dt'],'slices':p['slices'],'initial_step':.35,'bridge_weight':p['bridge_weight'],
          'bridge_theta0':p['bridge_theta0'],'bridge_geometry':p['bridge_geometry'],'pairs':p['pairs'],'measure_every':1},
         'checkpoint_files':[],'window_spec':'dqcp_v2/TURN8_WINDOW_SPEC.md'}
    if args.output.exists():
        if not args.resume:raise FileExistsError('output exists; use --resume to preserve completed checkpoints')
        doc=json.loads(args.output.read_text(encoding='utf8'))
        verify_resume(doc,fresh,planned)
        prior_elapsed=float(doc.get('elapsed_s',0.));doc['status']='RUNNING';doc['resume_count']=int(doc.get('resume_count',0))+1
    else:
        if args.resume:raise FileNotFoundError('no append metadata exists to resume')
        doc=fresh;prior_elapsed=0.
    def save():args.output.write_text(json.dumps(_json(doc),indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    save();start=time.perf_counter()
    try:
        for begin in range(48+len(doc['completed_new_ids']),args.stop_id,args.batch):
            batch=tuple(range(begin,min(args.stop_id,begin+args.batch)));print('START N',args.n,'chain_ids',batch[0],batch[-1],flush=True)
            run=parallel.run_singlet_chains(n=args.n,g=1.,dt=p['dt'],slices=p['slices'],chain_ids=batch,
                root_seed=p['seed'],task_id=meta['task_id'],pairs=p['pairs'],block_length=p['block_length'],warmup=p['warmup'],
                step=.35,processes=min(args.processes,len(batch)),all_channels=True,sampler='slice_pcn',
                bridge_weight=p['bridge_weight'],bridge_theta0=p['bridge_theta0'],bridge_geometry=p['bridge_geometry'],measure_every=1)
            q=outdir/f'checkpoint_{batch[0]:04d}_{batch[-1]:04d}.npz';checkpoint(run,q)
            doc['checkpoint_files'].append({'path':str(q),'sha256':hashlib.sha256(q.read_bytes()).hexdigest(),'chain_ids':batch})
            doc['completed_new_ids'].extend(batch);doc['elapsed_s']=prior_elapsed+time.perf_counter()-start;save()
            print('DONE N',args.n,'new_chains',len(doc['completed_new_ids']),'elapsed',round(doc['elapsed_s'],1),flush=True)
        doc['status']='COMPLETE_REQUESTED_IDS' if args.stop_id==144 else 'COMPLETE_PARTIAL_REQUEST';save()
    except Exception as e:
        doc.update({'status':'UNRESOLVED_EXCEPTION','error':str(e),'traceback':traceback.format_exc(),'elapsed_s':prior_elapsed+time.perf_counter()-start});save();raise

if __name__=='__main__':main()
