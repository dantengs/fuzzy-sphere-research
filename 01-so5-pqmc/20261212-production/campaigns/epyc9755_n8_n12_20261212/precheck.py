"""Verify submitted job identities and regenerate each started input; never create a chain."""
import json,hashlib,os,sys,re,subprocess,collections
from pathlib import Path
import pipeline
from dispatch import d,r,pins,snap,read,archive,plan,old,blas,campaign,tests
from frontend import config,rng
pipeline.validate()
tests()
stats=collections.Counter()
nodes=collections.Counter()
static={}
seen=set()
rows=[]
for tag in ['pilot','first','control','wave1','wave2','wave3','wave4']:
 for i,slot in enumerate(plan(tag) if tag!='pilot' else read(d/'pilot/plans.json')):
  campaign._preflight(r,blas,slot)
  for item in slot['points']:
   code=item['config']
   cfg=read(r/'src/configs'/code)
   for j in item['chains']:
    sha=rng.initial_state(cfg['root_seed'],cfg['task_id'],j).tobytes()
    assert sha not in seen
    seen.add(sha)
    stats[tag+'_'+str(cfg['n'])+'_registered']+=1
if len(seen)!=544+16384+1536: raise AssertionError()
for tag in ['pilot','first','control']:
 table=read(d/tag/'jobs.json')
 dependencies=read(d/(tag+'-verify.json'))
 assert len(table)==len(dependencies)
 for row,review in zip(table,dependencies):
  a=Path(row['group'])
  assert a.name==review['group'] and review['array']==row['job']
  assert '--dependency=afterany:'+row['job'] in review['cmd']
  cfg=read(r/'src/configs'/(a.name+'.json'))
  n=cfg['n']
  verify=next((a/'audit').glob('*.json'))
  receipt=read(verify)
  assert receipt['release_sha256']==snap and receipt['chain_ids']==list(range(16))
  assert receipt['config']==cfg and receipt['command'][-10:-8]==['--nodelist',row['node']]
  assert archive.digest(verify)==row['receipt'] and archive.digest(a.parent/'campaign.json')==row['campaign']
  for j in receipt['chain_ids']:
   path=a/f'chain-{j}'
   if not (path/'input.json').exists(): continue
   meta=read(path/'input.json')
   c=dict(cfg,chain_id=j)
   if n not in static:static[n]=config.static_tables(c)
   payload,pr,run,hashes=config.encode(c,config.tensors(c,static[n]))
   assert meta['config']==c and run==meta['run_id'] and pr==meta['problem_id'] and meta['arrays']==hashes
   assert (path/'input.bin').read_bytes()==payload and meta['input_sha256']==hashlib.sha256(payload).hexdigest()
   log,=(path/'logs').glob('*.json')
   job=read(log)
   assert job['node'].split('.')[0]==row['node'] and job['snapshot']==snap and job['binary_sha256']==pins['binary']
   assert job['blas_sha256']==pins['blas'] and job['run_id']==run and job['status'] in ['RUNNING','COMPLETE']
   if tag=='pilot':
    original=Path(read(d/'pilot_inventory.json')[a.name]['old'])/f'chain-{j}/input.bin'
    if original.exists():
     assert original.read_bytes()==payload
     stats['interrupted_inputs_identical']+=1
   stats[f'{tag}_{n}_checked']+=1
   nodes[row['node']]+=1
   rows.append(dict(tag=tag,group=a.name,chain=j,root=c['root_seed'],task=c['task_id'],sha=meta['input_sha256'],run=run,job=job['slurm']['JOB_ID'],node=row['node']))
assert len(set(x['run'] for x in rows))==len(rows)
print(stats,nodes,flush=True)
archive.write_json(d/('startup-'+os.environ['SLURM_JOB_ID']+'.json'),dict(stats=dict(stats),nodes=dict(nodes),records=rows))
