"""Immutable post-cancellation inventory from the frozen registry and last committed checkpoints."""
from pathlib import Path
import sys,hashlib,os,subprocess,json,collections,datetime
p=Path(__file__).resolve().parent
d=p.parent
r=d/'frozen'
pins=json.loads((d/'final_pins.json').read_bytes())
def read(path):return json.loads(path.read_bytes())
def h(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def emit(path,obj):
 with (p/path).open('x') as f:json.dump(obj,f,indent=1,allow_nan=False)
assert h(r/'freeze.sha256')==pins['snapshot']=='25d9536083beac1a9608c2245d502579e904b2c0ad3b8d6cb488c36adb99b3ff'
assert h(d/'streams.json')==pins['streams']
subprocess.run(['sha256sum','-c','--quiet','freeze.sha256'],cwd=r,check=True)
reg=read(d/'streams.json')
cfgs={name:read(r/'src/configs'/(name+'.json')) for name in reg}
for name,x in reg.items():assert h(r/'src/configs'/(name+'.json'))==x['sha']
oldjobs={}
past={}
for src in [d/t/'jobs.json' for t in ['pilot','first','control']]+sorted(d.glob('wave*/*/jobs.json')):
 for row in read(src):
  folder=Path(row['group']);name=folder.name
  assert folder.is_relative_to(d) and folder.resolve()==folder
  assert h(folder.parent/'campaign.json')==row['campaign']
  sub,=(folder/'audit').glob('*.json')
  assert h(sub)==row['receipt']
  a=read(sub)
  if name.startswith('pilot_'):
   cfgs[name]=read(r/'src/configs'/(name+'.json'))
  assert a['config']==cfgs[name] and a['release_sha256']==pins['snapshot'] and a['config_sha256']==h(r/'src/configs'/(name+'.json'))
  assert a['chain_ids']==list(range(row['start'],row['end']+1)) and not a['exit_code']
  for j in a['chain_ids']:
   assert (name,j) not in past
   past[name,j]=(folder/f'chain-{j}',row['job'])
  oldjobs[row['job']]=row
assert sum(k.startswith('pilot_') for k in cfgs)==34
def inspect(name,j):
 cfg=dict(cfgs[name],chain_id=j)
 a,jid=past.get((name,j),(p/'data'/name/f'chain-{j}',None))
 info=dict(name=name,i=j,path=str(a.relative_to(d)),previous_job=jid,sweep=0,measured=0)
 info['state']='unsubmitted' if jid is None else 'queued'
 if not a.exists():return info
 info['state']='no_checkpoint'
 if (a/'input.json').is_file():
  meta=read(a/'input.json')
  assert meta['config']==cfg and meta['input_sha256']==h(a/'input.bin')
  info.update(run_id=meta['run_id'],input=meta['input_sha256'])
 logs={x.stem:read(x) for x in (a/'logs').glob('*.json')}
 info['logs']={k:v['status'] for k,v in logs.items()}
 latest=a/'checkpoints/latest'
 if not latest.exists():
  assert not any(x['status']=='COMPLETE' for x in logs.values())
  return info
 s=latest.read_text().strip()
 assert s.isdigit()
 folder=latest.parent/s
 rec=read(folder/'manifest.json')
 assert h(folder/'manifest.json')==(folder/'COMPLETE').read_text().strip() and (folder/'state.bin').stat().st_size>0
 assert rec['generation']==int(s) and rec['binary_sha256']==pins['binary'] and rec['blas_sha256']==pins['blas']
 assert rec['mode']=='full/-1/-1' and rec['implementation']=='cpp17-chain/4' and rec['run_id']==info['run_id'] and rec['input_sha256']==info['input']
 total=cfg['warmup']+3*cfg['block_length']*cfg['measure_every']
 sw=rec['sweep']
 assert 0<sw<=total and rec['measurements']==max(0,sw-cfg['warmup'])//cfg['measure_every']
 info.update(generation=int(s),sweep=sw,measured=rec['measurements'],sha=rec['sha256'],attempt=rec['attempt'])
 if sw==total:
  log=logs.get(rec['attempt'],{})
  ok=log.get('status')=='COMPLETE' and log.get('exit_code')==0
  info['state']='finished' if ok else 'final_pending_audit'
  if ok:
   job=log['slurm']['JOB_ID'];audit=a.parent/'audit'/(job+'.log')
   info['exit0']=audit.is_file() and audit.read_text().splitlines()[-1].startswith('exit=0 ')
 else:info['state']='resume'
 return info
rows=[];stats=collections.defaultdict(collections.Counter)
for name in sorted(cfgs):
 cfg=cfgs[name]
 count=reg[name]['chains'] if name in reg else 16
 for j in range(count):
  x=inspect(name,j)
  rows.append(x)
  stats['N'+str(cfg['n'])+'_'+name.split('_')[0]][x['state']]+=1
assert len(rows)==18464
assert len({(cfgs[x['name']]['root_seed'],cfgs[x['name']]['task_id'],x['i']) for x in rows})==len(rows)
out=dict(time=datetime.datetime.now().isoformat(),pins=pins,counts=stats,total=collections.Counter(x['state'] for x in rows),old_submitted=len(past),complete_with_exit0=sum(x.get('exit0',False) for x in rows),sweeps_saved=sum(x['sweep'] for x in rows if x['state']=='resume'))
emit('registry.json',rows);emit('origins.json',oldjobs)
out['registry_sha256']=h(p/'registry.json')
emit('counts.json',out)
print(json.dumps(out,indent=2))
