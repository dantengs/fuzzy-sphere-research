"""Make a local, non-final table from a named remote snapshot, never from pending or partial arrays."""
from pathlib import Path
import csv,io,json,hashlib,sys,tarfile
import numpy as np
from point import metric,sha,read
d=Path(__file__).resolve().parent
label=sys.argv[1]
status=read(d/(label+'.json'))
pins=read(d/'final_pins.json')
registry=read(d/'streams.json')
review={}
streams=set();runs=set()
keys=['energy','m2','phi_perp_a','current_J_a','tensor_T_a','phi_perp_b','current_J_b','tensor_T_b']
with tarfile.open(d/(label+'.tar.gz')) as t:
 def get(p):return t.extractfile(p).read()
 assert json.loads(get(label+'.json'))==status
 for jid,job in status['jobs'].items():
  if job['review']!='VERIFIED':continue
  name=job['group']
  folder='review/'+job['tag']+'/'+name+'/'
  z=json.loads(get(folder+'result.json'))
  raw=get(folder+'blocks.npz')
  assert hashlib.sha256(raw).hexdigest()==z['block_file']['sha256']
  assert z['verification']=='PASS_INPUTS_LOGS_RAW_BLOCK_SUMS' and z['group']==name
  assert z['binding']['array_job']==jid and z['binding']['release_sha256']==pins['snapshot']
  assert z['binding']['binary_sha256']==pins['binary'] and z['binding']['blas_sha256']==pins['blas']
  for row in z['chains']:
   assert row['rng'] not in streams and row['run_id'] not in runs
   streams.add(row['rng']);runs.add(row['run_id'])
  with np.load(io.BytesIO(raw),allow_pickle=False) as p:v=dict(p)
  assert v['ids'].tolist()==list(range(job['start'],job['end']+1))==[r['chain_id'] for r in z['chains']]
  check=metric(z['config'],[v])['estimates']
  for k in ('energy','m2'):
   for prop in ('value','se'):
    assert abs(check[k][prop]-z['scalar_blocks']['all'][k][prop]['real'][0])<1e-10
  review.setdefault(name,[]).append((job['start'],v,z))
rows=[];paired={}
def emit(cfg,mode,groups,jobs,kind):
 stats=metric(cfg,groups)
 record=dict(time=status['time'],kind=kind,N=cfg['n'],g=cfg['g'],init=mode,nchains=sum(len(p['ids']) for p in groups),warmup=cfg['warmup'],theta=cfg['dt']*cfg['slices'],dt=cfg['dt'],jobs='/'.join(jobs))
 for k in keys:
  for suffix,field in [('', 'estimates'),('_B3minusB1','drift')]:
   val=stats[field][k]
   record[k+suffix]=None if val is None else val['value']
   record[k+suffix+'_se']=None if val is None else val['se']
 rows.append(record)
for name,parts in sorted(review.items()):
 parts.sort(key=lambda p:p[0])
 cfg=parts[0][2]['config']
 assert all(z['config']==cfg for _,v,z in parts)
 a={k:np.concatenate([v[k] for _,v,z in parts]) for k in parts[0][1]}
 assert a['ids'].tolist()==list(range(len(a['ids'])))
 jobs=[z['binding']['array_job'] for _,v,z in parts]
 kind=name.split('_')[0]
 emit(cfg,cfg['init_mode'],[a],jobs,kind)
 if kind=='main':paired.setdefault(name.rsplit('_',1)[0],{})[cfg['init_mode']]=(a,jobs,cfg)
for key,b in sorted(paired.items()):
 if len(b)<2:continue
 x,j,g=b['gaussian'];y,k,h=b['zeros']
 if len(x['ids'])!=len(y['ids']):continue
 assert {k:v for k,v in g.items() if k not in ('init_mode','task_id')}=={k:v for k,v in h.items() if k not in ('init_mode','task_id')}
 emit(g,'stratified',[x,y],j+k,'main')
with (d/(label+'_verified.csv')).open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(status['time'],len(streams),'reviewed',len(review),'groups')
for row in rows:
 print([row[k] for k in ('kind','N','g','init','nchains','jobs')],*[('%.5f +/- %.5f'%(row[k],row[k+'_se'])) if row[k] is not None else 'unresolved' for k in keys[:5]])
