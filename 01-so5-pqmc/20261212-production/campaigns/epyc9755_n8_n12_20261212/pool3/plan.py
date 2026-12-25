"""Split immutable chain intervals into exactly three single-node queues."""
import json,collections,hashlib,sys,os
from pathlib import Path
pool=Path(__file__).resolve().parent
base=pool.parent
rel=base/'frozen'
def load(p):return json.loads(p.read_bytes())
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,obj):
 with p.open('x') as f:json.dump(obj,f,indent=1,sort_keys=True)
assert h(pool/'registry.json')==load(pool/'counts.json')['registry_sha256']=='16fb6a1892b9bcb890e0b755eb0154bf29396e72d4e6b997d2f219833116c351'
rows=load(pool/'registry.json')
spec=load(base/'streams.json')
cfg={x:load(rel/'src/configs'/(x+'.json')) for x in {r['name'] for r in rows}}
sys.path.insert(0,str(rel/'src'))
from frontend import rng
seen=set()
for x in rows:
 c=cfg[x['name']]
 key=rng.initial_state(c['root_seed'],c['task_id'],x['i']).tobytes()
 assert key not in seen
 seen.add(key)
 assert (base/x['path']).resolve().is_relative_to(base)
assert len(seen)==18464
checks=[i for i,x in enumerate(rows) if x['state']=='finished']
todo=[i for i,x in enumerate(rows) if x['state']!='finished']
assert len(checks)==984 and len(todo)==17480
def order(i):
 x=rows[i];c=cfg[x['name']]
 kind=x['name'].split('_')[0]
 # Resume the interrupted tasks first. Then interleave sizes, couplings and initial states by chain id.
 cls=0 if 'FAILED' in x.get('logs',{}).values() else 1 if x['state']=='resume' else 2 if x['state']=='no_checkpoint' else 3 if kind!='main' else 4
 if cls==1:
  return (cls,{'pilot':0,'main':1,'deeper':2,'hotter':3}[kind],-(c['g']>=3),-x['sweep'],x['i'],x['name'])
 return (cls,x['i'],kind,-c['g'],c['n'],x['name'])
todo.sort(key=order)
assignments=[]
for idx,host in enumerate(['example-node-384-0','example-node-384-1','example-node-384-2']):
 q=todo[idx::3]
 a=checks[idx::3]
 rec=dict(node=host,queue=q,read_only=a,logical_cpus=240,counts=dict(collections.Counter(rows[i]['state'] for i in q)))
 assignments.append(rec)
 print(host,len(q),rec['counts'],len(a),flush=True)
assert sorted(i for entry in assignments for i in entry['queue']+entry['read_only'])==list(range(len(rows)))
save(pool/'queues.json',assignments)
for path in ['records','logs','failures','summaries','data','state']:
 (pool/path).mkdir(exist_ok=True)
for name in cfg:
 (pool/'records'/name).mkdir(exist_ok=True)
 (pool/'logs'/name).mkdir(exist_ok=True)
save(pool/'config_sha.json',{n:h(rel/'src/configs'/(n+'.json')) for n in cfg})
