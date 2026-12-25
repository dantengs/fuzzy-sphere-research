"""Read only verified compact rows. Refuse to average through gaps or rejected streams."""
import json,sys,io,os,collections,hashlib
from pathlib import Path
p=Path(__file__).resolve().parent
d=p.parent
r=d/'frozen'
sys.path[:0]=[str(r/'src'),str(d)]
from frontend import archive
from point import metric,difference,read
import numpy as np
def main():
 rows=read(p/'registry.json')
 groups=collections.defaultdict(list)
 for x in rows:groups[x['name']].append(x['i'])
 seen={k:set() for k in ('rng','run_id','attempt','input_sha256','final_field')}
 issues={};verified=0
 summary=p/'summaries'
 def values(name):
  nonlocal verified
  cfg=read(r/'src/configs'/(name+'.json'))
  ids=groups[name]
  assert ids==list(range(512 if name.startswith('main_') else 16))
  stats=[];raw=[];bad=[]
  for i in ids:
   path=p/'records'/name/f'{i}.json'
   if not path.exists():bad.append(i);continue
   row=read(path);src=row['source']
   assert row['name']==name and row['i']==src['chain_id']==i and src['log_verified']
   assert src['snapshot']=='25d9536083beac1a9608c2245d502579e904b2c0ad3b8d6cb488c36adb99b3ff' and src['task_id']==cfg['task_id']
   for k,s in seen.items():
    assert src[k] not in s,(name,i,k)
    s.add(src[k])
   z=path.with_suffix('.npz').read_bytes()
   assert hashlib.sha256(z).hexdigest()==row['blocks_sha256']
   with np.load(io.BytesIO(z),allow_pickle=False) as arrays:raw.append(dict(arrays))
   stats.append(dict(chain=i,job=src['job'],attempt=src['attempt'],record=archive.digest(path)))
   verified+=1
  if bad:
   issues[name]=bad
   return None
  data={k:np.stack([v[k] for v in raw]) for k in raw[0]}
  one=metric(cfg,[data])
  archive.write_json(summary/(name+'.json'),dict(cfg=cfg,chains=stats,statistics=one))
  return cfg,data,one
 for name in sorted(n for n in groups if n.startswith('pilot_')):values(name)
 for key in sorted({n[5:].rsplit('_',1)[0] for n in groups if n.startswith('main_')}):
  out={}
  for kind in ['main','hotter','deeper','halfdt']:
   g,z=[values(f'{kind}_{key}_{mode}') for mode in ['gaussian','zeros']]
   if not g or not z:continue
   cfg=g[0]
   assert {k:v for k,v in cfg.items() if k not in ('task_id','init_mode')}=={k:v for k,v in z[0].items() if k not in ('task_id','init_mode')}
   out[kind]=dict(stratified=metric(cfg,[g[1],z[1]]),by_start=dict(gaussian=g[2],zeros=z[2]),
     zeros_minus_gaussian=difference(z[2]['estimates'],g[2]['estimates']),chains=len(g[1]['B1_weight'])*2)
  contrast={k:difference(out[k]['stratified']['estimates'],out['main']['stratified']['estimates']) for k in out if k!='main' and 'main' in out}
  archive.write_json(summary/(key+'.json'),dict(key=key,complete_main='main' in out,groups=out,control_minus_main=contrast,
    missing={n:a for n,a in issues.items() if '_'+key+'_' in n and not n.startswith('pilot_')},
    status='FINITE_GRID_ONLY',windows=dict(a=[.48,.8],b=[.6,1.])))
 archive.write_json(p/'merged.json',dict(verified=verified,total=len(rows),missing=issues,complete=not issues))
if __name__=='__main__':main()
