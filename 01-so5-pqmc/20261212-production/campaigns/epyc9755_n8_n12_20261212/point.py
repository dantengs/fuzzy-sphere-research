"""Fixed two-initialization stratification. Whole-chain errors. Diagnostic finite-grid estimates."""
from pathlib import Path
import numpy as np
import json,sys,hashlib
d=Path(__file__).resolve().parent
waves=['first','wave1','wave2','wave3','wave4']
kinds=['main','deeper','hotter','halfdt']
modes=['gaussian','zeros']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())
def deletion(groups):
 # Each group keeps its original weight. Deleting i scales the other m-1 members by m/(m-1).
 m=len(groups[0])
 assert m>=3 and all(len(x)==m for x in groups)
 totals=[x.sum(axis=0) for x in groups]
 full=sum(totals)
 return np.concatenate([np.expand_dims(full,0)]+[(full-s)+m/(m-1)*(s-x) for x,s in zip(groups,totals)],axis=0)
def reduce_blocks(cfg,gs,bs):
 def sums(key):
  return deletion([sum(g[f'B{b}_{key}'].real for b in bs) for g in gs])
 w=sums('weight')
 assert w.ndim==1 and np.all(w>0)
 out={k:sums(k)[:,0]/w for k in ('energy','m2')}
 st=sums('structure')
 out['S1_over_S0']=st[:,1]/st[:,0]
 interval=np.diff(np.asarray(cfg['pairs']),axis=1)[:,0]
 lags,count=np.unique(interval,return_counts=True)
 assert len(lags)==36 and np.all(count==4)
 times=lags*cfg['dt']
 corr=sums('spin')/w[:,None,None]
 for j,k in enumerate(['phi_perp','dphi','ddphi','current_J','dJ','phi_para','tensor_T','dT']):
  if j==5:continue
  y=np.stack([corr[:,interval==lag,j].mean(axis=1) for lag in lags],axis=1)
  for win,lo,hi in [('a',.48,.80),('b',.60,1.)]:
   use=(times>=lo-1e-10)&(times<=hi+1e-10)
   x=times[use]-times[use].mean()
   values=y[:,use]
   out[k+'_'+win]=-(np.log(values)@x)/(x@x) if np.all(values>0) else None
 return out
def stats(x,ninit):
 if x is None:return None
 samples=x[1:].reshape(ninit,-1)
 m=samples.shape[1]
 se=np.sqrt((m-1)/m*np.square(samples-samples.mean(axis=1,keepdims=True)).sum())
 return dict(value=float(x[0]),se=float(se))
def metric(cfg,groups):
 a=reduce_blocks(cfg,groups,[1,2,3])
 f=reduce_blocks(cfg,groups,[1]);l=reduce_blocks(cfg,groups,[3])
 return dict(estimates={k:stats(x,len(groups)) for k,x in a.items()},drift={k:stats(l[k]-f[k],len(groups)) if l[k] is not None and f[k] is not None else None for k in a})
def difference(x,y):
 out={}
 for key,l in x.items():
  r=y[key]
  if not l or not r:out[key]=None;continue
  v=l['value']-r['value']
  err=float(np.hypot(l['se'],r['se']))
  out[key]=dict(value=v,se=err,z=v/err if err else None)
 return out
def summarize(key):
 pin=read(d/'final_pins.json')['snapshot']
 provenance={}
 streams=set();runs=set()
 groups={};diagnostics={}
 for kind in kinds:
  count=512 if kind=='main' else 16
  items=[]
  for mode in modes:
   name=f'{kind}_{key}_{mode}'
   files=[];sources=[];rhat=[]
   cfg=read(d/'frozen/src/configs'/(name+'.json'))
   for tag in waves if kind=='main' else ['control']:
    folder=d/'review'/tag/name
    path=folder/'result.json'
    z=read(path)
    assert z['verification']=='PASS_INPUTS_LOGS_RAW_BLOCK_SUMS' and z['config']==cfg
    assert z['binding']['release_sha256']==pin and z['group']==name
    assert len(z['chains'])==z['n_chains']
    for row in z['chains']:
     assert row['rng'] not in streams and row['run_id'] not in runs
     streams.add(row['rng']); runs.add(row['run_id'])
    data=folder/'blocks.npz'
    assert sha(data)==z['block_file']['sha256']
    with np.load(data,allow_pickle=False) as p: part=dict(p)
    assert part['ids'].tolist()==[x['chain_id'] for x in z['chains']]
    files.append(part)
    sources.append(dict(tag=tag,sha256=sha(path),path=str(path),job=z['binding']['array_job']))
    rhat.append(z['split_rhat'])
   buf={k:np.concatenate([p[k] for p in files],axis=0) for k in files[0]}
   assert buf['ids'].tolist()==list(range(count))
   items.append(buf);provenance[name]=sources;diagnostics[name]=rhat
  est=metric(cfg,items)
  single={mode:metric(cfg,[item]) for mode,item in zip(modes,items)}
  delta=difference(single['zeros']['estimates'],single['gaussian']['estimates'])
  groups[kind]=dict(chains=count*2,theta=cfg['slices']*cfg['dt'],dt=cfg['dt'],warmup=cfg['warmup'],
    stratified=est,by_start=single,zeros_minus_gaussian=delta)
 assert len(runs)==1120
 controls={k:difference(groups[k]['stratified']['estimates'],groups['main']['stratified']['estimates']) for k in kinds[1:]}
 return dict(point=key,release=pin,registered_main=1024,measured_main=1024*360,control_chains=96,
   groups=groups,control_minus_main=controls,split_rhat_by_interval=diagnostics,sources=provenance,
   status='FINITE_GRID_ESTIMATES_ONLY',windows=dict(a=[.48,.8],b=[.60,1.]),
   method='Ratio of sums, delete whole chain within each fixed stratum. Equal allocation. Control errors add in quadrature. Slopes use real four-anchor averages, null for a nonpositive log input. No external reference values.',
   limits='Examine starts, block drift, depth, warmup, time step and windows. No automatic acceptance, infinite projection, continuum limit or final spectral claim.')
if __name__=='__main__':
 result=summarize(sys.argv[1])
 out=d/'points'/(sys.argv[1]+'.json')
 with out.open('x') as f:json.dump(result,f,allow_nan=False,indent=2)
 print('complete',sys.argv[1],sha(out))
