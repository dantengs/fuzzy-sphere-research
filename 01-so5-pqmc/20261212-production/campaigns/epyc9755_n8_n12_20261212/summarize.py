"""Whole-chain delete-one errors, four-anchor means. No ED inputs or reference labels."""
from pathlib import Path
import sys,json,hashlib,os
import numpy as np
root=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_bytes())
def evaluate(cfg,blocks,indices):
 def total(k):
  a=sum(blocks[f'B{i}_{k}'].real for i in indices)
  # Leave out each entire independent chain, recomputing numerator and denominator.
  return np.concatenate((a.sum(axis=0,keepdims=True),a.sum(axis=0,keepdims=True)-a),axis=0)
 w=total('weight')
 assert np.all(w>0) and w.ndim==1
 result={k:total(k)[:,0]/w for k in ('energy','m2')}
 s=total('structure')
 result['S1_over_S0']=s[:,1]/s[:,0]
 lags=np.diff(np.array(cfg['pairs']),axis=1)[:,0]
 grid,m=np.unique(lags,return_counts=True)
 assert len(grid)==36 and np.all(m==4)
 t=grid*cfg['dt']
 corr=total('spin')/w[:,None,None]
 for j,k in enumerate(['phi_perp','dphi','ddphi','current_J','dJ','phi_para','tensor_T','dT']):
  if j==5:continue
  y=np.stack([corr[:,lags==g,j].mean(axis=1) for g in grid],axis=1)
  for tag,start,end in [('a',.48,.8),('b',.60,1.)]:
   mask=(t>=start-1e-10)&(t<=end+1e-10)
   x=t[mask]-t[mask].mean()
   p=y[:,mask]
   result[k+'_'+tag]=-(np.log(p)@x)/(x@x) if np.all(p>0) else None
 return result
def stats(y):
 if y is None:return None
 return dict(value=float(y[0]),se=float(y[1:].std(ddof=0)*np.sqrt(len(y)-2)))
def summarize(name,dirs,count):
 parts=[];rows=[];refs=[]
 for folder in dirs:
  path=folder/'result.json'
  report=load(path)
  p=Path(report['block_file']['path'])
  assert sha(p)==report['block_file']['sha256'] and report['verification']=='PASS_INPUTS_LOGS_RAW_BLOCK_SUMS'
  assert report['group']==name
  if rows:assert cfg==report['config'] and pin==report['binding']['release_sha256']
  cfg=report['config'];pin=report['binding']['release_sha256']
  with np.load(p,allow_pickle=False) as data:part=dict(data)
  assert part['ids'].tolist()==[c['chain_id'] for c in report['chains']]
  parts.append(part);rows+=report['chains']
  refs.append(dict(report=str(path),sha256=sha(path),job=report['binding']['array_job']))
 merged={k:np.concatenate([part[k] for part in parts],axis=0) for k in parts[0]}
 assert merged['ids'].tolist()==list(range(count))
 for k in ('run_id','rng','input_sha256','checkpoint_sha256','attempt','job','final_field'):
  assert len({z[k] for z in rows})==count,k
 allobs=evaluate(cfg,merged,[1,2,3])
 start,end=(evaluate(cfg,merged,[i]) for i in (1,3))
 return dict(group=name,n=count,release=pin,config=cfg,inputs=refs,
             estimates={k:stats(x) for k,x in allobs.items()},
             B3_minus_B1={k:stats(end[k]-start[k]) if start[k] is not None and end[k] is not None else None for k in start},
             status='STATISTICS_ONLY_NO_CONVERGENCE_CLAIM',
             windows=dict(a=[.48,.8],b=[.60,1.]),se='unweighted log-slope of four-anchor averages, whole-chain jackknife; null if nonpositive')
if __name__=='__main__':
 name=sys.argv[1]
 tags=['first','wave1','wave2','wave3','wave4'] if name.startswith('main_') else ['pilot' if name.startswith('pilot_') else 'control']
 n=512 if len(tags)>1 else 16
 out=summarize(name,[root/'review'/tag/name for tag in tags],n)
 dest=root/'estimates'
 dest.mkdir(exist_ok=True)
 with (dest/(name+'.json')).open('x') as f:json.dump(out,f,allow_nan=False,indent=2)
 print(name,n,out['estimates']['energy'],out['estimates']['m2'])
