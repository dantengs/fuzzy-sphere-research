"""Read-only scheduler and existing logs. Run from the note directory. No solver."""
import json,subprocess,hashlib,datetime,sys,gzip
from pathlib import Path
remote='/nfs/work/researcher/dqcp_dmrg/v0.4.0/cal1416-1224-b'
reader=r'''
import json,hashlib,subprocess,re,time,datetime,os
from pathlib import Path
def sh(*args):
 return subprocess.check_output(list(args),universal_newlines=True)
def get(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
j0=time.time()
jobs=sh("squeue","-h","-u","researcher","-o","%i|%j|%T|%M|%C|%m|%N")
ids=[r.split('|')[0]+'.batch' for r in jobs.splitlines() if r.split('|')[0] in map(str,range(44825,44837)) and '|RUNNING|' in r]
stat=sh("sstat","-n","-P","-j",','.join(ids),"--format=JobID,AveCPU,AveRSS,MaxRSS,MaxDiskRead,MaxDiskWrite") if ids else ''
r=dict(epoch=j0,at=sh("date","-Is").strip(),revision=Path('revision').read_text().strip(),versions=Path('versions.txt').read_text(),queue=jobs,stat=stat,items=[],sources={})
for name in ['probe/solve14.py','launch/campaign.py','scripts/fastg/move.py','scripts/calibration/timed.py','speed/extension/overlay/truncate.py','speed/extension/overlay/sweep.py','a11/v0.3.0/fsdmrg/paired.py','a11/v0.3.0/fsdmrg/ab.py','spin_dmrg/checkpoint.py','spin_dmrg/fusion.py','launch/run.sbatch','launch/env.sh']:
 r['sources'][name]=sha(Path(name))
for line in Path('submissions').read_text().splitlines():
 t,j,pt,role,node,cores,mem,h=line.split()
 if not 44825<=int(j)<=44836:continue
 p=Path(pt)/role
 pref=Path('logs')/(j+'-'+role)
 log=Path('logs')/(pt+'-'+role+'-'+j+'.out')
 o=dict(job=int(j),role=role,name=pt,node=node,mem=int(mem),cores=int(cores),plan=get(Path(pt)/'plan.json'),out=log.read_text(errors='replace'),event_time=log.stat().st_mtime)
 meta=pref.with_suffix('.json')
 if meta.is_file():o['timer']=get(meta)
 if (p/'result.json').is_file():
  data=get(p/'result.json')
  o['terminal']=data['rows'][-1]
  o['result_sha']=sha(p/'result.json')
  o['result_identity']=data['identity']['job']
 rss=pref.with_suffix('.rss')
 if rss.is_file():
  lines=rss.read_text().splitlines()
  if lines:o['rss_end']=lines[-1]
 o['rows']=[get(f) for f in sorted(p.glob("round-*.json"),key=lambda f:int(f.stem.split('-')[1]))]
 commits=sorted(p.glob('checkpoints/generation_*/COMPLETE'))
 o['ncommit']=len(commits)
 if commits:
  target=commits[-1]; mf=target.parent/'manifest.json'
  doc=get(mf)
  assert sha(mf)==target.read_text().strip() and str(doc['identity']['job'])==j
  o['checkpoint']=dict(path=str(mf),sha=sha(mf),time=target.stat().st_mtime,generation=doc['generation'])
  if role=='pair':
   o['records']=doc['history']
   assert len(o['records'])==len(commits)
  else:
   assert doc["progress"]["rows"]==o['rows'][:len(commits)]
   o['state']=doc['state']
 r['items'].append(o)
r['end']=time.time()
print(json.dumps(r,separators=(',',':')))
'''
def audit(script):
 return subprocess.check_output(['ssh','ResearchCluster','cd '+remote+' && python3 -B -'],input=script.encode(),timeout=65)
if __name__=='__main__':
 s=audit(reader)
 d=json.loads(s)
 assert len(d['items'])==12
 name='snap_'+d['at'][:19].replace(':','')+'.json.gz'
 with gzip.open(name,'xb') as f:f.write(s)
 print(name,d['at'],d['end']-d['epoch'],d['stat'])
 for v in d['items']:
  z=v['rows'][-1]
  print(v['job'],v['name'],v['role'],v['ncommit'],z['M'],z['sweeps'],z['action'],z['L2'],z['drift'],z.get('discarded'),v.get('state'))

