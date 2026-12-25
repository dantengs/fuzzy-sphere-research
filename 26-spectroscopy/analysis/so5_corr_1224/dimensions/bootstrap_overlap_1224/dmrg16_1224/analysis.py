"""Offline audit of captured records. Call dimensions.py for the same snapshot first."""
import gzip,json,csv,re,statistics
from pathlib import Path
snap=sorted(Path().glob("snap_*.json.gz"))[-1]
d=json.loads(gzip.decompress(snap.read_bytes()))
vs={v["job"]:v for v in d["items"]}
def lines(key):
 return {int(r.split("|")[0].split(".")[0]):r.split("|")[1:] for r in d[key].splitlines() if r and r.split("|")[0].split(".")[0].isdigit()}
sq,st=lines("queue"),lines("stat")
def sec(x):
 days,_,rest=x.rpartition("-")
 return int(days or 0)*86400+sum(float(n)*60**i for i,n in enumerate(reversed(rest.split(":"))))
def csvout(name,rows):
 with open(name+'.csv','w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
dim={int(r["job"]):r for r in csv.DictReader(open("dimensions.csv"))}
reports=[];times=[];history=[]
for j,v in vs.items():
 z=v['rows'][-1]
 n=v['plan']['N']; role=v['role']; ns=2*len(v['rows'])
 ph=json.loads(re.search(r'(?m)^PHYSICAL_CORES (.*)$',v['out'])[1])
 assert ph['task']==v['cores']==32 and len(ph['siblings'])==32
 assert v['ncommit']==int(dim[j]['generation'])
 if 'timer' in v:
  t=v['timer']
  assert t['returncode']==0 and 'terminal' in v and str(v['result_identity'])==str(j)
  wall,cpu,rss,peak,state=t["elapsed"],t["cpu_s"],0,t["peak_kib"]/2**20,v['terminal']['action']
  assert state==z['action']
 else:
  assert sq[j][1]=='RUNNING' and sq[j][3]=='64'
  wall,cpu,rss,peak,state=sec(sq[j][2]),sec(st[j][0]),float(st[j][1].rstrip("K"))/2**20,float(st[j][2].rstrip("K"))/2**20,'running'
 base=dict(job=j,N=n,g=z["g"],role=role)
 for k,x in enumerate(v['rows']):
  history.append(dict(**base,sweeps=2*k+2,cap=x['M'],at_cap=x['sweeps'],actual=x.get('actual',x['M']),E=x['energy'],L2=x['L2'],C2=x['C2'],drift=x["drift"],stable=x['stable'],labels=x['labels'],action=x['action'],dmrg_s=x['dmrg_s'],measurement_s=x['measure_s'],discarded_block2=x.get('discarded')))
 loss0=loss1=losseq=dw=None
 if role=='pair':
  rec=v['records'][:ns]
  assert len(rec)==ns
  logs=[y for a in rec[-2:] for y in a['records'] if 'loss' in y]
  loss0,loss1=[max(y['loss'][k] for y in logs) for k in (0,1)]
  losseq=max(sum(y['loss'])/2 for y in logs)
  for k,a in enumerate(rec):
   b=a['records']
   times.append(dict(**base,sweep=k+1,cap=a['cap'],wall_s=a['elapsed'],eigensolve_s=sum(y['solve'] for y in b),env_s=sum(y['env'] for y in b),setup_s=sum(y['setup'] for y in b),rw_s=None,ndav=None,site_DW=None,reported_DW=None,center_fraction=sum(y['time'] for y in b if abs(y['k']-n//2)<=2)/sum(y['time'] for y in b)))
  lastcap=v['records'][-1]['cap']
 else:
  pieces=re.split(r'(?m)^Sweep =',v['out'])[1:]
  dw=max(z['discarded'])
  assert len(pieces)>=ns
  for k,b in enumerate(pieces[:ns]):
   def field(s):return float(re.search(r'\b'+s+r'\s*=\s*([0-9.eE+-]+)',b)[1])
   errors=list(map(float,re.findall(r'\bError\s*=\s*([0-9.eE+-]+)',b)))
   assert len(errors)==2*n-1
   site=[(int(i)+1,float(y)) for i,y in re.findall(r'Site\s*=\s*(\d+)-.*? T =\s*([.\d]+)',b)]
   assert len(site)==len(errors)
   frac=sum(y for i,y in site if abs(i-n)<=4)/sum(y for i,y in site)
   rep=field('DW')
   assert abs(rep-v['rows'][k//2]['discarded'][k%2])<1e-4*max(rep,1e-20)
   times.append(dict(**base,sweep=k+1,cap=int(field('Bond dimension')),wall_s=field('Time sweep'),eigensolve_s=field('Teig'),env_s=None,setup_s=None,rw_s=field('Tread')+field('Twrite'),ndav=sum(map(int,re.findall(r'\bNdav\s*=\s*(\d+)',b))),site_DW=max(errors),reported_DW=rep,center_fraction=frac))
  lastcap=int(re.search(r'Bond dimension\s*=\s*(\d+)',pieces[-1])[1])
  mid=int(re.search(r'Site\s*=\s*'+str(n-1)+r'-\s*'+str(n)+r'\s*\.\.\s*Mmps\s*=\s*(\d+)',pieces[ns-1])[1])
  assert mid==int(dim[j]['middle_reduced']),(j,mid,dim[j])
 measure=sum(x['measure_s'] for x in v['rows'])
 reports.append(dict(**base,state=state,sweeps=ns,cap_measured=z['M'],cap_latest=lastcap,at_cap=z['sweeps'],drift=z['drift'],labels=z['labels'],L2=z['L2'],C2=z['C2'],loss0=loss0,lossS=loss1,loss_mixed=losseq,DW=dw,wall_h=wall/3600,cores=v['cores'],core_h=wall*v['cores']/3600,cpu_h=cpu/3600,util=cpu/(wall*v['cores']),mem_req_GiB=v['mem'],rss_GiB=rss,peak_GiB=peak,measure_fraction=measure/(measure+sum(x['dmrg_s'] for x in v['rows'])),node=v['node']))
csvout('jobs',reports);csvout('timing',times);csvout('history',history)
print(d['at'])
for r in reports:
 print(r['job'],r['state'],r['sweeps'],r['cap_measured'],r['cap_latest'],r['L2'],r['drift'],r['DW'] or [r['loss0'],r['lossS'],r['loss_mixed']],*[round(r[k],3) for k in ('wall_h','cpu_h','util','rss_GiB','peak_GiB','measure_fraction')])
nums=[r for r in reports if r['N']==16]
active=[r for r in nums if r['state']=='running']
for name,rr in [('total',nums),('active',active)]+[(role,[r for r in nums if r['role']==role]) for role in ('pair','current','stress')]:
 sums={k:sum(r[k] for r in rr) for k in ('cores','core_h','cpu_h','mem_req_GiB','rss_GiB')}
 sums['cpu_ratio']=sums['cpu_h']/sums['core_h']
 print(name,{k:round(v,4) for k,v in sums.items()})
 if name in ['total','active']:continue
 tt=[t for t in times if t['N']==16 and t['role']==name and t['cap']==(4500 if name=='pair' else 12000)]
 s=sum(t['wall_s'] for t in tt)
 print(name,len(tt),round(statistics.median(t['wall_s'] for t in tt),1), 'seconds, median center fraction',round(statistics.median(t['center_fraction'] for t in tt),4),'shares:', {k:round(sum(t[k] or 0 for t in tt)/s,4) for k in ('eigensolve_s','env_s','setup_s','rw_s')},'ndav',statistics.median(t['ndav'] or 0 for t in tt),'DW site agreement',sum(abs(t['reported_DW']-t['site_DW'])<.006*t['reported_DW'] for t in tt if t['reported_DW']))
e0,es=vs[44827]['rows'][-1]['energy']
ej,et=[vs[j]['rows'][-1]['energy'][0] for j in [44825,44826]]
print('N14 delta_s, delta_T-3',2*(es-e0)/(ej-e0),2*(et-e0)/(ej-e0)-3)

