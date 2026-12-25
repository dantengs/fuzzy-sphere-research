"""Read-only report on the three pool jobs. Pass a new basename to save an evidence snapshot."""
from pathlib import Path
import os,json,sys,collections,subprocess,datetime,hashlib,shutil
p=Path(__file__).resolve().parent
d=p.parent
def load(f):return json.loads(f.read_bytes())
def stat():
 rows=load(p/'registry.json');qs=load(p/'queues.json')
 table={};prev={};ids={};bad=[];active={};done={};verified={};issues=[];summaries=[]
 for i,q in enumerate(qs):
  job=load(p/f'receipt-{i}.json')['job']
  ids[i]=job
  table[job]=dict(node=q['node'],total=len(q['queue']),active=0,finished=0,resumed=0,failures=0,reviewed=0)
  for k in q['queue']+q['read_only']:
   x=rows[k];prev[x['name'],x['i']]=(job,k)
 lines=subprocess.check_output(['squeue','-h','-r','-u','researcher','-o','%i|%j|%T|%N|%Z'],text=True)
 sched=[line.split('|') for line in lines.splitlines() if line.split('|')[-1] in (str(d),str(p))]
 live={x[0]:x[3] for x in sched if x[2]=='RUNNING'}
 for path in (p/'state').glob('*.json'):
  s=load(path)
  if s.get('idle') or s['job'] not in live:continue
  assert s['host']==live[s['job']] and prev[s['name'],s['i']]==(s['job'],s['slot'])
  active[s['slot']]=s
 for path in (p/'failures').glob('*.json'):
  s=load(path)
  issues.append(dict(name=s['name'],i=s['i'],job=s['job'],slot=s['slot'],phase=s['phase'],error=s['error'].strip().splitlines()[-1],reason=s.get('solver_stderr','').strip().splitlines()[-1:]));bad.append(s['slot'])
 for path in (p/'records').glob('*/*.json'):
  x=load(path);j=x['job'];k=x['slot'];source=x['source']
  assert k not in done and k not in verified and prev[x['name'],x['i']]==(j,k) and source['log_verified']
  if rows[k]['state']=='finished':
   verified[k]=j;table[j]['reviewed']+=1
   continue
  done[k]=j
  assert source['job']==j and source['solver']['resumed']==rows[k]['sweep']
  table[j]['finished']+=1
  if x['from_sweep']>0:table[j]['resumed']+=1
  if len(summaries)<8:summaries.append({t:x[t] for t in ('name','i','prior','from_sweep','actual_resumed','job','host','begin','end')})
 for x in issues:table[x['job']]['failures']+=1
 for k in set(active)-set(done)-set(bad):table[active[k]['job']]['active']+=1
 for j,v in table.items():v['waiting']=v['total']-v['finished']-v['failures']-v['active']
 rollup=collections.defaultdict(collections.Counter)
 for k,x in enumerate(rows):
  a=x['name'].split('_')
  state='retained' if x['state']=='finished' else 'complete' if k in done else 'failed' if k in bad else 'running' if k in active else 'waiting'
  rollup[a[0]+'_'+a[1]][state]+=1
 return dict(when=datetime.datetime.now().isoformat(timespec='seconds'),jobs=table,scheduler=sched,
             sizes=rollup,errors=issues,examples=summaries,freeGiB=shutil.disk_usage(d).free//2**30)
if __name__=='__main__':
 report=stat()
 if len(sys.argv)>1:
  assert Path(sys.argv[1]).name==sys.argv[1]
  with (p/sys.argv[1]).open('x') as f:json.dump(report,f,indent=1)
 for name,values in report.items():
  if name!='examples':print(name,json.dumps(values[:5] if name=='errors' else values))
 print('sample',report['examples'][:1])
