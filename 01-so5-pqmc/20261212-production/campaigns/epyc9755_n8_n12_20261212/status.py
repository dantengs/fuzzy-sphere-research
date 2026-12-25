"""Read the current queue and immutable receipts. Record each state separately."""
import sys,os,subprocess,json,datetime,collections,hashlib,shutil
from pathlib import Path
d=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_bytes())
def queue():
 out=subprocess.check_output(['squeue','-h','-r','-u',os.environ['USER'],'-o','%i|%j|%T|%N|%R'],text=True)
 return {k:[n,s,h,why] for k,n,s,h,why in (x.split('|',4) for x in out.splitlines())}
q=queue()
stats=collections.defaultdict(collections.Counter)
nodes=collections.Counter()
review=collections.Counter()
fail=[]
started=[]
when=datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat(timespec='seconds')
alljobs={}
ranges=collections.defaultdict(set)
for tag in ['pilot','first','control','wave1','wave2','wave3','wave4']:
 files=[d/tag/'jobs.json'] if tag in ['pilot','first','control'] else sorted((d/tag).glob('*/jobs.json'))
 for p in files:
  for row in read(p):
   a=Path(row['group'])
   x=a.name
   size='8' if '_N8_' in x else '12'
   family=tag+'-N'+size
   folder=d/'review'/tag/x
   counter=collections.Counter()
   for index in range(row['start'],row['end']+1):
    assert index not in ranges[x]
    ranges[x].add(index)
    job=f"{row['job']}_{index}"
    if job in q:
     name,state,node,why=q[job]
     assert name=='dq_run' and (state!='RUNNING' or node==row['node'])
     if state=='RUNNING':nodes[node]+=1
    else:
     chain=a/f'chain-{index}'
     logs=list((chain/'logs').glob('*.json'))
     state='UNCONFIRMED'
     if len(logs)==1:
      log=read(logs[0]);worker=a/'audit'/(log['slurm']['JOB_ID']+'.log')
      if log['status']=='COMPLETE' and log['exit_code']==0 and worker.exists() and worker.read_text().splitlines()[-1].startswith('exit=0 '):
       state='FINISHED_LOG'
      elif log['status']=='FAILED':state='FAILED'
     if state!='FINISHED_LOG':fail.append(job)
    counter[state]+=1;stats[family][state]+=1
   if (folder/'verify_job.json').exists():
    v=read(folder/'verify_job.json')['job']
    if v in q:state=q[v][1]
    else:
     log=folder/('verify-'+v+'.log')
     state='VERIFIED' if log.exists() and log.read_text().strip().endswith('DONE '+tag+' '+x) else 'CHECK_LOG'
     if state=='CHECK_LOG':fail.append(str(log))
   else:state='REGISTRATION_PENDING'
   review[state]+=1
   alljobs[row['job']]=dict(tag=tag,group=x,review=state,counts=dict(counter),node=row['node'],start=row['start'],end=row['end'])
result=dict(time=when,counts=stats,nodes=nodes,review=review,exceptions=fail,free_gib=shutil.disk_usage(d).free//2**30)
print(json.dumps(result,indent=1))
if len(sys.argv)>1:
 result['jobs']=alljobs
 path=d/sys.argv[1]
 assert path.parent==d
 with path.open('x') as f:json.dump(result,f,indent=2)
