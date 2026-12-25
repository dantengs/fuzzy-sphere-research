"""One Slurm allocation on each of three hosts. No sbatch or srun calls inside."""
from pathlib import Path
import collections,contextlib,datetime,functools,hashlib,io,json,os,sys,subprocess,shutil,time,traceback,multiprocessing as mp,fcntl
P=Path(__file__).resolve().parent
D=P.parent
R=D/'frozen'
B=Path('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so')
def read(p):return json.loads(p.read_bytes())
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def now():return datetime.datetime.now().isoformat(timespec='seconds')
def verify_install():
 assert sys.flags.optimize==0 and h(P/'install.json')==os.environ['POOL_SHA']
 for name,digest in read(P/'install.json').items():
  assert h(P/name)==digest,name
 assert h(R/'freeze.sha256')=='25d9536083beac1a9608c2245d502579e904b2c0ad3b8d6cb488c36adb99b3ff'
 subprocess.run(['sha256sum','--quiet','-c','freeze.sha256'],cwd=R,check=True)
verify_install()
sys.path[:0]=[str(R/'src'),str(P),str(D)]
import numpy as np
from frontend import config,archive,run
from audit_chain import audit
assert config.IMPLEMENTATION_REVISION==4
assert Path(run.__file__).resolve()==R/'src/frontend/run.py'
idx=int(sys.argv[1])
queue=read(P/'queues.json')[idx]
machine=queue['node']
job=os.environ['SLURM_JOB_ID']
assert os.uname().nodename.split('.')[0]==machine=='example-node-384-'+str(idx)
assert os.environ['SLURM_JOB_NUM_NODES']=='1' and not os.getenv('SLURM_ARRAY_TASK_ID')
assert int(os.environ['SLURM_CPUS_PER_TASK'])==queue['logical_cpus']==240
assert os.environ['OPENBLAS_CORETYPE']=='Zen' and os.environ['NPY_DISABLE_CPU_FEATURES']=='AVX512F'
os.environ['DQCP_SNAPSHOT']=h(R/'freeze.sha256')
rows=read(P/'registry.json')
digests=read(P/'config_sha.json')
cfgs={name:read(R/'src/configs'/(name+'.json')) for name in digests}
def cores():
 found={}
 for cpu in sorted(os.sched_getaffinity(0)):
  topo=Path('/sys/devices/system/cpu')/f'cpu{cpu}'/'topology'
  key=(int((topo/'physical_package_id').read_text()),int((topo/'core_id').read_text()))
  found.setdefault(key,cpu)
 return list(found.values())
def init(coreQ):
 global core
 core=coreQ.get()
 os.sched_setaffinity(0,{core})
 assert os.sched_getaffinity(0)=={core}
def stats_path(id):
 return P/'state'/f'{idx}-{id}.json'
@functools.lru_cache(None)
def static(n,rel,theta,geometry):
 return config.static_tables(dict(n=n,relatives=list(rel),bridge_theta0=theta,bridge_geometry=geometry))
def write(dest,val):archive.write_json(dest,val)
def process(k):
 x=rows[k];name=x['name'];j=x['i']
 f=D/x['path']
 prefix=P/'records'/name/str(j)
 status=dict(slot=k,name=name,i=j,job=job,host=machine,cpu=core,pid=os.getpid(),begin=now(),prior=x['state'],from_sweep=x['sweep'])
 phase='inspect'
 try:
  assert f.resolve().is_relative_to(D) and f.parent.name==name and f.name==f'chain-{j}'
  if prefix.with_suffix('.json').exists():
   rec=read(prefix.with_suffix('.json'))
   assert rec['source']['log_verified'] and rec['blocks_sha256']==h(prefix.with_suffix('.npz'))
   return ('existing',k)
  cfg=dict(cfgs[name],chain_id=j)
  st=static(cfg['n'],tuple(cfg['relatives']),cfg['bridge_theta0'],cfg['bridge_geometry'])
  tensors=config.tensors(cfg,st)
  payload,problem,runid,_=config.encode(cfg,tensors)
  inputsha=hashlib.sha256(payload).hexdigest()
  if 'input' in x:
   assert inputsha==x['input'] and runid==x['run_id'] and h(f/'input.bin')==inputsha
  status.update(run_id=runid,input_sha256=inputsha)
  if x['state'] not in ('finished','final_pending_audit'):
   phase='startup'
   total=cfg['warmup']+3*cfg['block_length']*cfg['measure_every']
   latest=f/'checkpoints/latest'
   start=x['sweep']
   if latest.exists():
    current=latest.read_text().strip()
    assert current.isdigit()
    a=f/'checkpoints'/current
    rec=read(a/'manifest.json')
    assert (a/'COMPLETE').read_text().strip()==h(a/'manifest.json')
    assert rec['run_id']==runid and rec['input_sha256']==inputsha and rec['sweep']>=start
    if rec['sweep']==start and 'sha' in x:assert rec['sha256']==x['sha']
    start=rec['sweep']
   else:assert start==0
   if start<total:
    phase='solver'
    if shutil.disk_usage(P).free<250*2**30:raise RuntimeError('disk reserve reached')
    status['from_sweep']=start
    write(stats_path(core),status)
    os.environ['DQCP_CONFIG_SHA256']=digests[name]
    with (P/'logs'/name/f'{j}-{job}.txt').open('a') as log,contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
     print(json.dumps(status),flush=True)
     run.launch(cfg,f,R/'build/dqcp_cpu',B,frozen=(st,inputsha))
  phase='audit'
  source,blocks=audit(f,cfg,R,B,st)
  assert source['log_verified'] and source['run_id']==runid
  if x['state']=='finished':assert source['checkpoint_sha256']==x['sha'] and x['exit0']
  elif source['job']==job:
   status['actual_resumed']=source['solver']['resumed']
   assert source['node'].split('.')[0]==machine and source['solver']['resumed']==status['from_sweep']
  buf=io.BytesIO()
  np.savez_compressed(buf,**blocks)
  archive.atomic(prefix.with_suffix('.npz'),buf.getvalue())
  status.update(end=now(),source=source,blocks_sha256=hashlib.sha256(buf.getvalue()).hexdigest())
  write(prefix.with_suffix('.json'),status)
  return ('read_only' if x['state']=='finished' else 'complete',k)
 except Exception:
  err=traceback.format_exc()
  status.update(phase=phase,error=err,end=now())
  for lf in sorted((f/'logs').glob('*.stderr')):
   if lf.stem not in x.get('logs',{}):status['solver_stderr']=lf.read_text()[-1800:]
  write(P/'failures'/f'{name}-{j}-{job}.json',status)
  print('ERROR',name,j,phase,err[-450:],status.get('solver_stderr','')[-200:],flush=True)
  return ('failed',k)
 finally:
  if x['state']!='finished':write(stats_path(core),dict(job=job,host=machine,cpu=core,idle=True,end=now()))
def verify_previous(indices):
 result=collections.Counter()
 for k in indices:result[process(k)[0]]+=1
 return result
def finish():
 # All three queue receipts are written atomically. The last shard computes the cross-node estimates locally.
 with (P/'join.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  if not all((P/f'done-{i}.json').exists() for i in range(3)):return
  if not (P/'merged.json').exists():
   subprocess.run([sys.executable,'-B',str(P/'merge.py')],cwd=P,check=True)
if __name__=='__main__':
 cpus=cores()
 count=queue['logical_cpus']
 print(now(),job,machine,'visible physical cores',len(cpus),'requested',count,flush=True)
 assert len(cpus)>=count
 cpus=cpus[:count]
 with (P/f'node-{idx}.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  assert not (P/f'done-{idx}.json').exists()
  ctx=mp.get_context('fork')
  available=ctx.Queue()
  for cpu in cpus:available.put(cpu)
  info=dict(start=now(),job=job,node=machine,workers=count,cpus=cpus,total=len(queue['queue']),audit_only=len(queue['read_only']),pin=os.environ['POOL_SHA'])
  progress=P/f'progress-{idx}.json'
  counts=collections.Counter()
  write(progress,info)
  # Test one real retained chain before any launches.
  core=cpus[0]
  check=process(queue['read_only'][0])
  print('retained chain audit',check,flush=True)
  assert check[0] in ('read_only','existing')
  counts[check[0]]+=1
  with ctx.Pool(count,initializer=init,initargs=(available,)) as workers:
   old=workers.apply_async(verify_previous,(queue['read_only'][1:],))
   for n,(status,k) in enumerate(workers.imap_unordered(process,queue['queue'],chunksize=1),1):
    counts[status]+=1
    if old is not None and old.ready():
     counts.update(old.get());old=None
    if n<=10 or n%10==0 or status=='failed':
     write(progress,dict(info,asof=now(),counts=dict(counts),processed=n))
     print(now(),n,status,k,dict(counts),flush=True)
   if old is not None:counts.update(old.get())
  final=dict(info,asof=now(),counts=dict(counts),processed=len(queue['queue']))
  write(progress,final)
  write(P/f'done-{idx}.json',final)
  finish()
  print('END',final['counts'],flush=True)
  if counts['failed']:sys.exit(1)
