"""Join the two independently advanced ladders and the six independent controls at each point."""
from pathlib import Path
import subprocess,sys,json,os,hashlib,shlex
d=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
stages=['first','wave1','wave2','wave3','wave4']
def needs(key,idx):
 for mode in ['gaussian','zeros']:
  yield d/'review'/stages[idx]/f'main_{key}_{mode}'
  if idx==0:
   for kind in ['hotter','deeper','halfdt']:yield d/'review/control'/f'{kind}_{key}_{mode}'
def complete(folder):
 jid=read(folder/'verify_job.json')['job']
 p=folder/f'verify-{jid}.log'
 return (folder/'result.json').exists() and p.is_file() and p.read_text().strip().endswith('DONE '+folder.parent.name+' '+folder.name)
def schedule(key,idx,node):
 folder=d/'points'/key
 ids=[read(t/'verify_job.json')['job'] for t in needs(key,idx) if not complete(t)]
 assert all(s.isdigit() for s in ids)
 cmd=['sbatch','--parsable','-p','normal','-N1','-c1','--mem=1100M','--hint=nomultithread','-t','00:30:00',
      '-w',node,'-D',str(d),'-o',str(folder/'join-%j.log'),'-J','dq_join']
 if ids:cmd.append('--dependency=afterany:'+':'.join(ids))
 inner=['env','OPENBLAS_NUM_THREADS=1','OMP_NUM_THREADS=1',sys.executable,'-B',str(d/'finish.py'),key,str(idx),node]
 cmd+=['--wrap='+shlex.join(inner)]
 f=folder/('stage%d.json'%idx)
 assert not f.exists()
 proc=subprocess.run(cmd,capture_output=True,text=True,check=True)
 row=dict(key=key,stage=idx,node=node,job=proc.stdout.strip().split(';')[0],cmd=cmd)
 with f.open('x') as w:json.dump(row,w)
 return row
if __name__=='__main__':
 for name,code in read(d/'finish_pins.json').items():assert sha(d/name)==code
 if sys.argv[1]=='install':
  keys=sorted({n.removeprefix('main_').removesuffix('_gaussian') for n in read(d/'streams.json') if n.startswith('main_') and n.endswith('_gaussian')})
  assert len(keys)==16
  rows=[]
  for i,key in enumerate(keys):
   f=d/'points'/key
   f.mkdir(exist_ok=True,parents=True)
   rows.append(read(f/'stage0.json') if (f/'stage0.json').exists() else schedule(key,0,f'example-node-384-{i%5}'))
  with (d/'joins.json').open('x') as s:json.dump(rows,s,indent=2)
  print([row['job'] for row in rows])
 else:
  key,idx,node=sys.argv[1:];idx=int(idx)
  rec=read(d/'points'/key/f'stage{idx}.json')
  assert os.environ['SLURM_JOB_ID']==rec['job'] and os.uname().nodename.split('.')[0]==node==rec['node']
  for k in list(os.environ):
   if k.startswith(('SBATCH_','SLURM_')):del os.environ[k]
  for folder in needs(key,idx):assert complete(folder),folder
  if idx<4:print(schedule(key,idx+1,node))
  else:subprocess.run([sys.executable,'-B',d/'point.py',key],check=True)
