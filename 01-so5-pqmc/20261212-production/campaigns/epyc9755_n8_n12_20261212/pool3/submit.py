"""Submit precisely one non-array job to each of three explicitly named nodes."""
import hashlib,json,os,subprocess,sys
from pathlib import Path
p=Path(__file__).resolve().parent
d=p.parent
def h(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def read(f):return json.loads(f.read_bytes())
def save(f,obj):
 with f.open('x') as out:json.dump(obj,out,indent=2)
os.chdir(p)
transcript=['worker.py','merge.py','audit_chain.py','plan.py','inventory.py','registry.json','counts.json','config_sha.json','queues.json','pool.sbatch','../verify_group.py','../point.py','../final_pins.json']
pins={k:h(p/k) for k in transcript}
assert pins['../verify_group.py']=='a19c5426ae9499cd94dd2c67a055a3cbda2553c1bf3ff983ad9cd7a622faf91d'
assert pins['../point.py']=='c13bf5e4f6650f41533e11c89cd69aa0fb119584cfb310f6d0457a838a39fb57'
assert pins['registry.json']==read(p/'counts.json')['registry_sha256']
for name in transcript:
 if name.endswith('.py'):compile((p/name).read_bytes(),name,'exec')
if not (p/'install.json').exists():save(p/'install.json',pins)
assert read(p/'install.json')==pins
digest=h(p/'install.json')
queues=read(p/'queues.json')
assert len(queues)==3 and sum(len(q['queue']) for q in queues)==17480
rows=read(p/'registry.json')
assert all(rows[k]['state']!='finished' for q in queues for k in q['queue'])
assert sorted(k for q in queues for k in q['queue']+q['read_only'])==list(range(18464))
for line in subprocess.check_output(['squeue','-h','-u','researcher','-o','%i|%j|%Z'],text=True).splitlines():
 job,name,cwd=line.split('|')
 assert not (cwd==str(d) and name in ['dq_run','dq_verify','dq_join']),line
 if cwd==str(p):assert any(read(t)['job']==job for t in p.glob('receipt-*.json')),line
for i,q in enumerate(queues):
 assert q['node']=='example-node-384-'+str(i)
 dest=p/('receipt-%d.json'%i)
 if dest.exists():continue
 cmd=['sbatch','--parsable','--nodelist='+q['node'],'--chdir='+str(p),'--output='+str(p/'queue-%j.log'),str(p/'pool.sbatch'),str(i),digest]
 if sys.argv[1]!='submit':cmd.insert(1,'--test-only')
 proc=subprocess.run(cmd,capture_output=True,text=True)
 print(q['node'],proc.stdout.strip(),proc.stderr.strip(),flush=True)
 proc.check_returncode()
 if sys.argv[1]=='submit':
  job=proc.stdout.strip().split(';')[0]
  assert job.isdigit()
  save(dest,dict(node=q['node'],job=job,cmd=cmd,install_sha256=digest,count=len(q['queue'])))
