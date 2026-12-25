"""After an array ends, verify all raw data. Only extend the same immutable main group, never retry."""
import os,sys,subprocess,json,hashlib,shutil,shlex
from pathlib import Path
from dispatch import campaign,d,r,archive,pins,snap,read,blas,plan,tests
tables=['first','wave1','wave2','wave3','wave4']
def validate():
 assert sys.flags.optimize==0
 scripts=read(d/'pipeline_pins.json')
 for k,v in scripts.items(): assert archive.digest(d/k)==v,k
def savedir(tag,name):
 return d/'review'/tag/name
def schedule(tag,row):
 node=row['node']
 assert node in [f'example-node-384-{i}' for i in range(5)]
 a=Path(row['group'])
 folder=savedir(tag,a.name)
 folder.mkdir(exist_ok=False,parents=True)
 assert row['job'].isdigit() and a.is_relative_to(d/tag)
 archive.write_json(folder/'source.json',row)
 log=str(folder/'verify-%j.log')
 args=['sbatch','--parsable','-p','normal','-N1','-n1','-c1','--mem=1100M','--hint=nomultithread','-t','01:00:00','-w',node,'-J','dq_verify','-D',str(d),'-o',log]
 job=['env','OMP_NUM_THREADS=1','OPENBLAS_NUM_THREADS=1',sys.executable,'-B',str(d/'pipeline.py'),'verify',tag,a.name]
 if len(list((a/'audit').glob('*.log')))==row['end']-row['start']+1 and all('\nexit=' in p.read_text() for p in (a/'audit').glob('*.log')):
  pass
 else:args.append('--dependency=afterany:'+row['job'])
 args+=['--wrap='+shlex.join(job)]
 proc=subprocess.run(args,text=True,capture_output=True,check=True)
 rec=dict(job=proc.stdout.strip().split(';')[0],cmd=args,node=node,group=a.name,tag=tag,array=row['job'])
 assert rec['job'].isdigit()
 archive.write_json(folder/'verify_job.json',rec)
 return rec
def launch(tag,name):
 '''One disjoint chunk per invocation. The immutable config fixes the RNG namespace.'''
 (i,item),=[(i,item) for i,slot in enumerate(plan(tag)) for item in slot['points'] if item['config']==name+'.json']
 base=d/tag/name
 out=base/'batch'
 node=f'example-node-384-{i}'
 p=dict(points=[item])
 campaign.campaign(r,blas,out,p,expected_snapshot=snap)
 base.mkdir(exist_ok=False,parents=True)
 campaign.campaign(r,blas,out,p,mode='submit',node=node,expected_snapshot=snap)
 group=out/name
 receipt,=(group/'audit').glob('*.json')
 a=read(receipt)
 assert a['chain_ids']==item['chains'] and a['exit_code']==0 and a['release_sha256']==snap
 row=dict(group=str(group),node=node,job=a['job'].split(';')[0],start=min(item['chains']),end=max(item['chains']),receipt=archive.digest(receipt),campaign=archive.digest(out/'campaign.json'))
 archive.write_json(base/'jobs.json',[row])
 follow=schedule(tag,row)
 print('submitted',row,follow['job'],flush=True)
def run(tag,name):
 validate()
 dest=savedir(tag,name)
 info=read(dest/'source.json')
 ticket=read(dest/'verify_job.json')
 assert os.getenv('SLURM_JOB_ID')==ticket['job'] and ticket['array']==info['job']
 assert os.uname().nodename.split('.')[0]==info['node']==ticket['node']
 for k in list(os.environ):
  if k.startswith(('SBATCH_','SLURM_')): del os.environ[k]
 a=Path(info['group'])
 assert a.name==name and a.is_relative_to(d/tag)
 assert archive.digest(a.parent/'campaign.json')==info['campaign']
 assert archive.digest(next((a/'audit').glob('*.json')))==info['receipt']
 report=dest/'result.json'
 if not report.exists():
  subprocess.run([sys.executable,'-B',d/'verify_group.py',r,blas,a,report,'--blocks',dest/'blocks.npz'],check=True)
 z=read(report)
 assert archive.digest(dest/'blocks.npz')==z['block_file']['sha256']
 assert z['verification']=='PASS_INPUTS_LOGS_RAW_BLOCK_SUMS' and z['binding']['array_job']==info['job']
 assert z['binding']['release_sha256']==snap and z['binding']['binary_sha256']==pins['binary']
 ids=list(range(info['start'],info['end']+1))
 assert [v['chain_id'] for v in z['chains']]==ids and z['measurements']==360*len(ids)
 assert all(v['node'].split('.')[0]==info['node'] for v in z['chains'])
 assert z['verifier_sha256']==archive.digest(d/'verify_group.py')
 print('verified',tag,name,len(ids),flush=True)
 if tag in tables:
  j=tables.index(tag)
  assert name.startswith('main_') and (info['start'],info['end'])==[(0,15),(16,143),(144,271),(272,399),(400,511)][j]
  if j+1<len(tables):
   assert shutil.disk_usage(d).free>=400*1024**3,'low disk: review before launching additional chunks'
   assert (d/'re12-26255.log').read_text().strip().endswith('PASS')
   launch(tables[j+1],name)
  else:
   subprocess.run([sys.executable,'-B',d/'summarize.py',name],check=True)
 else:
  subprocess.run([sys.executable,'-B',d/'summarize.py',name],check=True)
 print('DONE',tag,name,flush=True)
def install():
 tests()
 for tag in ['first','pilot','control']:
  rows=read(d/tag/'jobs.json')
  assert len(rows)=={'first':32,'pilot':34,'control':96}[tag]
  recs=[]
  for row in rows:
   dst=savedir(tag,Path(row['group']).name)
   recs.append(read(dst/'verify_job.json') if (dst/'verify_job.json').exists() else schedule(tag,row))
  archive.write_json(d/(tag+'-verify.json'),recs)
  print(tag,len(recs),recs[0]['job'],recs[-1]['job'],flush=True)
if __name__=='__main__':
 if sys.argv[1]=='install':
  validate()
  install()
 elif sys.argv[1]=='verify':run(*sys.argv[2:])
 else:raise ValueError(sys.argv)
