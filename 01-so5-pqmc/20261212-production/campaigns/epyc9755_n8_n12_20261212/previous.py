"""Audit both newly finished legacy groups, plus preflight compute-node Slurm interface."""
import sys,os,subprocess,json
from pathlib import Path
from dispatch import d,r,old,blas,pins,read,archive
output=d/('previous-'+os.environ['SLURM_JOB_ID'])
output.mkdir()
assert archive.digest(old/'release/freeze.sha256')==pins['previous']
env={k:v for k,v in os.environ.items() if not k.startswith(('SLURM_', 'SBATCH_'))}
test=subprocess.run(['sbatch','--test-only','-p','normal','-c1','--mem=500M','-t','00:02:00','-w',os.uname().nodename,'--wrap=true'],env=env,text=True,capture_output=True)
print('Slurm probe',test.returncode,test.stdout,test.stderr,flush=True)
groups=read(d/'pilot_inventory.json')
for name,entry in groups.items():
 if not name.startswith('pilot_N12_g0p9_theta23p04_'):continue
 group=Path(entry['old'])
 args=[sys.executable,'-B',d/'verify_group.py',old/'release',blas,group,output/(name+'.json')]
 if '--blocks' in (d/'verify_group.py').read_text():args+=['--blocks',output/(name+'.npz')]
 subprocess.run(args,check=True)
print('PASS')
