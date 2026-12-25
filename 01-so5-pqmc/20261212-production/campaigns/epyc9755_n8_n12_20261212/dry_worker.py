import os,sys,subprocess
from dispatch import d,plan,campaign,r,blas,snap
print(os.uname(),flush=True)
env={k:v for k,v in os.environ.items() if not k.startswith(('SLURM_', 'SBATCH_'))}
for i,tab in enumerate(plan('wave1')):
 campaign.campaign(r,blas,d/'wave1'/f'node{i}',tab,expected_snapshot=snap)
 print(i,tab['points'][0]['config'],flush=True)
test=subprocess.run(['sbatch','--test-only','-p','normal','-c1','--mem=500M','-t','00:02:00','-w','example-node-384-1','--wrap=true'],env=env,text=True,capture_output=True)
print('Slurm probe',test.returncode,test.stdout,test.stderr,flush=True)
