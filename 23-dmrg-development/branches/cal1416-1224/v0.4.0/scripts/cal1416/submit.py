"""Submit the frozen work once; only a successful QA job enables production."""
import hashlib
import subprocess
from pathlib import Path
from datetime import datetime

def sha(name):
    return hashlib.sha256(Path(name).read_bytes()).hexdigest()

def submit(point,role,idx,mem):
    node='example-node-384-'+str(idx)
    ticket=Path('logs')/(point+'-'+role+'.job')
    with ticket.open('x') as f:
        args=['sbatch','--parsable','--nodelist='+node,'--mem='+str(mem)+'G',
              '-c','32','--job-name='+point+'-'+role,'launch/run.sbatch',point,role,node,lock]
        job=subprocess.check_output(args,text=True).strip().split(';')[0]
        if not job.isdigit():
            raise RuntimeError(job)
        print(job,file=f)
    with open('submissions','a') as out:
        record=[datetime.now().astimezone().isoformat(),job,point,role,node,32,mem,lock]
        print(*record,file=out)
        print(*record,flush=True)

if __name__=='__main__':
    lock=sha('frozen.sha256')
    if Path('logs/qa.pass').read_text().strip()!=lock:
        raise RuntimeError('wrong QA')
    for manifest in ('frozen.sha256','inputs.sha256'):
        subprocess.run(['sha256sum','--quiet','-c',manifest],check=True)
    # Node RAM 376000 MiB. One 14 pair next to J, T on its own.
    submit('fine14','current',2,292)
    submit('fine14','stress',4,340)
    submit('fine14','pair',2,72)
    for point,node in [('center16',0),('high16',3),('low16',0)]:
        submit(point,'pair',node,64)
        submit(point,'current',node,148)
        submit(point,'stress',3 if point=='low16' else node,148)
