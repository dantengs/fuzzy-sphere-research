from pathlib import Path
import json
import shlex
import subprocess

root=Path(__file__).resolve().parent
campaign=json.loads((root/'alpha_final_campaign.json').read_text())
base=campaign['remote'];q=shlex.quote
jobs=[]
for n,p in campaign['profiles'].items():
    out=f'{base}/n{n}'
    command=(f'mkdir -p {q(out)} && sbatch --parsable --job-name=alpha-final-n{n} '
        f'--cpus-per-task={p["cpus"]} --mem={p["mem"]} --nodelist={q(p["node"])} '
        + ('--exclusive ' if p.get('exclusive') else '')
        +f'--output={q(out+"/slurm-%j.out")} {q(base+"/optimized/cluster/memory_final.sbatch")} '
        f'{q(base+"/baseline")} {q(base+"/optimized")} {n} {p["V0"]} {q(out)}')
    job=subprocess.check_output(['ssh','-o','BatchMode=yes','cluster-example',command],text=True).strip()
    item=dict(N=int(n),job=job,output=out,**p);jobs.append(item)
    with (root/'alpha_final_jobs.jsonl').open('a') as f:f.write(json.dumps(item)+'\n')
    print(json.dumps(item),flush=True)
