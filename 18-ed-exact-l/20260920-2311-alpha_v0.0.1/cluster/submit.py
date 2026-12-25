#!/usr/bin/env python3
"""Submit one sequential, homogeneous-node N9 scaling campaign after a passed smoke."""
import argparse
import csv
from pathlib import Path
import subprocess

p = argparse.ArgumentParser()
p.add_argument('deploy', type=Path)
p.add_argument('results', type=Path)
p.add_argument('--smoke-job', required=True)
a = p.parse_args()
a.results.mkdir(parents=True, exist_ok=True)
configs = [(f'inner_c{c:02d}', 'inner', c, 1, 16) for c in (1,2,4,8,16,32)]
configs += [(f'outer_c{c:02d}', 'outer', c, c, max(16,4*c)) for c in (1,2,4,8)]
configs += [('batch_inner_c08', 'batch_inner', 8, 1, 16)]
ids = []
dependency = 'afterok:' + a.smoke_job
with (a.results/'jobs.tsv').open('x', newline='') as stream:
    writer = csv.writer(stream, delimiter='\t')
    writer.writerow(['name','job_id','cores','memory_GiB','mode','workers'])
    for name,mode,cores,workers,mem in configs:
        out = a.results/name
        out.mkdir(exist_ok=True)
        cmd = ['sbatch','--parsable','--nodelist=epyc7j13-256-0',f'--job-name=FS9_{name}',
               f'--cpus-per-task={cores}',f'--mem={mem}G',f'--dependency={dependency}',
               f'--output={out}/slurm-%j.out',str(a.deploy/'cluster/run.sbatch'),
               str(a.deploy),str(out),mode,str(cores),str(workers),'9']
        jid = subprocess.check_output(cmd, text=True).strip().split(';')[0]
        ids.append(jid)
        writer.writerow([name,jid,cores,mem,mode,workers])
        stream.flush()
        print(name, jid, flush=True)
        dependency = 'afterany:' + jid
    cmd = ['sbatch','--parsable','--job-name=FS9_summary',
           '--dependency=afterany:' + ':'.join(ids),f'--output={a.results}/collect-%j.out',
           str(a.deploy/'cluster/collect.sbatch'),str(a.deploy),str(a.results),','.join(ids)]
    jid = subprocess.check_output(cmd, text=True).strip().split(';')[0]
    writer.writerow(['summary',jid,1,1,'collect',0])
    print('summary',jid,flush=True)
