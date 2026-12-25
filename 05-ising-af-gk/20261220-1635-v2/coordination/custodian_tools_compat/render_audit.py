"""Render a private one-use audit job from externally pinned infrastructure config."""
import argparse
from pathlib import Path
import re
import shlex
import launch


def render(config_path,config_digest,launcher,launcher_digest,authorization_digest):
    cfg=launch.configure(config_path,config_digest)
    launch.checked(Path(launcher),launcher_digest)
    for value in (launcher_digest,authorization_digest):
        launch.need(re.fullmatch('[0-9a-f]{64}',value) is not None,'explicit digest')
    root=launch.ROOT;budget=cfg['deployment_resources']['audit']
    launch.need(re.fullmatch(r'[A-Za-z0-9_-]+',budget['partition']) is not None and type(budget['cpus_per_task']) is int and budget['cpus_per_task']>0,'audit resource declaration')
    launch.need(re.fullmatch(r'[1-9][0-9]*[KMGT]?',budget['memory']) is not None and re.fullmatch(r'[0-9:-]+',budget['walltime']) is not None,'audit memory/time')
    launch.need(Path(launcher)==root/'launch.py' and Path(config_path)==root/'config.json','registered launcher/config location')
    q=shlex.quote
    return f'''#!/bin/bash
#SBATCH --partition={budget['partition']}
#SBATCH --nodes=1
#SBATCH --constraint=epyc9755
#SBATCH --nodelist={launch.NODE}
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={budget['cpus_per_task']}
#SBATCH --mem={budget['memory']}
#SBATCH --time={budget['walltime']}
#SBATCH --no-requeue
#SBATCH --job-name=ising-gk-v2-custody
#SBATCH --output={root}/%j.stdout
#SBATCH --error={root}/%j.stderr
set -euo pipefail
umask 077
ulimit -c 0
cd {q(str(root))}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
printf '%s  %s\n' {q(launcher_digest)} launch.py {q(config_digest)} config.json | sha256sum -c --quiet -
exec {q(launch.PY)} -B -E -s ./launch.py ./config.json {q(config_digest)} {q(authorization_digest)}
'''


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('config','config-sha256','launcher','launcher-sha256','authorization-sha256','output'):p.add_argument('--'+name,required=True)
    a=p.parse_args()
    data=render(a.config,a.config_sha256,a.launcher,a.launcher_sha256,a.authorization_sha256).encode()
    with Path(a.output).open('xb') as f:f.write(data)


if __name__=='__main__':main()
