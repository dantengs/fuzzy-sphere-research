"""Render, but never submit, the frozen import/synthetic preflight allocation."""
import argparse
import json
from pathlib import Path, PurePosixPath
import re
import shlex
from prepare_remote import CONSTRAINT, read_bundle, validate_resources, write


def portable(path):
    value=str(path)
    if not re.fullmatch(r'/[A-Za-z0-9_./-]+',value) or '..' in PurePosixPath(value).parts:
        raise ValueError('absolute portable path required')
    return value


def render(bundle,digest,output,python,resources):
    bundle,output,python=map(portable,(bundle,output,python))
    if not re.fullmatch('[0-9a-f]{64}',digest):raise ValueError('bundle digest')
    validate_resources(resources)
    q=shlex.quote
    private=str(PurePosixPath(output).parent)
    return f'''#!/bin/bash
#SBATCH --partition={resources['partition']}
#SBATCH --nodes=1
#SBATCH --constraint={CONSTRAINT}
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={resources['cpus_per_task']}
#SBATCH --mem={resources['memory']}
#SBATCH --time={resources['walltime']}
#SBATCH --no-requeue
#SBATCH --job-name={PurePosixPath(output).name}-preflight
#SBATCH --output={private}/%j.stdout
#SBATCH --error={private}/%j.stderr
set -euo pipefail
umask 077
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd {q(bundle)}
sha256sum -c --quiet SHA256SUMS
exec {q(python)} -B -E -s {q(bundle+'/tools/node_preflight.py')} --bundle {q(bundle)} --bundle-sha256 {q(digest)} --output {q(output)}
'''


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bundle',required=True,type=Path)
    p.add_argument('--bundle-sha256',required=True)
    p.add_argument('--output',required=True,type=Path)
    p.add_argument('--script',required=True,type=Path)
    a=p.parse_args()
    folder,meta=read_bundle(a.bundle,a.bundle_sha256)
    runtime=json.loads((folder/'evidence/runtime-inventory.json').read_text())
    parent=a.output.parent
    if parent.resolve()!=parent or not parent.is_dir() or parent.stat().st_mode & 0o077 or a.output.exists():
        raise ValueError('new output in existing private parent required')
    write(a.script,render(folder,a.bundle_sha256,a.output,runtime['executable'],meta['deployment_resources']['preflight']).encode(),0o400)


if __name__=='__main__':main()
