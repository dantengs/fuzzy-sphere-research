"""Prepare a new Linux run from a verified bundle; never run or submit workers."""
import argparse
import hashlib
import importlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shlex
import shutil
import sys
import time

CONSTRAINT='epyc9755'

def sha(data):return hashlib.sha256(data).hexdigest()
def encoded(value):return (json.dumps(value,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()

def read_bundle(folder, expected):
    folder=Path(folder).resolve(strict=True)
    raw=(folder/'bundle.json').read_bytes()
    if sha(raw)!=expected:raise ValueError('bundle manifest mismatch')
    meta=json.loads(raw)
    if meta['schema']!='isolated-role-bundle/1':raise ValueError('bundle schema')
    nodes=list(folder.rglob('*'))
    if any(p.is_symlink() for p in nodes):raise ValueError('bundle symlinks prohibited')
    actual={p.relative_to(folder).as_posix() for p in nodes if p.is_file()}
    if actual != set(meta['files'])|{'bundle.json','SHA256SUMS'}:raise ValueError('bundle file inventory mismatch')
    for name,digest in meta['files'].items():
        parts=PurePosixPath(name)
        if parts.is_absolute() or '..' in parts.parts or '\\' in name:raise ValueError('bundle path')
        path=folder/name
        if path.is_symlink() or folder not in path.resolve().parents or sha(path.read_bytes())!=digest:
            raise ValueError('bundle source mismatch')
    return folder,meta

def runtime_check(record):
    python=record['executable']
    if not PurePosixPath(python).is_absolute() or sys.executable!=python:raise ValueError('dedicated interpreter required')
    if sys.version!=record['python'] or (Path(python).parent.parent/'pyvenv.cfg').read_text()!=record['pyvenv_config']:
        raise ValueError('frozen interpreter version or venv configuration mismatch')
    if sha(Path(python).read_bytes())!=record['interpreter_sha256']:
        raise ValueError('frozen interpreter bytes mismatch')
    actual={}
    for name in ('numpy','scipy','cryptography'):
        module=importlib.import_module(name)
        data={'version':module.__version__,'path':module.__file__}
        if data!=record['modules'][name]:raise ValueError('runtime module mismatch: '+name)
        actual[name]=data
    pths=list((Path(python).parent.parent/'lib').glob('python*/site-packages/*.pth'))
    matched=[p for p in pths if sha(p.read_bytes())==record['pth_sha256']]
    if len(matched)!=1:raise ValueError('dedicated pth binding mismatch')
    return {'executable':sys.executable,'interpreter_sha256':sha(Path(sys.executable).read_bytes()),
            'version':sys.version,'modules':actual,'pth':str(matched[0]),'pth_sha256':record['pth_sha256']}

def write(path,data,mode=0o600):
    with path.open('xb') as stream:
        stream.write(data);stream.flush();os.fsync(stream.fileno())
    path.chmod(mode)

def validate_resources(item):
    if not re.fullmatch(r'[A-Za-z0-9_-]+',item['partition']) or type(item['cpus_per_task']) is not int or item['cpus_per_task']<1:
        raise ValueError('invalid resource declaration')
    if not re.fullmatch(r'[1-9][0-9]*[KMGT]?',item['memory']) or not re.fullmatch(r'[0-9:-]+',item['walltime']):
        raise ValueError('explicit memory and Slurm walltime required')

def node_selection(path,expected,bundle_hash,python):
    path=Path(path)
    if path.is_symlink() or not path.is_file():raise ValueError('node selection file')
    raw=path.read_bytes()
    if sha(raw)!=expected:raise ValueError('node selection digest')
    data=json.loads(raw)
    if data['schema']!='compute-preflight-selection/1' or data['process']!='preflight-passed' or data['bundle_sha256']!=bundle_hash or data['python']!=python or data['constraint']!=CONSTRAINT:
        raise ValueError('node selection identity')
    if not re.fullmatch(r'epyc9755-[A-Za-z0-9-]+',data['node']) or not str(data['job']).isdecimal() or not re.fullmatch('[0-9a-f]{64}',data['sealed_sha256']):
        raise ValueError('node selection allocation')
    return raw,data

def render_script(run,role,manifest_hash,resources,python,node):
    validate_resources(resources)
    if not re.fullmatch(r'epyc9755-[A-Za-z0-9-]+',node):raise ValueError('registered epyc9755 node required')
    q=shlex.quote
    source=run/'sources'/role
    return f'''#!/bin/bash
#SBATCH --partition={resources['partition']}
#SBATCH --nodes=1
#SBATCH --constraint={CONSTRAINT}
#SBATCH --nodelist={node}
#SBATCH --no-requeue
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={resources['cpus_per_task']}
#SBATCH --mem={resources['memory']}
#SBATCH --time={resources['walltime']}
#SBATCH --job-name={run.name}-{role}
#SBATCH --output={run}/private/{role}/%j.stdout
#SBATCH --error={run}/private/{role}/%j.stderr
set -euo pipefail
umask 077
test -z "${{SLURM_ARRAY_TASK_ID:-}}"
test "${{SLURM_RESTART_COUNT:-0}}" = 0
test "$(hostname -s)" = {q(node)}
export GK_JOB="${{SLURM_JOB_ID:?}}"
export GK_MANIFEST={q(manifest_hash)}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd {q(str(run))}
sha256sum -c --quiet deployment.sha256
exec 3< {q(str(run/'keys'/(role+'.key')))}
exec {q(python)} -B -E -s {q(str(source/'supervisor.py'))} {q(str(run/'manifests'/(role+'.json')))} {q(str(run/'receipts'/role/'receipt.boxlines'))}
'''

def prepare(bundle,expected,run,resources,submitted,selection_path,selection_sha256):
    if os.name!='posix':raise RuntimeError('Linux preparation required')
    os.umask(0o077)
    bundle,meta=read_bundle(bundle,expected)
    run=Path(run)
    if not run.is_absolute() or run.exists() or not re.fullmatch(r'/[A-Za-z0-9_./-]+',str(run)) or '..' in run.parts:
        raise ValueError('new absolute portable run path required')
    if not re.fullmatch(r'[A-Za-z0-9_-]+',run.name):raise ValueError('portable run name required')
    if resources!=meta['deployment_resources']:raise ValueError('resources differ from frozen deployment mapping')
    for role in ('mc','ed','audit','preflight'):validate_resources(resources[role])
    if not submitted:raise ValueError('submission receipt label required')
    runtime=runtime_check(json.loads((bundle/'evidence/runtime-inventory.json').read_text()))
    python=runtime['executable']
    selection_raw,selection=node_selection(selection_path,selection_sha256,expected,python)
    from cryptography.fernet import Fernet
    run.mkdir(mode=0o700,exist_ok=False)
    for name in ('keys','private','receipts','attempts','sources','manifests','scripts','audit_sources','evidence','tools'):
        (run/name).mkdir(mode=0o700)
    for role in ('mc','ed'):
        for group in ('private','receipts','sources'):(run/group/role).mkdir(mode=0o700)
    for name in meta['files']:
        group,rest=name.split('/',1)
        destination=(run/'sources'/group/rest if group in ('mc','ed') else
                     run/'audit_sources'/rest if group=='audit' else run/group/rest)
        destination.parent.mkdir(parents=True,exist_ok=True)
        write(destination,(bundle/name).read_bytes(),0o400)
    write(run/'bundle.json',(bundle/'bundle.json').read_bytes(),0o400)
    write(run/'evidence/node-selection.json',selection_raw,0o400)
    manifests={}
    for role in ('mc','ed'):
        key=Fernet.generate_key()
        if len(key)!=44:raise RuntimeError('library key framing')
        write(run/'keys'/(role+'.key'),key)
        sources={p.name:sha(p.read_bytes()) for p in (run/'sources'/role).iterdir() if p.is_file()}
        if set(sources)!={n.split('/',1)[1] for n in meta['files'] if n.startswith(role+'/')}:
            raise ValueError('role source inventory mismatch')
        manifest=dict(role=role,entry=meta['entries'][role],sources=sources,python=python,
                      target=str(run/'attempts'/role),attempt=run.name+'-'+role,
                      image=expected,config=meta['plan_sha256'],key_id=sha(key),submitted=submitted,
                      reference_sha256=meta['reference_sha256'],resources=resources[role],runtime=runtime,
                      source_commits=meta['source_commits'],prepared_unix=time.time(),
                      node=selection['node'],constraint=CONSTRAINT,node_selection_sha256=selection_sha256)
        raw=encoded(manifest);manifests[role]=sha(raw)
        write(run/'manifests'/(role+'.json'),raw,0o400)
        write(run/'scripts'/(role+'.sbatch'),render_script(run,role,sha(raw),resources[role],python,selection['node']).encode(),0o400)
    if (run/'keys/mc.key').read_bytes()==(run/'keys/ed.key').read_bytes():raise RuntimeError('independent key generation failed')
    record=dict(kind='infrastructure_only',bundle_sha256=expected,run_directory=str(run),
                manifests=manifests,resources=resources,runtime=runtime,submitted_label=submitted,
                scripts={r:str(run/'scripts'/(r+'.sbatch')) for r in ('mc','ed')},
                review_hashes=meta['reviews'],reference_sha256=meta['reference_sha256'],plan_sha256=meta['plan_sha256'],
                node=selection['node'],constraint=CONSTRAINT,node_selection_sha256=selection_sha256)
    write(run/'PREPARED.json',encoded(record),0o400)
    files=sorted(p for p in run.rglob('*') if p.is_file())
    lines=[sha(p.read_bytes())+'  '+str(p) for p in files]
    lines += [runtime['interpreter_sha256']+'  '+python,runtime['pth_sha256']+'  '+runtime['pth']]
    write(run/'deployment.sha256',('\n'.join(lines)+'\n').encode(),0o400)
    fd=os.open(run,os.O_RDONLY)
    try:os.fsync(fd)
    finally:os.close(fd)
    return record

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle',required=True,type=Path)
    parser.add_argument('--bundle-sha256',required=True)
    parser.add_argument('--run',required=True,type=Path)
    parser.add_argument('--resources-json',required=True,type=Path)
    parser.add_argument('--submitted-label',required=True)
    parser.add_argument('--node-selection',required=True,type=Path)
    parser.add_argument('--node-selection-sha256',required=True)
    args=parser.parse_args()
    resources=json.loads(args.resources_json.read_text('utf8'))
    result=prepare(args.bundle,args.bundle_sha256,args.run,resources,args.submitted_label,args.node_selection,args.node_selection_sha256)
    print(json.dumps({'kind':result['kind'],'run_directory':result['run_directory'],'manifests':result['manifests'],'scripts':result['scripts']},sort_keys=True))

if __name__=='__main__':main()
