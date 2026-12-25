"""Fresh-namespace transfer and Python runtime creation only; no science or Slurm."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import shlex
import subprocess

REMOTE=r'''
import base64,hashlib,json,os,subprocess,sys
from pathlib import Path
q=json.load(sys.stdin);ops=Path(q['ops']);os.umask(0o077)
if not ops.is_absolute() or '..' in ops.parts or ops.exists() or ops.parent.resolve()!=ops.parent:raise ValueError('fresh canonical OPS required')
ops.mkdir(mode=0o700)
for name,item in q['files'].items():
 if name not in ('prepare_runtime.py','runtime-baseline.json'):raise ValueError('infrastructure file whitelist')
 data=base64.b64decode(item['base64'],validate=True)
 if hashlib.sha256(data).hexdigest()!=item['sha256']:raise ValueError('transfer digest')
 with (ops/name).open('xb') as f:f.write(data);f.flush();os.fsync(f.fileno())
 (ops/name).chmod(0o400)
cmd=[sys.executable,'-B','-E','-s',str(ops/'prepare_runtime.py'),'--ops',str(ops),'--baseline',str(ops/'runtime-baseline.json'),
     '--baseline-sha256',q['files']['runtime-baseline.json']['sha256'],'--interpreter-sha256',q['interpreter_sha256'],'--dependency-site',q['dependency_site']]
p=subprocess.run(cmd,capture_output=True,timeout=90)
for name,data in (('runtime-prepare.stdout',p.stdout),('runtime-prepare.stderr',p.stderr)):
 with (ops/name).open('xb') as f:f.write(data);f.flush();os.fsync(f.fileno())
 (ops/name).chmod(0o400)
if p.returncode:raise RuntimeError('runtime creation failed; infrastructure streams preserved')
record=json.loads(p.stdout)
inventory=(ops/'runtime-inventory.json').read_bytes()
print(json.dumps({'ready':record,'inventory_base64':base64.b64encode(inventory).decode()},sort_keys=True))
'''

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ops',required=True);p.add_argument('--interpreter-sha256',required=True)
    p.add_argument('--dependency-site',required=True)
    args=p.parse_args();here=Path(__file__).resolve().parent
    if (here/'runtime-inventory.json').exists():raise FileExistsError('local runtime inventory already exists')
    sha=lambda b:hashlib.sha256(b).hexdigest()
    payload=dict(ops=args.ops,interpreter_sha256=args.interpreter_sha256,dependency_site=args.dependency_site,files={})
    for name in ('prepare_runtime.py','runtime-baseline.json'):
        data=(here/name).read_bytes();payload['files'][name]=dict(sha256=sha(data),base64=base64.b64encode(data).decode())
    result=subprocess.run(['ssh','ResearchCluster','/usr/bin/python3 -B -E -s -c '+shlex.quote(REMOTE)],input=json.dumps(payload).encode(),capture_output=True,timeout=120)
    for name,data in (('runtime-stage.stdout',result.stdout),('runtime-stage.stderr',result.stderr)):
        with (here/name).open('xb') as stream:stream.write(data)
    if result.returncode:raise RuntimeError('runtime staging failed; infrastructure streams preserved')
    data=json.loads(result.stdout);inventory=base64.b64decode(data['inventory_base64'],validate=True)
    if sha(inventory)!=data['ready']['inventory_sha256']:raise ValueError('runtime inventory readback mismatch')
    with (here/'runtime-inventory.json').open('xb') as stream:stream.write(inventory)
    with (here/'runtime-ready.json').open('xb') as stream:stream.write((json.dumps(data['ready'],sort_keys=True,indent=2)+'\n').encode())
    print(json.dumps(data['ready'],sort_keys=True))

if __name__=='__main__':main()
