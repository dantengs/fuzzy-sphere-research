"""One-time exact-byte infrastructure upload. No scientific command or output access."""
import base64
import hashlib
import json
from pathlib import Path
import shlex
import subprocess

COORD=Path(__file__).resolve().parent
BUNDLE='d2fa045ef13f3078f7de4a78b7ecd816581271ecea02497092f9f2ca6477ccac'
OPS='/nfs/work/researcher/ising_af_gk_v2_20261220_ops'
NAMES=('capture_lock.py','watch_terminal.py')

REMOTE=r'''
import base64,hashlib,json,os,stat,sys,time
from pathlib import Path
q=json.load(sys.stdin);ops=Path(q['ops']);os.umask(0o077)
def sha(b):return hashlib.sha256(b).hexdigest()
def no_links(p):
 for n in (*reversed(p.parents),p):
  if n.is_symlink():raise ValueError('symlink prohibited')
def private_dir(p):
 no_links(p)
 if not p.is_dir() or p.stat().st_uid!=os.getuid() or p.stat().st_mode & 0o077:raise ValueError('private owned directory required')
def sync(p):
 fd=os.open(p,os.O_RDONLY)
 try:os.fsync(fd)
 finally:os.close(fd)
def put(p,b,mode=0o400):
 fd=os.open(p,os.O_WRONLY|os.O_CREAT|os.O_EXCL,mode)
 with os.fdopen(fd,'wb') as f:f.write(b);f.flush();os.fsync(f.fileno())
 p.chmod(mode);sync(p.parent)
if not ops.is_absolute() or '..' in ops.parts:raise ValueError('absolute canonical ops path')
private_dir(ops)
target=ops/'custody_tools';no_links(target)
if target.exists():raise FileExistsError('fresh custody tools directory required')
for name in ('observations','locks'):
 p=ops/name;no_links(p)
 if p.exists():private_dir(p)
expected={'capture_lock.py','watch_terminal.py'}
if set(q['files'])!=expected:raise ValueError('explicit infrastructure whitelist')
files={n:base64.b64decode(row['base64'],validate=True) for n,row in q['files'].items()}
if any(sha(raw)!=q['files'][n]['sha256'] for n,raw in files.items()):raise ValueError('transfer digest')
target.mkdir(mode=0o700);sync(ops)
put(target/'INCOMPLETE.json',json.dumps({'kind':'infrastructure-only','bundle_sha256':q['bundle_sha256']}).encode())
for n,raw in files.items():put(target/n,raw)
for name in ('observations','locks'):
 p=ops/name
 if not p.exists():p.mkdir(mode=0o700);sync(ops)
private_dir(target)
hashes={n:sha((target/n).read_bytes()) for n in expected}
if hashes!={n:q['files'][n]['sha256'] for n in expected}:raise ValueError('readback digest')
record=dict(kind='infrastructure_only',bundle_sha256=q['bundle_sha256'],inventory_sha256=q['inventory_sha256'],
            tool_directory=str(target),files=hashes,observation_parent=str(ops/'observations'),lock_parent=str(ops/'locks'),
            created_unix=time.time(),science_executed=False,jobs_submitted=False)
put(target/'DEPLOYED.json',(json.dumps(record,sort_keys=True,indent=2)+'\n').encode())
print(json.dumps(record,sort_keys=True))
'''


def main():
    receipt=COORD/'custody-stage-receipt.json'
    if receipt.exists():raise FileExistsError('local stage receipt already exists')
    sha=lambda b:hashlib.sha256(b).hexdigest()
    raw=(COORD/'frozen-small/bundle.json').read_bytes()
    if sha(raw)!=BUNDLE:raise ValueError('reviewed bundle mismatch')
    meta=json.loads(raw)
    names=[n for n in meta['files'] if n.endswith('INFRASTRUCTURE_SHA256SUMS')]
    if len(names)!=1:raise ValueError('frozen infrastructure inventory ambiguous')
    inventory=(COORD/'frozen-small'/names[0]).read_bytes()
    if sha(inventory)!=meta['files'][names[0]] or inventory!=(COORD/'INFRASTRUCTURE_SHA256SUMS').read_bytes():
        raise ValueError('frozen infrastructure inventory mismatch')
    expected={line.split('  ',1)[1]:line.split('  ',1)[0] for line in inventory.decode().splitlines()}
    files={}
    for name in NAMES:
        data=(COORD/'custody_tools'/name).read_bytes()
        if sha(data)!=expected['custody_tools/'+name]:raise ValueError('reviewed tool changed')
        files[name]=dict(sha256=sha(data),base64=base64.b64encode(data).decode())
    payload=dict(ops=OPS,bundle_sha256=BUNDLE,inventory_sha256=sha(inventory),files=files)
    command='/usr/bin/python3 -B -E -s -c '+shlex.quote(REMOTE)
    result=subprocess.run(['ssh','ResearchCluster',command],input=json.dumps(payload).encode(),capture_output=True,timeout=60)
    with (COORD/'custody-stage-ssh.stdout').open('xb') as f:f.write(result.stdout)
    with (COORD/'custody-stage-ssh.stderr').open('xb') as f:f.write(result.stderr)
    if result.returncode:raise RuntimeError('custody staging failed; private infrastructure streams retained')
    record=json.loads(result.stdout)
    if record['files']!={n:files[n]['sha256'] for n in NAMES} or record['bundle_sha256']!=BUNDLE:raise ValueError('remote readback receipt')
    with receipt.open('xb') as f:f.write(result.stdout)
    print(json.dumps(record,sort_keys=True))


if __name__=='__main__':main()
