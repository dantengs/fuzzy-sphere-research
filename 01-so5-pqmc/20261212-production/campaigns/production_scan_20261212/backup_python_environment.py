#!/usr/bin/env python3
"""Create verified, non-destructive NAS environment archives on the login node."""
import hashlib
import io
import json
import os
from pathlib import Path
import shlex
import stat
import subprocess
import tarfile
import tempfile
import time

VENV = Path('/nfs/work/researcher/venv_dqcp_v2')
STDLIB = Path('/usr/lib64/python3.9')
NAS = Path('/nfs/nas/backup')
RELEASE = '/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/release'
BLAS = '/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so'
NODES = ('epyc7j13-256-1', 'epyc7j13-256-2')


def digest_stream(f):
    h = hashlib.sha256()
    for block in iter(lambda: f.read(1024*1024), b''):
        h.update(block)
    return h.hexdigest()


def digest(p):
    with p.open('rb') as f:
        return digest_stream(f)


def call(args, **kw):
    return subprocess.run(args, check=True, text=True, capture_output=True, **kw).stdout


def source_inventory(root, label):
    result = {}
    for p in [root, *root.rglob('*')]:
        rel = label if p == root else label+'/'+p.relative_to(root).as_posix()
        st = p.lstat()
        item = {'mode':stat.S_IMODE(st.st_mode), 'mtime_ns':st.st_mtime_ns}
        if stat.S_ISLNK(st.st_mode):
            item.update(kind='symlink', target=os.readlink(p))
        elif stat.S_ISDIR(st.st_mode):
            item['kind'] = 'directory'
        elif stat.S_ISREG(st.st_mode):
            item.update(kind='file', size=st.st_size, sha256=digest(p))
        else:
            raise ValueError('unsupported special file '+str(p))
        result[rel] = item
    return result


# Each node records the exact libraries loaded by representative analysis
# imports, plus dynamic dependencies of the C++ executable, BLAS and Python.
NODE_PROGRAM = r'''
import hashlib,json,os,pathlib,re,subprocess,sys
import numpy,scipy.linalg,scipy.special,frontend.analysis,frontend.compact,frontend.campaign,validation.replay
root='/nfs/work/researcher/venv_dqcp_v2'; std='/usr/lib64/python3.9'
exe='/nfs/work/researcher/dqcp_pilot_20261212.vARv0M/release/build/dqcp_cpu'
blas='/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so'
def run(args):return subprocess.run(args,check=True,text=True,capture_output=True).stdout
def digest(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
maps=sorted({line.split()[-1] for line in open('/proc/self/maps') if '/' in line and line.split()[-1].startswith('/')})
ldds={name:run(['ldd',path]) for name,path in [('core',exe),('blas',blas),('python',sys.executable)]}
if any('not found' in x for x in ldds.values()):raise ValueError('missing library')
refs=set(maps+[sys.executable,'/usr/bin/python3','/usr/bin/python3.9'])
for txt in ldds.values():
 refs.update(re.findall(r'=>\s+(/\S+)',txt));refs.update(re.findall(r'^\s*(/\S+)',txt,flags=re.M))
entries=[]
for p in sorted(refs):
 if not os.path.isfile(p):continue
 real=os.path.realpath(p)
 if real.startswith(root+'/') or real.startswith(std+'/'):continue
 # BLAS and its private libraries are already in the independently verified runtime snapshot.
 if real.startswith('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/'):continue
 with open(real,'rb') as f:magic=f.read(4)
 build=None
 if magic==b'\x7fELF':
  q=subprocess.run(['readelf','-n',real],text=True,capture_output=True)
  m=re.search(r'Build ID:\s*(\S+)',q.stdout);build=m.group(1) if m else None
 entries.append({'path':p,'realpath':real,'link_target':os.readlink(p) if os.path.islink(p) else None,
                 'size':os.stat(real).st_size,'sha256':digest(real),'elf_build_id':build})
print(json.dumps({'host':run(['hostname']).strip(),'uname':run(['uname','-a']).strip(),
 'cpu':run(['lscpu']),'libc':run(['getconf','GNU_LIBC_VERSION']).strip(),
 'python':sys.version,'numpy':numpy.__version__,'scipy':__import__('scipy').__version__,
 'loaded_paths':maps,'ldd':ldds,'system_entries':entries}))
'''


def node_info(node):
    argv = ['env', 'PYTHONPATH='+RELEASE+'/src', 'OPENBLAS_NUM_THREADS=1',
            'OMP_NUM_THREADS=1', 'MKL_NUM_THREADS=1', str(VENV/'bin/python'), '-B', '-c', NODE_PROGRAM]
    ssh = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=15', node]
    return json.loads(call(ssh + [shlex.join(argv)]))


def write_node_tar(dest, node, info):
    unique = {x['realpath']:x for x in info['system_entries']}
    paths = sorted(x.lstrip('/') for x in unique)
    # Each path is an already resolved regular file. Alias and symlink targets
    # remain recorded in node metadata; they are not guessed on restoration.
    program = ("import sys,tarfile; "
               "t=tarfile.open(fileobj=sys.stdout.buffer,mode='w|'); "
               "[t.add('/'+p,arcname=p,recursive=False) for p in sys.argv[1:]]; t.close()")
    cmd = [str(VENV/'bin/python'), '-B', '-c', program, *paths]
    ssh = ['ssh','-o','BatchMode=yes','-o','ConnectTimeout=15',node,shlex.join(cmd)]
    out = dest/(node+'-system-v2.tar')
    with out.open('xb') as f:
        subprocess.run(ssh, stdout=f, check=True)
        f.flush(); os.fsync(f.fileno())
    found = set()
    with tarfile.open(out, 'r:') as tf:
        for member in tf:
            key='/'+member.name
            if key not in unique or not member.isfile():raise ValueError('unexpected node archive member '+key)
            item=unique[key]; data=tf.extractfile(member)
            if member.size!=item['size'] or digest_stream(data)!=item['sha256']:
                raise ValueError('system file readback mismatch: '+key)
            found.add(key)
    if found!=set(unique):raise ValueError('missing node archive member')
    return {'name':out.name,'sha256':digest(out),'bytes':out.stat().st_size,'files':len(found)}


def main():
    if not NAS.is_dir() or not os.access(NAS,os.W_OK):raise ValueError('NAS unavailable')
    if shutil_disk_free(NAS)<2*1024**3:raise ValueError('insufficient NAS free space')
    resume=os.environ.get('DQCP_ENV_BACKUP_RESUME')
    if resume:
        dest=Path(resume)
        if (dest.parent.resolve()!=NAS.resolve() or not dest.name.startswith('dqcp_python_environment_20261212_') or
                not (dest/'INCOMPLETE').is_file() or (dest/'COMPLETE.json').exists()):
            raise ValueError('resume requires an incomplete directory from this task')
    else:
        dest=Path(tempfile.mkdtemp(prefix='dqcp_python_environment_20261212_',dir=NAS))
        (dest/'INCOMPLETE').write_text('Not yet verified.\n')
    print('NEW_NAS_DIRECTORY',dest,flush=True)
    inventory=source_inventory(VENV,'venv');inventory.update(source_inventory(STDLIB,'stdlib'))
    print('SOURCE_INVENTORY',len(inventory),flush=True)
    node_metadata={n:node_info(n) for n in NODES}
    tar=dest/'python-environment.tar'
    if not tar.exists():
        with tarfile.open(tar,'x',format=tarfile.PAX_FORMAT) as tf:
            tf.add(VENV,arcname='venv',recursive=True)
            tf.add(STDLIB,arcname='stdlib',recursive=True)
    elif not resume or not tar.is_file() or tar.is_symlink():
        raise ValueError('unexpected existing archive')
    found=set(); hardlinks={}
    with tarfile.open(tar,'r:') as tf:
        for m in tf:
            if m.name not in inventory:raise ValueError('unregistered archive member '+m.name)
            expected=inventory[m.name]
            if m.mode!=expected['mode']:raise ValueError('mode mismatch '+m.name)
            if m.isfile():
                if expected['kind']!='file' or m.size!=expected['size'] or digest_stream(tf.extractfile(m))!=expected['sha256']:
                    raise ValueError('file mismatch '+m.name)
            elif m.islnk():
                if expected['kind']!='file' or digest_stream(tf.extractfile(m))!=expected['sha256']:
                    raise ValueError('hard link mismatch '+m.name)
                hardlinks[m.name]=m.linkname
            elif m.issym():
                if expected['kind']!='symlink' or m.linkname!=expected['target']:raise ValueError('link mismatch '+m.name)
            elif m.isdir():
                if expected['kind']!='directory':raise ValueError('directory mismatch '+m.name)
            else:raise ValueError('unexpected archive type '+m.name)
            found.add(m.name)
    if found!=set(inventory):raise ValueError('archive is missing entries')
    # Re-read all source bytes after tar creation, detecting concurrent changes.
    current=source_inventory(VENV,'venv');current.update(source_inventory(STDLIB,'stdlib'))
    if current!=inventory:raise ValueError('source environment changed during copy')
    node_archives=[write_node_tar(dest,n,node_metadata[n]) for n in NODES]
    manifest={'scope':'verified environment evidence; replay on a different OS/CPU is not guaranteed',
      'timestamp_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
      'sources':{'venv':str(VENV),'stdlib':str(STDLIB)},'entries':inventory,
      'archive_hardlink_targets':hardlinks,
      'environment_archive':{'name':tar.name,'sha256':digest(tar),'bytes':tar.stat().st_size},
      'nodes':node_metadata,'node_archives':node_archives,
      'prior_failed_artifacts':[{'name':p.name,'size':p.stat().st_size,'sha256':digest(p)}
                                for p in sorted(dest.glob('*-system.tar'))],
      'limitations':['Dynamic loader and system ABI require controlled restoration and validation.',
        'Only libraries loaded by specified representative Python imports and ldd were captured.',
        'The venv contains absolute symlinks and shebangs to original paths.',
        'No claim of bitwise reproducibility without benchmarking and actual chain replay.']}
    m=dest/'MANIFEST.json';m.write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
    # Independent read-back of every whole archive and metadata after writing.
    mm=json.loads(m.read_text())
    for item in [mm['environment_archive'],*mm['node_archives']]:
        f=dest/item['name']
        if f.stat().st_size!=item['bytes'] or digest(f)!=item['sha256']:raise ValueError('archive readback mismatch')
    receipt={'manifest_sha256':digest(m),'inventory_entries':len(inventory),
             'environment_archive':mm['environment_archive'],'node_archives':mm['node_archives']}
    with (dest/'COMPLETE.json').open('x') as f:json.dump(receipt,f,indent=2);f.write('\n')
    (dest/'INCOMPLETE').unlink()
    print(json.dumps({'path':str(dest),**receipt}),flush=True)


def shutil_disk_free(path):
    st=os.statvfs(path)
    return st.f_bavail*st.f_frsize


if __name__=='__main__':main()
