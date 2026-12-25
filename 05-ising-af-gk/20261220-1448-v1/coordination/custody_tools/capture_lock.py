"""Terminal-only byte custody. No keys, decryption, role imports or job mutation."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
import tarfile
import time

TERMINAL={'COMPLETED','FAILED','CANCELLED','TIMEOUT','NODE_FAIL','OUT_OF_MEMORY',
          'PREEMPTED','BOOT_FAIL','DEADLINE','REVOKED'}

def encoded(value):return (json.dumps(value,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
def sha(data):return hashlib.sha256(data).hexdigest()

def sync_dir(path):
    fd=os.open(path,os.O_RDONLY)
    try:os.fsync(fd)
    finally:os.close(fd)

def exclusive(path,data,mode=0o400):
    fd=os.open(path,os.O_WRONLY|os.O_CREAT|os.O_EXCL,mode)
    with os.fdopen(fd,'wb') as stream:
        stream.write(data);stream.flush();os.fsync(stream.fileno())
    path.chmod(mode);sync_dir(path.parent)

def regular_path(path,required=True):
    path=Path(path).absolute()
    if '..' in path.parts:raise ValueError('noncanonical path prohibited')
    for current in (*reversed(path.parents),path):
        try:info=current.lstat()
        except FileNotFoundError:
            if current==path and not required:return path
            raise
        if stat.S_ISLNK(info.st_mode):raise ValueError('symlink prohibited')
    return path

def signature(info):
    return (info.st_dev,info.st_ino,info.st_size,info.st_mtime_ns,info.st_ctime_ns,stat.S_IFMT(info.st_mode))

def tree(path):
    """Include every ordinary file/directory, never follow links or filter suffixes."""
    if not path.exists() and not path.is_symlink():return []
    found=[]
    def visit(item):
        info=item.lstat()
        if stat.S_ISLNK(info.st_mode) or not (stat.S_ISREG(info.st_mode) or stat.S_ISDIR(info.st_mode)):
            raise ValueError('unsupported custody entry')
        found.append((item,signature(info)))
        if stat.S_ISDIR(info.st_mode):
            for child in sorted(item.iterdir(),key=lambda p:p.name):visit(child)
    visit(path)
    return found

def scheduler(job,run,role,reader=None):
    if reader is None:
        command=['scontrol','--oneliner','show','job',job]
        proc=subprocess.run(command,capture_output=True,timeout=30)
        if proc.returncode:raise RuntimeError('scheduler query failed')
        raw=proc.stdout
    else:raw=reader(job)  # Injection is only used by the synthetic test module.
    text=raw.decode('utf8','strict')
    if len(re.findall(r'\bJobId=',text))!=1:raise ValueError('ambiguous scheduler record')
    def field(name):
        match=re.search(r'(?:^|\s)'+re.escape(name)+r'=([^\s]+)',text)
        if not match:raise ValueError('missing scheduler field')
        return match.group(1)
    if field('JobId')!=job:raise ValueError('job identity mismatch')
    state=field('JobState')
    if state not in TERMINAL:raise ValueError('job is not terminal')
    expected={'Command':str(run/'scripts'/(role+'.sbatch')),
              'StdOut':str(run/'private'/role/(job+'.stdout')),
              'StdErr':str(run/'private'/role/(job+'.stderr'))}
    if any(field(name)!=value for name,value in expected.items()):raise ValueError('scheduler/run role mismatch')
    return raw,{'job':job,'state':state,'exit_code':field('ExitCode')}

def hash_file(path):
    h=hashlib.sha256()
    fd=os.open(path,os.O_RDONLY|os.O_NOFOLLOW)
    with os.fdopen(fd,'rb') as stream:
        before=signature(os.fstat(stream.fileno()))
        for chunk in iter(lambda:stream.read(1024*1024),b''):h.update(chunk)
        if signature(os.fstat(stream.fileno()))!=before:raise RuntimeError('file changed while hashing')
    return h.hexdigest()

def capture(run,role,job,lockdir,reader=None,archived=None):
    if os.name!='posix':raise RuntimeError('Linux custody required')
    if role not in ('mc','ed') or not re.fullmatch(r'[0-9]+',job):raise ValueError('explicit ordinary role/job required')
    os.umask(0o077)
    run=regular_path(run);lockdir=regular_path(lockdir,required=False)
    if not run.is_dir() or not lockdir.parent.is_dir():raise ValueError('existing run and lock parent required')
    if lockdir==run or run in lockdir.parents or lockdir in run.parents:raise ValueError('lock must be separate from run')
    if lockdir.exists():raise FileExistsError('lock directory already exists')
    record_source=None
    if archived is not None:
        if reader is not None:raise ValueError('scheduler sources cannot be combined')
        source=regular_path(archived['path'])
        registered=archived['sha256']
        if not source.is_file() or not re.fullmatch('[0-9a-f]{64}',registered):
            raise ValueError('registered scheduler path and SHA256 required')
        if source==run or run in source.parents or source==lockdir or lockdir in source.parents:
            raise ValueError('archived scheduler record must be independently stored')
        record_source={'registered_path':str(source),'registered_sha256':registered,
                       'origin':archived.get('origin') or str(source),
                       'scope':'independently registered archived terminal observation; no current scheduler state assertion'}
        def archived_reader(unused_job):
            fd=os.open(source,os.O_RDONLY|os.O_NOFOLLOW)
            with os.fdopen(fd,'rb') as stream:
                initial=signature(os.fstat(stream.fileno()));raw=stream.read()
                if signature(os.fstat(stream.fileno()))!=initial:raise RuntimeError('archived scheduler record changed')
            if sha(raw)!=registered:raise ValueError('archived scheduler digest mismatch')
            return raw
        reader=archived_reader
    first,job_record=scheduler(job,run,role,reader)
    # Only metadata is parsed. Scientific outputs and receipt bodies stay opaque.
    manifest_path=run/'manifests'/(role+'.json')
    regular_path(manifest_path)
    manifest_bytes=manifest_path.read_bytes();manifest=json.loads(manifest_bytes)
    if manifest['role']!=role or Path(manifest['target'])!=run/'attempts'/role:
        raise ValueError('role target binding mismatch')
    names=['bundle.json','PREPARED.json','deployment.sha256','evidence',
           'manifests/'+role+'.json','scripts/'+role+'.sbatch','sources/'+role,
           'receipts/'+role,'private/'+role,'attempts/'+role]
    # A missing product tree is retained as a fact for failed/startup attempts.
    required=names[:7]
    if any(not (run/n).exists() for n in required):raise ValueError('required provenance missing')
    lockdir.mkdir(mode=0o700,exist_ok=False);sync_dir(lockdir.parent)
    exclusive(lockdir/'INCOMPLETE.json',encoded({'role':role,'job':job,'run':str(run),'started_unix':time.time()}))
    stage='inventory'
    try:
        before={p.relative_to(run).as_posix():(p,sig) for name in names for p,sig in tree(run/name)}
        entries={};file_count=0
        stage='archive'
        partial=lockdir/'capture.tar.part'
        with partial.open('xb') as raw:
            with tarfile.open(fileobj=raw,mode='w') as tar:
                info=tarfile.TarInfo('scheduler-initial.txt');info.size=len(first);info.mode=0o400
                tar.addfile(info,io.BytesIO(first))
                for name,(path,sig) in sorted(before.items()):
                    if signature(path.lstat())!=sig:raise RuntimeError('entry changed before copy')
                    info=tarfile.TarInfo('run/'+name);info.mode=0o500 if path.is_dir() else 0o400
                    if path.is_dir():
                        info.type=tarfile.DIRTYPE;tar.addfile(info)
                        entries[name]={'kind':'directory'};continue
                    h=hashlib.sha256()
                    class HashReader:
                        def __init__(self,stream):self.stream=stream
                        def read(self,count=-1):
                            data=self.stream.read(count);h.update(data);return data
                    fd=os.open(path,os.O_RDONLY|os.O_NOFOLLOW)
                    with os.fdopen(fd,'rb') as stream:
                        if signature(os.fstat(stream.fileno()))!=sig:raise RuntimeError('file identity changed')
                        info.size=sig[2];tar.addfile(info,HashReader(stream))
                        if signature(os.fstat(stream.fileno()))!=sig:raise RuntimeError('file changed during copy')
                    entries[name]={'kind':'file','size':sig[2],'sha256':h.hexdigest()};file_count+=1
            raw.flush();os.fsync(raw.fileno())
        stage='verify'
        after={p.relative_to(run).as_posix():(p,sig) for name in names for p,sig in tree(run/name)}
        if set(before)!=set(after) or any(before[n][1]!=after[n][1] for n in before):
            raise RuntimeError('custody tree changed during capture')
        for name,item in entries.items():
            if item['kind']=='file' and hash_file(run/name)!=item['sha256']:
                raise RuntimeError('source bytes changed after copy')
        final,final_job=scheduler(job,run,role,reader)
        if final_job!=job_record:raise RuntimeError('terminal scheduler identity changed')
        last={p.relative_to(run).as_posix():(p,sig) for name in names for p,sig in tree(run/name)}
        if set(before)!=set(last) or any(before[n][1]!=last[n][1] for n in before):
            raise RuntimeError('custody tree changed during final scheduler query')
        if entries['manifests/'+role+'.json']['sha256']!=sha(manifest_bytes):
            raise RuntimeError('manifest changed before capture')
        # Save the second scheduler observation separately; both exact records bind the lock.
        exclusive(lockdir/'scheduler-final.txt',final)
        archive=lockdir/'capture.tar';os.link(partial,archive);partial.unlink();archive.chmod(0o400);sync_dir(lockdir)
        inventory={'schema':'opaque-role-inventory/1','scope':names,
                   'missing':[n for n in names if n not in entries],
                   'entries':entries,'unexpected_files_policy':'all files in the selected role trees retained without suffix filtering',
                   'excluded':'keys, other-role trees and unrelated run entries are not read'}
        inventory_raw=encoded(inventory);exclusive(lockdir/'inventory.json',inventory_raw)
        prefix='sources/'+role+'/'
        source_actual={n[len(prefix):]:v['sha256'] for n,v in entries.items()
                       if n.startswith('sources/'+role+'/') and v['kind']=='file'}
        nested_sources=any(n.startswith(prefix) and v['kind']=='directory' for n,v in entries.items())
        receipt_name='receipts/'+role+'/receipt.boxlines'
        lock={'schema':'opaque-role-lock/1','role':role,'job':job,'run':str(run),
              'capture_revision':'capture-lock/2',
              'scheduler_observation_mode':'archived' if archived is not None else 'live',
              'scheduler_record_source':record_source,
              'scheduler':job_record,'scheduler_initial_sha256':sha(first),'scheduler_final_sha256':sha(final),
              'manifest_sha256':sha(manifest_bytes),'image':manifest['image'],
              'archive':'capture.tar','archive_sha256':hash_file(archive),'inventory_sha256':sha(inventory_raw),
              'receipt_sha256':entries.get(receipt_name,{}).get('sha256'),
              'source_inventory_matches_manifest':not nested_sources and source_actual==manifest['sources'],
              'provenance_sha256':{n:entries[n]['sha256'] for n in ('bundle.json','PREPARED.json','deployment.sha256')},
              'files':file_count,'completed_unix':time.time(),
              'eligibility':'custody lock only; terminal failure and incomplete scientific outputs remain for independent audit'}
        lock_raw=encoded(lock);exclusive(lockdir/'LOCK.pending',lock_raw)
        os.link(lockdir/'LOCK.pending',lockdir/'LOCK.json')  # atomic no-overwrite commit
        sync_dir(lockdir)
        for name in ('LOCK.pending','INCOMPLETE.json'):
            try:(lockdir/name).unlink()
            except OSError:pass  # LOCK.json is already the durable commit marker.
        sync_dir(lockdir)
        return {'role':role,'job':job,'lock_path':str(lockdir/'LOCK.json'),
                'lock_sha256':sha(lock_raw),'archive_sha256':lock['archive_sha256'],'files':file_count}
    except BaseException as exc:
        # No exception messages, output contents, paths from worker data or plaintext logs.
        try:exclusive(lockdir/'FAILED.json',encoded({'role':role,'job':job,'stage':stage,'error_type':type(exc).__name__}))
        except BaseException:pass
        raise

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('run','lockdir'):parser.add_argument('--'+name,required=True,type=Path)
    parser.add_argument('--role',required=True,choices=('mc','ed'))
    parser.add_argument('--job',required=True)
    parser.add_argument('--scheduler-record',type=Path)
    parser.add_argument('--scheduler-sha256')
    parser.add_argument('--scheduler-origin')
    args=parser.parse_args()
    try:
        if (args.scheduler_record is None)!=(args.scheduler_sha256 is None):
            raise ValueError('archived scheduler path and digest must be supplied together')
        if args.scheduler_origin and args.scheduler_record is None:raise ValueError('origin without archive')
        archived=None if args.scheduler_record is None else {
            'path':args.scheduler_record,'sha256':args.scheduler_sha256,'origin':args.scheduler_origin}
        print(json.dumps(capture(args.run,args.role,args.job,args.lockdir,archived=archived),sort_keys=True));return 0
    except BaseException:
        print(json.dumps({'role':args.role,'job':args.job,'lock_path':str(args.lockdir),'process':'lock-not-completed'},sort_keys=True));return 1

if __name__=='__main__':sys.exit(main())
