"""Synthetic dummy-byte custody tests. No SSH, Slurm, keys or scientific inputs."""
import io
import json
import os
from pathlib import Path
import tarfile
import time
import capture_lock as c

def main():
    if os.name!='posix':raise RuntimeError('Linux filesystem test required')
    root=Path(__file__).parent/('synthetic-'+str(time.time_ns()));root.mkdir()
    checks=[]
    def fixture(name):
        run=root/name;run.mkdir()
        for path in ('sources/ed','manifests','scripts','receipts/ed','private/ed','attempts/ed/retry','evidence','keys'):
            (run/path).mkdir(parents=True,exist_ok=True)
        for name in ('bundle.json','PREPARED.json','deployment.sha256'):(run/name).write_bytes(b'synthetic provenance\n')
        (run/'evidence/contract.md').write_bytes(b'synthetic contract\n')
        (run/'sources/ed/worker.py').write_bytes(b'# dummy bytes only\n')
        (run/'scripts/ed.sbatch').write_bytes(b'# dummy scheduler bytes\n')
        (run/'private/ed/123.stdout').write_bytes(b'opaque startup bytes\x00\xff')
        (run/'private/ed/123.stderr').write_bytes(b'opaque stderr\x00')
        (run/'private/ed/unexpected.log').write_bytes(b'preserve extra stream')
        (run/'receipts/ed/receipt.boxlines').write_bytes(b'opaque receipt\x00\xfe')
        (run/'attempts/ed/result.box').write_bytes(b'opaque product\x00\xff')
        (run/'attempts/ed/retry/unexpected.bin').write_bytes(b'preserve retry bytes')
        (run/'keys/ed.key').write_bytes(b'MUST NOT READ OR COPY')
        # Another active role is not touched, even when its entry is a symlink.
        (run/'attempts/mc').symlink_to(root/'absent')
        manifest={'role':'ed','target':str(run/'attempts/ed'),'image':'synthetic-image',
                  'sources':{'worker.py':c.sha((run/'sources/ed/worker.py').read_bytes())}}
        (run/'manifests/ed.json').write_text(json.dumps(manifest))
        return run
    def record(run,state='COMPLETED',job='123'):
        return (f'JobId={job} JobState={state} ExitCode=0:0 Command={run}/scripts/ed.sbatch '
                f'StdOut={run}/private/ed/{job}.stdout StdErr={run}/private/ed/{job}.stderr\n').encode()
    def reject(call,name):
        try:call()
        except (ValueError,RuntimeError,FileExistsError):checks.append(name)
        else:raise AssertionError(name)
    run=fixture('normal');lock=root/'lock-normal'
    result=c.capture(run,'ed','123',lock,lambda job:record(run))
    data=json.loads((lock/'LOCK.json').read_text());inventory=json.loads((lock/'inventory.json').read_text())
    assert not (lock/'INCOMPLETE.json').exists() and c.sha((lock/'LOCK.json').read_bytes())==result['lock_sha256']
    checks.append('atomic_lock_and_hash')
    with tarfile.open(lock/'capture.tar') as tar:
        names=tar.getnames()
        assert all('/keys/' not in n and '/mc' not in n for n in names)
        assert tar.extractfile('run/attempts/ed/retry/unexpected.bin').read()==b'preserve retry bytes'
        assert tar.extractfile('run/private/ed/unexpected.log').read()==b'preserve extra stream'
        for name,item in inventory['entries'].items():
            if item['kind']=='file':assert c.sha(tar.extractfile('run/'+name).read())==item['sha256']
    checks.extend(['all_opaque_bytes_and_extras_preserved','no_key_or_other_role_capture','archive_member_hashes'])
    assert (run/'attempts/ed/result.box').read_bytes()==b'opaque product\x00\xff'
    assert data['source_inventory_matches_manifest'] and data['receipt_sha256']==c.sha(b'opaque receipt\x00\xfe')
    checks.extend(['originals_preserved','source_and_receipt_binding'])
    reject(lambda:c.capture(run,'ed','123',lock,lambda job:record(run)),'refuse_overwrite')
    for state in ('RUNNING','PENDING'):
        target=root/('lock-'+state)
        reject(lambda:c.capture(run,'ed','123',target,lambda job:record(run,state)),'reject_'+state)
        assert not target.exists()
    reject(lambda:c.capture(run,'ed','123',run/'..'/'normal/attempts/ed/hidden-lock',lambda job:record(run)),'reject_dotdot')
    bad=fixture('symlink');(bad/'attempts/ed/escape').symlink_to(root/'absent')
    reject(lambda:c.capture(bad,'ed','123',root/'lock-symlink',lambda job:record(bad)),'reject_role_symlink')
    assert (root/'lock-symlink/INCOMPLETE.json').exists() and (root/'lock-symlink/FAILED.json').exists()
    checks.append('failed_lock_identifiable')
    nested=fixture('nested');(nested/'sources/ed/subdir').mkdir();(nested/'sources/ed/subdir/worker.py').write_bytes(b'# dummy bytes only\n')
    c.capture(nested,'ed','123',root/'lock-nested',lambda job:record(nested))
    assert not json.loads((root/'lock-nested/LOCK.json').read_text())['source_inventory_matches_manifest']
    checks.append('nested_source_collision_flagged_and_preserved')
    changing=fixture('changing');calls=[0]
    def changing_reader(job):
        calls[0]+=1
        if calls[0]==2:(changing/'attempts/ed/late.bin').write_bytes(b'late dummy bytes')
        return record(changing)
    reject(lambda:c.capture(changing,'ed','123',root/'lock-changing',changing_reader),'reject_concurrent_change')
    assert not (root/'lock-changing/LOCK.json').exists()
    failed=fixture('failed');(failed/'receipts/ed/receipt.boxlines').unlink()
    c.capture(failed,'ed','123',root/'lock-failed-job',lambda job:record(failed,'FAILED'))
    failed_lock=json.loads((root/'lock-failed-job/LOCK.json').read_text())
    assert failed_lock['scheduler']['state']=='FAILED' and failed_lock['receipt_sha256'] is None
    checks.append('terminal_failure_and_missing_receipt_retained')
    archived_run=fixture('archived');archived_path=root/'registered-terminal.txt'
    archived_path.write_bytes(record(archived_run));registered=c.sha(archived_path.read_bytes())
    saved_subprocess=c.subprocess.run
    def no_live_query(*args,**kwargs):raise AssertionError('archived mode must not contact Slurm')
    c.subprocess.run=no_live_query
    try:
        c.capture(archived_run,'ed','123',root/'lock-archived',archived={
            'path':archived_path,'sha256':registered,'origin':'synthetic independent registry'})
        archived_lock=json.loads((root/'lock-archived/LOCK.json').read_text())
        assert archived_lock['scheduler_observation_mode']=='archived'
        assert archived_lock['scheduler_record_source']['registered_sha256']==registered
        assert archived_lock['scheduler_initial_sha256']==archived_lock['scheduler_final_sha256']==registered
        checks.append('archived_terminal_provenance_without_live_query')
        reject(lambda:c.capture(archived_run,'ed','123',root/'lock-wrong-archive',archived={
            'path':archived_path,'sha256':'0'*64}),'reject_unregistered_archive_bytes')
        assert not (root/'lock-wrong-archive').exists()
        running_archive=root/'registered-running.txt';running_archive.write_bytes(record(archived_run,'RUNNING'))
        reject(lambda:c.capture(archived_run,'ed','123',root/'lock-running-archive',archived={
            'path':running_archive,'sha256':c.sha(running_archive.read_bytes())}),'reject_registered_nonterminal_archive')
        alias=root/'archive-link';alias.symlink_to(archived_path)
        reject(lambda:c.capture(archived_run,'ed','123',root/'lock-archive-link',archived={
            'path':alias,'sha256':registered}),'reject_archive_symlink')
    finally:c.subprocess.run=saved_subprocess
    report={'kind':'infrastructure_only','synthetic_only':True,'checks':checks,
            'capture_script_sha256':c.sha(Path(c.__file__).read_bytes())}
    path=root/'REPORT.json';path.write_text(json.dumps(report,indent=2))
    print(json.dumps({'process':'synthetic-custody-passed','checks':len(checks),'report':str(path)}))

if __name__=='__main__':main()
