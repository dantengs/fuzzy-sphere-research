"""Reviewer-owned synthetic protocol checks. Never touch production paths or keys."""
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE/'custodian_tools'))
sys.path.insert(0, str(BASE/'custody_tools'))
import launch as l
import capture_lock as c


def raw(obj):
    return json.dumps(obj, sort_keys=True).encode()


def main():
    root = Path(tempfile.mkdtemp(prefix='ising-custodian-synthetic-'))
    checks = []
    run = root/'run'
    out = root/'archive-stage'
    out.mkdir()
    for name in ('sources/ed', 'scripts', 'manifests', 'receipts/ed', 'private/ed', 'attempts/ed', 'evidence'):
        (run/name).mkdir(parents=True, exist_ok=True)
    l.RUN, l.OUT, l.NODE, l.JOBS, l.PY = run, out, 'epyc9755-synthetic-node', {'ed':'123'}, sys.executable
    selection_raw=b'{"kind":"synthetic-node-selection-only"}\n'
    selection_sha=l.sha(selection_raw)
    budget=dict(partition='normal',cpus_per_task=1,memory='2G',walltime='01:00:00')
    l.CONFIG={'node_selection':{'sha256':selection_sha}}
    l.RESOURCES={'ed':budget}
    source = b'# synthetic inert source\n'
    contract = b'synthetic contract bytes\n'
    bundle = dict(files={'ed/worker.py':l.sha(source), 'evidence/contract.md':l.sha(contract)},
                  entries={'ed':'worker.py'}, plan_sha256='synthetic-plan', reference_sha256='synthetic-reference',
                  source_commits={'ed':'synthetic-commit'},
                  deployment_resources={'ed':budget})
    bundle_raw = raw(bundle)
    l.IMAGE = l.sha(bundle_raw)
    manifest = dict(role='ed', entry='worker.py', python=l.PY, target=str(run/'attempts/ed'),
                    attempt=run.name+'-ed', image=l.IMAGE, config=bundle['plan_sha256'],
                    sources={'worker.py':l.sha(source)}, resources=bundle['deployment_resources']['ed'],
                    reference_sha256=bundle['reference_sha256'], source_commits=bundle['source_commits'],
                    runtime={'interpreter_sha256':'synthetic-interpreter'},node=l.NODE,
                    constraint='epyc9755',node_selection_sha256=selection_sha)
    manifest_raw = raw(manifest)
    reg = {'ed_manifest':l.sha(manifest_raw)}
    files = {'spectra.box':l.sha(b'synthetic opaque artifact')}
    events = [dict(run=reg['ed_manifest'], job='123', host=l.NODE,
                   allocation={'JOB_ID':'123','ARRAY_TASK_ID':None}, executable=l.PY, version=sys.version,
                   interpreter_sha256='synthetic-interpreter'),
              {'stage':'starting'},
              dict(exit=0, files=files, stdout=b'{"process":"sealed"}\n'.hex(), stderr='', cpu=1, rss=1, child_wall=1)]
    receipts = b'\n'.join(raw(event) for event in events)+b'\n'
    for name, content in {
        'bundle.json':bundle_raw,
        'PREPARED.json':raw(dict(manifests={'ed':reg['ed_manifest']},bundle_sha256=l.IMAGE,run_directory=str(run),
                                 node=l.NODE,constraint='epyc9755',node_selection_sha256=selection_sha)),
        'deployment.sha256':b'synthetic inventory\n',
        'evidence/contract.md':contract,
        'evidence/node-selection.json':selection_raw,
        'sources/ed/worker.py':source,
        'manifests/ed.json':manifest_raw,
        'scripts/ed.sbatch':b'# inert synthetic scheduler script\n',
        'receipts/ed/receipt.boxlines':receipts,
        'private/ed/123.stdout':b'{"process":"sealed"}\n',
        'private/ed/123.stderr':b'',
        'attempts/ed/spectra.box':b'synthetic opaque artifact',
    }.items():
        (run/name).write_bytes(content)
    scheduler = (f'JobId=123 Requeue=0 Restarts=0 NodeList={l.NODE} JobState=COMPLETED ExitCode=0:0 '
                 f'Command={run}/scripts/ed.sbatch StdOut={run}/private/ed/123.stdout StdErr={run}/private/ed/123.stderr '
                 'Partition=normal CPUs/Task=1 NumTasks=1 TimeLimit=01:00:00 ReqTRES=cpu=1,mem=2G,node=1 Features=epyc9755\n').encode()
    lockdir = root/'capture'
    captured = c.capture(run,'ed','123',lockdir,lambda job:scheduler)
    facts = l.archive('ed',dict(path=str(lockdir),sha256=captured['lock_sha256']),reg,bundle)
    checks.append('actual_capture_schema_archive_passes')
    class IdentitySyntheticBox:
        def decrypt(self, value):
            return value  # No key or cryptography; dummy JSON records only.
    assert l.receipt_check('ed',IdentitySyntheticBox(),facts) is True
    assert json.loads((out/'ed-validation.json').read_text())['issues']==[]
    checks.append('valid_success_receipt_passes')
    original_out = l.OUT
    def negative(name, change, raises=False):
        target=root/name;target.mkdir();l.OUT=target
        modified=list(facts)
        change(modified)
        if raises:
            try:l.receipt_check('ed',IdentitySyntheticBox(),modified)
            except ValueError:pass
            else:raise AssertionError(name)
        else:
            assert l.receipt_check('ed',IdentitySyntheticBox(),modified) is False
        checks.append(name)
    def wrong_job(facts):
        altered=json.loads(json.dumps(events));altered[0]['job']='999'
        facts[4]=b'\n'.join(raw(event) for event in altered)
    negative('wrong_receipt_job_rejected',wrong_job,True)
    def wrong_inventory(facts):
        altered=json.loads(json.dumps(events));altered[2]['files']={}
        facts[4]=b'\n'.join(raw(event) for event in altered)
    negative('inventory_mismatch_vetoes_success',wrong_inventory)
    negative('missing_receipt_vetoes_success',lambda f:f.__setitem__(4,None))
    def extra_stream(facts):
        facts[3]=dict(facts[3]);facts[3]['private/ed/extra.log']=b'synthetic'
    negative('unexpected_stream_vetoes_success',extra_stream)
    def failed_scheduler(facts):
        facts[2]=dict(facts[2]);facts[2]['scheduler']=dict(facts[2]['scheduler'],state='FAILED',exit_code='1:0')
    negative('terminal_failure_vetoes_success',failed_scheduler)
    registered = root/'registered-scheduler.txt'
    registered.write_bytes(scheduler)
    archived_lockdir = root/'archived-capture'
    archived = c.capture(run,'ed','123',archived_lockdir,archived={
        'path':registered,'sha256':l.sha(scheduler),'origin':'synthetic independent registry'})
    archived_ref = dict(path=str(archived_lockdir),sha256=archived['lock_sha256'],scheduler_sha256=l.sha(scheduler))
    l.OUT=root/'archived-stage';l.OUT.mkdir()
    l.archive('ed',archived_ref,reg,bundle)
    archived_evidence=json.loads((l.OUT/'ed-archive-validation.json').read_text())
    assert archived_evidence['scheduler_observation_mode']=='archived'
    assert archived_evidence['authorization_scheduler_sha256']==l.sha(scheduler)
    checks.append('registered_archived_capture_integrates_and_retains_provenance')
    archived_lock=json.loads((archived_lockdir/'LOCK.json').read_text())
    def mode_reject(name, lock_change=None, ref_change=None):
        item=json.loads(json.dumps(archived_lock));ref=dict(archived_ref)
        if lock_change:lock_change(item)
        if ref_change:ref_change(ref)
        try:l.scheduler_observation(item,ref)
        except ValueError:pass
        else:raise AssertionError(name)
        checks.append(name)
    mode_reject('archived_requires_external_sha',ref_change=lambda r:r.pop('scheduler_sha256'))
    mode_reject('archived_wrong_external_sha_rejected',ref_change=lambda r:r.__setitem__('scheduler_sha256','0'*64))
    mode_reject('archived_final_record_mismatch_rejected',lambda x:x.__setitem__('scheduler_final_sha256','0'*64))
    mode_reject('unknown_mode_rejected',lambda x:x.__setitem__('scheduler_observation_mode','inferred'))
    mode_reject('unknown_revision_rejected',lambda x:x.__setitem__('capture_revision','capture-lock/999'))
    mode_reject('partial_provenance_rejected',lambda x:x.pop('capture_revision'))
    mode_reject('live_archived_contradiction_rejected',lambda x:x.__setitem__('scheduler_observation_mode','live'))
    def configuration(name):
        custody=root/name;custody.mkdir(mode=0o700)
        cfg=dict(schema='custodian-config/2',constraint='epyc9755',ops=str(root/'ops'),run=str(run),
                 root=str(custody),bundle=str(root/'bundle'),python=sys.executable,node=l.NODE,
                 bundle_sha256=l.IMAGE,registration_sha256='e'*64,jobs=dict(ed='123',mc='124',preflight='125'),
                 preflight=dict(directory=str(root/'preflight'),scheduler_path=str(root/'preflight-record.txt'),
                                scheduler_sha256='f'*64,box_sha256='b'*64),
                 node_selection=dict(path=str(root/'selection.json'),sha256=selection_sha),
                 scope_member='evidence/reviews/0-scope.md',
                 deployment_resources={r:dict(budget) for r in ('ed','mc','audit','preflight')})
        path=custody/'config.json';path.write_bytes(raw(cfg));digest=l.sha(path.read_bytes())
        l.configure(path,digest)
        return path,digest
    calls=[]
    config_path,config_digest=configuration('once-success')
    l.run=lambda digest:(calls.append(digest) or {'audit_sha256':'synthetic'})
    sys.argv=['synthetic-launch',str(config_path),config_digest,'synthetic-authorization']
    l.main()
    try:l.main()
    except FileExistsError:pass
    else:raise AssertionError('second invocation allowed')
    assert calls==['synthetic-authorization']
    checks.append('once_guard_prevents_second_invocation')
    config_path,config_digest=configuration('once-failure')
    sys.argv=['synthetic-launch',str(config_path),config_digest,'synthetic-authorization']
    def fail(digest):raise ValueError('synthetic failure')
    l.run=fail
    try:l.main()
    except ValueError:pass
    else:raise AssertionError('expected failure absent')
    assert (l.OUT/'exception.private').exists() and json.loads((l.OUT/'termination.json').read_text())['completed'] is False
    try:l.main()
    except FileExistsError:pass
    else:raise AssertionError('failed invocation retry allowed')
    checks.append('failure_preserved_and_retry_refused')
    config_path,config_digest=configuration('export')
    l.OUT.mkdir();(l.OUT/'audit').mkdir()
    import export_private as e
    audit_raw=b'{"attestation":{"job":"321","registration":"synthetic-auth"},"payload":"synthetic only"}\n'
    (l.OUT/'audit/audit.box').write_bytes(audit_raw)
    (l.OUT/'audit.key').write_bytes(b'a'*44);(l.OUT/'audit.key').chmod(0o600)
    termination=raw(dict(completed=True,job='321',audit_sha256=l.sha(audit_raw)))
    (l.OUT/'termination.json').write_bytes(termination)
    release=raw(dict(config_sha256=config_digest,terminal_reconciled=True,reviewer='synthetic-reviewer',release_authorized=True,
                     termination_sha256=l.sha(termination),job='321',authorization_sha256='synthetic-auth'))
    (l.ROOT/'release.json').write_bytes(release)
    e.Fernet=lambda key:IdentitySyntheticBox()
    e.export(config_path,config_digest,l.sha(release))
    assert (l.ROOT/'release-private/audit.json').read_bytes()==audit_raw
    checks.append('private_export_is_lossless_no_audit_call')
    try:e.export(config_path,config_digest,l.sha(release))
    except FileExistsError:pass
    else:raise AssertionError('export overwrite allowed')
    checks.append('private_export_no_overwrite')
    report={'kind':'infrastructure_only','synthetic_only':True,'checks':checks,'fixture_root':str(root),
            'no_remote_actions':True,'no_real_keys_or_data':True,'no_science_imports':True,
            'source_hashes':{n:l.sha((BASE/'custodian_tools'/n).read_bytes()) for n in ('launch.py','export_private.py','render_audit.py')},
            'capture_sha256':l.sha((BASE/'custody_tools/capture_lock.py').read_bytes())}
    path=HERE/('report-'+str(time.time_ns())+'.json');path.write_text(json.dumps(report,indent=2))
    print(json.dumps({'process':'synthetic-custodian-review-passed','checks':len(checks),'report':str(path)}))


if __name__=='__main__':main()
