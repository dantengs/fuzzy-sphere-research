"""Full dummy custody flow; no production paths, real keys, crypto or science modules."""
import copy
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import time
import types
from unittest.mock import patch

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
sys.path.insert(0,str(HERE.parent/'custody_tools'))
import launch as l
import capture_lock as capture

def raw(obj):return (json.dumps(obj,sort_keys=True)+'\n').encode()
def put(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(data)
    return l.sha(data)

def fixture():
    root=Path(tempfile.mkdtemp(prefix='custodian-compat-dummy-'))
    run=root/'run';ops=root/'ops';bundle_dir=root/'bundle';custody=root/'custody'
    for p in (run,ops,bundle_dir,custody):p.mkdir(mode=0o700)
    python=root/'runtime/bin/python';put(python,b'inert interpreter identity only\n')
    put(python.parent.parent/'pyvenv.cfg',b'synthetic configuration\n')
    node='epyc9755-dummy';jobs=dict(mc='901',ed='902',preflight='900')
    budget=dict(partition='synthetic',cpus_per_task=1,memory='1G',walltime='00:01:00')
    resources={r:dict(budget) for r in ('mc','ed','audit','preflight')}
    runtime=dict(executable=str(python),interpreter_sha256=l.sha(python.read_bytes()),version=sys.version,
                 modules={n:dict(path='/synthetic/'+n,version='synthetic') for n in ('numpy','scipy','cryptography')},
                 pth='/synthetic/dummy.pth',pth_sha256=l.sha(b'dummy pth'))
    inventory=dict(pyvenv_config='synthetic configuration\n')
    origins=[runtime['modules'][n]['path'] for n in ('numpy','scipy','cryptography')]
    reviews={
      'evidence/reviews/0-source-clearance.md':b'synthetic source review\n',
      'evidence/reviews/1-ops-infrastructure-review.md':b'synthetic operations review\n',
      'evidence/reviews/2-CUSTODY_SCOPE.md':b'synthetic custody scope\n',
      'evidence/reviews/3-INFRASTRUCTURE_SHA256SUMS':b'synthetic infrastructure list\n'}
    payload=dict(reviews)
    payload.update({'mc/worker.py':b'# inert dummy MC\n','ed/worker.py':b'# inert dummy ED\n',
                    'ed/formal.jl':b'# inert synthetic Julia source; never evaluated\n','ed/CONTRACT.md':b'synthetic contract\n',
                    'evidence/runtime-inventory.json':raw(inventory),'evidence/REFERENCE.md':b'synthetic contract\n'})
    payload['audit/audit.py']=b'''from pathlib import Path
import json
calls=0
def audit_once(target,mc,ed,output,attestation):
 global calls
 calls+=1
 path=Path(target);path.mkdir()
 (path/'audit.box').write_bytes(json.dumps({'kind':'synthetic-only','attestation':attestation}).encode())
'''
    payload['audit/transport.py']=('def preflight():return '+repr(origins)+'\n').encode()
    for name in ('evidence','model','spectrum'):payload['audit/'+name+'.py']=b'# inert synthetic module, no science\n'
    helper='''import hashlib,json
from pathlib import Path
RUNTIME=REPLACE_RUNTIME
def read_bundle(folder,digest):
 data=(Path(folder)/'bundle.json').read_bytes()
 assert hashlib.sha256(data).hexdigest()==digest
 meta=json.loads(data)
 for name,expected in meta['files'].items():assert hashlib.sha256((Path(folder)/name).read_bytes()).hexdigest()==expected
 return folder,meta
def runtime_check(record):return RUNTIME
def node_selection(path,digest,image,python):
 data=Path(path).read_bytes();assert hashlib.sha256(data).hexdigest()==digest
 obj=json.loads(data);assert obj['bundle_sha256']==image and obj['python']==python
 return data,obj
def render_script(run,role,manifest,resources,python,node):return '# inert '+role+' '+manifest+'\\n'
'''.replace('REPLACE_RUNTIME',repr(runtime))
    payload['tools/prepare_remote.py']=helper.encode()
    bundle=dict(schema='isolated-role-bundle/1',files={n:l.sha(v) for n,v in payload.items()},
                entries={r:'worker.py' for r in ('mc','ed')},plan_sha256=l.sha(b'synthetic plan'),
                reference_sha256=l.sha(payload['evidence/REFERENCE.md']),
                source_commits={'mc':'1'*40,'ed':'2'*40,'audit':'1'*40},deployment_resources=resources,
                reviews=[dict(name=n,sha256=l.sha(v)) for n,v in reviews.items()])
    for name,data in payload.items():put(bundle_dir/name,data)
    image=put(bundle_dir/'bundle.json',raw(bundle))
    pf=ops/'preflight';pf.mkdir()
    details=dict(ok=True,runtime=runtime,job=jobs['preflight'],node=node,constraint='epyc9755',bundle_sha256=image,
                 imports={},regressions={r:dict(returncode=0) for r in ('mc','ed')},
                 dummy_mc=dict(returncode=0),dummy_ed=dict(returncode=0),dummy_rejection=dict(returncode=1))
    for role in ('mc','ed'):
        facts={'worker':dict(path='/synthetic/'+role+'/worker.py',sha256=bundle['files'][role+'/worker.py'])}
        source_files={n.split('/',1)[1]:h for n,h in bundle['files'].items() if n.startswith(role+'/')}
        details['imports'][role]=dict(returncode=0,stdout_hex=raw(dict(process='imports-verified',origins=facts,source_files=source_files)).hex())
    pf_sha=put(pf/'preflight.box',raw(details))
    selection=dict(schema='compute-preflight-selection/1',process='preflight-passed',bundle_sha256=image,
                   python=str(python),constraint='epyc9755',node=node,job=jobs['preflight'],sealed_sha256=pf_sha)
    selection_sha=put(pf/'node-selection.json',raw(selection))
    scheduler_pf=(f'JobId={jobs["preflight"]} JobState=COMPLETED ExitCode=0:0 NodeList={node} Features=epyc9755 Requeue=0 Restarts=0\n').encode()
    scheduler_pf_sha=put(custody/'preflight-record.txt',scheduler_pf)
    markers={'mc':b'M'*44,'ed':b'E'*44,'preflight':b'P'*44}
    manifests={};scripts={r:str(run/'scripts'/(r+'.sbatch')) for r in ('mc','ed')}
    for role in ('mc','ed'):
        m=dict(role=role,entry='worker.py',python=str(python),target=str(run/'attempts'/role),attempt=run.name+'-'+role,
               image=image,config=bundle['plan_sha256'],sources={n.split('/',1)[1]:h for n,h in bundle['files'].items() if n.startswith(role+'/')},
               resources=resources[role],reference_sha256=bundle['reference_sha256'],source_commits=bundle['source_commits'],
               node=node,constraint='epyc9755',node_selection_sha256=selection_sha,runtime=runtime,key_id=l.sha(markers[role]))
        manifests[role]=put(run/'manifests'/(role+'.json'),raw(m))
        for name,data in payload.items():
            if name.startswith(role+'/'):put(run/'sources'/name,data)
        put(run/'scripts'/(role+'.sbatch'),('# inert '+role+' '+manifests[role]+'\n').encode())
        opaque=b'synthetic opaque bytes only\n';put(run/'attempts'/role/'spectra.box',opaque)
        events=[dict(run=manifests[role],job=jobs[role],host=node,allocation={'JOB_ID':jobs[role],'ARRAY_TASK_ID':None},
                     executable=str(python),version=sys.version,interpreter_sha256=runtime['interpreter_sha256']),
                dict(stage='starting'),dict(exit=0,files={'spectra.box':l.sha(opaque)},stdout=b'{"process":"sealed"}\n'.hex(),stderr='',cpu=1,rss=1,child_wall=1)]
        put(run/'receipts'/role/'receipt.boxlines',b''.join(raw(e) for e in events))
        put(run/'private'/role/(jobs[role]+'.stdout'),b'{"process":"sealed"}\n')
        put(run/'private'/role/(jobs[role]+'.stderr'),b'')
    prepared=dict(manifests=manifests,bundle_sha256=image,run_directory=str(run),node=node,constraint='epyc9755',
                  node_selection_sha256=selection_sha,scripts=scripts,resources=resources,reference_sha256=bundle['reference_sha256'],
                  plan_sha256=bundle['plan_sha256'],review_hashes=bundle['reviews'],runtime=runtime)
    put(run/'bundle.json',raw(bundle));put(run/'PREPARED.json',raw(prepared));put(run/'deployment.sha256',b'inert synthetic checksum index\n')
    for name,data in payload.items():
        if name.startswith('evidence/'):put(run/name,data)
    put(run/'evidence/node-selection.json',raw(selection))
    reg=dict(schema='ising-af-gk-pre-execution/2',registered_utc='2026-01-01T00:00:00Z',bundle_sha256=image,
             archive_sha256=l.sha(b'synthetic bundle archive'),run=str(run),node=node,constraint='epyc9755',python=str(python),
             mc_commit='1'*40,ed_commit='2'*40,contract_sha256=bundle['reference_sha256'],manifests=manifests,scripts=scripts,
             preflight_job=jobs['preflight'],node_selection_sha256=selection_sha,preflight_scheduler_sha256=scheduler_pf_sha,
             infrastructure_manifest_sha256=bundle['files']['evidence/reviews/3-INFRASTRUCTURE_SHA256SUMS'],
             science_review_sha256=bundle['files']['evidence/reviews/0-source-clearance.md'],
             operations_review_sha256=bundle['files']['evidence/reviews/1-ops-infrastructure-review.md'],
             attempts_per_role=1,requeue=False,root_role='synthetic infrastructure-only',custody_scope='synthetic procedural custody',
             previous_version='synthetic historical preservation',next_size_gate='synthetic scope marker',user_steering='synthetic scope marker')
    reg_sha=put(custody/'pre-execution-registration.json',raw(reg))
    for role,job in jobs.items():put(custody/(role+'-submission.txt'),(job+'\n').encode())
    cfg=dict(schema='custodian-config/2',constraint='epyc9755',ops=str(ops),run=str(run),root=str(custody),bundle=str(bundle_dir),
             python=str(python),node=node,bundle_sha256=image,registration_sha256=reg_sha,jobs=jobs,
             preflight=dict(directory=str(pf),scheduler_path=str(custody/'preflight-record.txt'),scheduler_sha256=scheduler_pf_sha,box_sha256=pf_sha),
             node_selection=dict(path=str(pf/'node-selection.json'),sha256=selection_sha),scope_member='evidence/reviews/2-CUSTODY_SCOPE.md',
             deployment_resources=resources)
    cfg_sha=put(custody/'config.json',raw(cfg));l.configure(custody/'config.json',cfg_sha)
    locks={}
    for role in ('mc','ed'):
        job=jobs[role]
        sched=(f'JobId={job} Requeue=0 Restarts=0 NodeList={node} JobState=COMPLETED ExitCode=0:0 Command={scripts[role]} '
               f'StdOut={run}/private/{role}/{job}.stdout StdErr={run}/private/{role}/{job}.stderr '
               'Partition=synthetic CPUs/Task=1 NumTasks=1 TimeLimit=00:01:00 ReqTRES=cpu=1,mem=1G,node=1 Features=epyc9755\n').encode()
        result=capture.capture(run,role,job,root/('lock-'+role),lambda unused,s=sched:s)
        locks[role]=dict(path=str(root/('lock-'+role)),sha256=result['lock_sha256'])
    approval=dict(target=str(custody/'once/audit'),bundle=image,config_sha256=cfg_sha,launcher=l.sha(Path(l.__file__).read_bytes()),
                  reviewer='synthetic reviewer',reviewed_utc='2026-01-01T00:00:00Z',instruction='synthetic one-use test',
                  scope=bundle['files'][cfg['scope_member']],locks=locks,**{k:True for k in l.FLAGS})
    approval_sha=put(custody/'authorization.json',raw(approval))
    return dict(root=root,run=run,custody=custody,python=python,node=node,jobs=jobs,bundle=bundle,reg=reg,cfg=cfg,cfg_sha=cfg_sha,
                approval_sha=approval_sha,markers=markers,pf=pf,locks=locks,prepared=prepared)


def main():
    if os.name!='posix' or not (sys.flags.ignore_environment and sys.flags.no_user_site and sys.dont_write_bytecode):
        raise RuntimeError('Run pure synthetic test with python -B -E -s on Linux')
    f=fixture();checks=[]
    assert l.registration(f['reg'],f['bundle'])==f['reg']['manifests'];checks.append('exact_nested_v2_registration')
    # Compare only the schema/key layout of the designated immutable metadata.
    actual=json.loads((HERE/'registration.example.json').read_bytes())
    assert set(actual)==set(f['reg']) and set(actual['manifests'])==set(f['reg']['manifests']) and set(actual['scripts'])==set(f['reg']['scripts'])
    checks.append('fixture_matches_prospective_registration_schema')
    def reject(name,change):
        reg=copy.deepcopy(f['reg']);change(reg)
        try:l.registration(reg,f['bundle'])
        except (ValueError,KeyError):checks.append(name)
        else:raise AssertionError(name)
    reject('wrong_schema',lambda r:r.__setitem__('schema','legacy'))
    reject('missing_manifests',lambda r:r.pop('manifests'))
    reject('missing_role',lambda r:r['manifests'].pop('mc'))
    reject('extra_role',lambda r:r['manifests'].__setitem__('audit','a'*64))
    reject('extra_flat_alias_even_if_equal',lambda r:r.__setitem__('mc_manifest',r['manifests']['mc']))
    reject('malformed_digest',lambda r:r['manifests'].__setitem__('mc','NOT-A-DIGEST'))
    reject('uppercase_digest',lambda r:r['manifests'].__setitem__('mc','A'*64))
    reject('missing_script_role',lambda r:r['scripts'].pop('ed'))
    reject('extra_script_role',lambda r:r['scripts'].__setitem__('audit','/synthetic/script'))
    reject('contradictory_script',lambda r:r['scripts'].__setitem__('mc','/synthetic/wrong-script'))
    reject('contradictory_source',lambda r:r.__setitem__('mc_commit','3'*40))
    reject('contradictory_preflight',lambda r:r.__setitem__('preflight_job','999'))
    reject('contradictory_review',lambda r:r.__setitem__('operations_review_sha256','4'*64))
    reject('contradictory_contract',lambda r:r.__setitem__('contract_sha256','5'*64))
    reject('boolean_attempt_count',lambda r:r.__setitem__('attempts_per_role',True))
    l.OUT=f['root']/'negative-stage';l.OUT.mkdir()
    mismatch=copy.deepcopy(f['reg']);mismatch['manifests']['mc']='6'*64
    try:l.archive('mc',f['locks']['mc'],mismatch,f['bundle'])
    except ValueError:checks.append('registered_manifest_vs_lock_contradiction')
    else:raise AssertionError('manifest contradiction accepted')
    original_prepared=(f['run']/'PREPARED.json').read_bytes()
    sched=(Path(f['locks']['mc']['path'])/'scheduler-final.txt').read_bytes()
    for name,change in (
        ('prepared_missing_role',lambda p:p['manifests'].pop('ed')),
        ('prepared_extra_role',lambda p:p['manifests'].__setitem__('audit','7'*64)),
        ('prepared_manifest_contradiction',lambda p:p['manifests'].__setitem__('mc','7'*64)),
        ('prepared_script_contradiction',lambda p:p['scripts'].__setitem__('mc','/synthetic/wrong-script'))):
        altered=copy.deepcopy(f['prepared']);change(altered)
        put(f['run']/'PREPARED.json',raw(altered))
        lockdir=f['root']/('lock-'+name)
        cap=capture.capture(f['run'],'mc',f['jobs']['mc'],lockdir,lambda unused:sched)
        l.OUT=f['root']/name;l.OUT.mkdir()
        try:l.archive('mc',dict(path=str(lockdir),sha256=cap['lock_sha256']),f['reg'],f['bundle'])
        except ValueError:checks.append(name)
        else:raise AssertionError(name)
    put(f['run']/'PREPARED.json',original_prepared)
    # No actual cipher exists: this is a plaintext identity test double only.
    class DummyBox:
        def __init__(self,marker):pass
        @staticmethod
        def generate_key():return b'A'*44
        def decrypt(self,data):return data
    crypto=types.ModuleType('cryptography');fernet=types.ModuleType('cryptography.fernet');fernet.Fernet=DummyBox
    accessed=[]
    def synthetic_marker(path):
        accessed.append(str(path))
        if path==f['pf']/'custody.key':return f['markers']['preflight']
        for role in ('mc','ed'):
            if path==f['run']/'keys'/(role+'.key'):return f['markers'][role]
        raise AssertionError('unexpected marker access')
    env={'SLURM_JOB_ID':'903','SLURM_RESTART_COUNT':'0','OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'}
    previous_argv=sys.argv[:]
    try:
        bad=fixture()
        bad['reg']['manifests']['mc']='8'*64
        bad['cfg']['registration_sha256']=put(bad['custody']/'pre-execution-registration.json',raw(bad['reg']))
        bad_cfg_sha=put(bad['custody']/'config.json',raw(bad['cfg']))
        bad_approval=json.loads((bad['custody']/'authorization.json').read_bytes());bad_approval['config_sha256']=bad_cfg_sha
        bad_auth_sha=put(bad['custody']/'authorization.json',raw(bad_approval))
        sys.argv=['synthetic-launch',str(bad['custody']/'config.json'),bad_cfg_sha,bad_auth_sha]
        def prohibited_marker(path):raise AssertionError('invalid metadata reached marker boundary')
        with patch.dict(os.environ,env),patch.object(sys,'executable',str(bad['python'])),\
             patch.object(l.socket,'gethostname',lambda:bad['node']),patch.object(l,'secret',prohibited_marker):
            os.environ.pop('SLURM_ARRAY_TASK_ID',None)
            try:l.main()
            except ValueError:checks.append('full_bad_registration_stops_before_marker_boundary')
            else:raise AssertionError('bad full registration accepted')
            assert (l.OUT/'exception.private').is_file() and json.loads((l.OUT/'termination.json').read_bytes())['completed'] is False
            checks.append('failed_metadata_attempt_preserved')
            try:l.main()
            except FileExistsError:checks.append('failed_metadata_attempt_cannot_retry')
            else:raise AssertionError('failed guard reused')
        sys.argv=['synthetic-launch',str(f['custody']/'config.json'),f['cfg_sha'],f['approval_sha']]
        with patch.dict(sys.modules,{'cryptography':crypto,'cryptography.fernet':fernet}),patch.dict(os.environ,env),\
             patch.object(sys,'executable',str(f['python'])),patch.object(l.socket,'gethostname',lambda:f['node']),patch.object(l,'secret',synthetic_marker):
            os.environ.pop('SLURM_ARRAY_TASK_ID',None)
            l.main()
            checks.append('full_actual_launcher_to_dummy_audit')
            assert sys.modules['audit'].calls==1
            end=json.loads((l.OUT/'termination.json').read_bytes());assert end['completed'] and end['receipt_checks']
            assert json.loads((l.OUT/'registration-validation.json').read_bytes())['compatibility_revision']==l.COMPAT_REVISION
            checks.append('nested_registration_reaches_private_validation_and_audit')
            try:l.main()
            except FileExistsError:checks.append('once_guard_survives_compatibility_fix')
            else:raise AssertionError('second audit permitted')
            assert sys.modules['audit'].calls==1
            # Export only dummy plaintext through the same identity double; no real key is read.
            import export_private as export
            release=dict(config_sha256=f['cfg_sha'],terminal_reconciled=True,reviewer='synthetic',release_authorized=True,
                         termination_sha256=l.sha((l.OUT/'termination.json').read_bytes()),job='903',authorization_sha256=f['approval_sha'])
            release_sha=put(l.ROOT/'release.json',raw(release))
            export.Fernet=DummyBox;export.secret=lambda path:b'A'*44
            export.export(f['custody']/'config.json',f['cfg_sha'],release_sha)
            assert (l.ROOT/'release-private/audit.json').read_bytes()==(l.OUT/'audit/audit.box').read_bytes()
            checks.append('unchanged_export_matches_compatibility_config')
    finally:sys.argv=previous_argv
    import render_audit
    put(f['custody']/'launch.py',Path(l.__file__).read_bytes())
    script=render_audit.render(f['custody']/'config.json',f['cfg_sha'],f['custody']/'launch.py',l.sha(Path(l.__file__).read_bytes()),f['approval_sha'])
    assert l.sha(Path(l.__file__).read_bytes()) in script and f['cfg_sha'] in script
    checks.append('unchanged_renderer_pins_new_launcher')
    report=dict(kind='infrastructure_only',synthetic_only=True,no_science_imports=True,no_real_keys_or_crypto=True,
                fixture_root=str(f['root']),checks=checks,synthetic_marker_accesses=len(accessed),
                source_hashes={n:l.sha((HERE/n).read_bytes()) for n in ('launch.py','export_private.py','render_audit.py','test_registration_compat.py')})
    target=HERE/('TEST_REPORT-'+str(time.time_ns())+'.json');target.write_bytes(raw(report))
    print(json.dumps(dict(process='synthetic-registration-compat-passed',checks=len(checks),report=str(target))))

if __name__=='__main__':main()
