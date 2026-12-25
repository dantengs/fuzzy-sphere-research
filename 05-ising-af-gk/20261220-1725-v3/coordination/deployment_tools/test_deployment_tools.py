"""Pure synthetic Git/blob/package tests; no worker entry is imported or run."""
import copy
import importlib.util
import json
from pathlib import Path, PurePosixPath
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent

def load(name):
    spec=importlib.util.spec_from_file_location(name,HERE/(name+'.py'))
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module

def main():
    freeze=load('freeze_bundle');remote=load('prepare_remote');preflight=load('node_preflight')
    compile(preflight.regression_code(),'<synthetic-regression>','exec')
    root=HERE/('synthetic-test-'+str(time.time_ns()));root.mkdir()
    repo=root/'repo';repo.mkdir()
    def git(*args):return subprocess.check_output(['git','-C',str(repo),*args],stderr=subprocess.PIPE).decode().strip()
    git('init');git('config','user.email','synthetic@example.invalid');git('config','user.name','Synthetic Test')
    sources={'mc/worker.py':'# synthetic worker: never executed\n',
             'mc/supervisor.py':'# synthetic infrastructure: never executed\n',
             'ed/formal.py':'# synthetic formal bridge: never executed\n',
             'ed/reference.py':'# synthetic excluded auxiliary: never executed\n',
             'ed/formal.jl':'# inert synthetic Julia asset: never executed\n',
             'ed/CONTRACT.md':'synthetic shared byte contract\n',
             'ed/sealed.py':'# synthetic sealed entry: never executed\n',
             'ed/sector_contract.py':'# synthetic contract helper: never executed\n',
             'audit/check.py':'# synthetic audit: never executed\n',
             'mc/test_synthetic.py':'# packaging fixture only\n',
             'ed/test_sealed.py':'# packaging fixture only\n',
             'ed/test_sector_contract.py':'# packaging fixture only\n',
             'ed/test_formal.py':'# packaging fixture only\n',
             'mc/REFERENCE.md':'synthetic shared byte contract\n',
             'ed/REFERENCE.md':'synthetic shared byte contract\n',
             'mc/PLAN.md':'synthetic deployment plan; no scientific parameters\n'}
    for name,text in sources.items():
        path=repo/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text)
    git('add','.');git('commit','-m','Synthetic fixture')
    commit=git('rev-parse','HEAD')
    runtime=root/'runtime-inventory.json';runtime.write_text('{"kind":"synthetic-only"}\n')
    review=root/'review.md';review.write_text('Synthetic review placeholder for packaging test only.\n')
    spec={'mc':{'repo':str(repo),'commit':commit,'files':['mc/worker.py','mc/supervisor.py'],'entry':'worker.py'},
          'ed':{'repo':str(repo),'commit':commit,'files':['ed/formal.py','ed/formal.jl','ed/CONTRACT.md','ed/sealed.py','ed/sector_contract.py'],'entry':'sealed.py'},
          'audit':{'repo':str(repo),'commit':commit,'files':['audit/check.py']},
          'synthetic_tests':{role:{'repo':str(repo),'commit':commit,'files':[role+'/'+name for name in names]} for role,names in (('mc',('test_synthetic.py',)),('ed',('test_sealed.py','test_sector_contract.py','test_formal.py')))},
          'reference':{'mc_path':'mc/REFERENCE.md','ed_path':'ed/REFERENCE.md'},
          'plan_path':'mc/PLAN.md','runtime_inventory':str(runtime),'reviews':[str(review)],
          'deployment_resources':{role:{'partition':'synthetic','cpus_per_task':1,'memory':'1G','walltime':'00:01:00'} for role in ('mc','ed','audit','preflight')}}
    # A working-tree edit must not change committed blob exports.
    (repo/'mc/worker.py').write_text('raise RuntimeError("UNCOMMITTED MUST NOT BE EXPORTED")\n')
    package=freeze.build(spec,root/'bundle')
    folder,meta=remote.read_bundle(root/'bundle',package['bundle_sha256'])
    checks=[]
    def check(name,value):
        if not value:raise AssertionError(name)
        checks.append(name)
    check('exports_committed_bytes_only',(folder/'mc/worker.py').read_text()==sources['mc/worker.py'])
    check('ed_exact_separation',set(p.name for p in (folder/'ed').iterdir())=={'formal.py','formal.jl','CONTRACT.md','sealed.py','sector_contract.py','supervisor.py'})
    check('mc_contains_no_ed_audit',set(p.name for p in (folder/'mc').iterdir())=={'worker.py','supervisor.py'})
    check('shared_supervisor_bytes',(folder/'mc/supervisor.py').read_bytes()==(folder/'ed/supervisor.py').read_bytes())
    check('tools_in_freeze',all('tools/'+n in meta['files'] for n in freeze.TOOLS))
    check('synthetic_tests_separate',all('tests/'+role+'/'+name in meta['files'] for role,name in (('mc','test_synthetic.py'),('ed','test_sealed.py'),('ed','test_sector_contract.py'))))
    check('review_and_contract_hashes',bool(meta['reviews']) and meta['reference_sha256']==freeze.sha(sources['mc/REFERENCE.md'].encode()))
    blocked=copy.deepcopy(spec);blocked['ed_backend']={'freeze_blocked':True}
    try:freeze.build(blocked,root/'blocked-backend')
    except ValueError:checks.append('refuses_unreviewed_backend_interface')
    else:raise AssertionError('unreviewed backend freeze accepted')
    try:freeze.build(spec,root/'bundle')
    except FileExistsError:checks.append('refuses_output_overwrite')
    else:raise AssertionError('overwrite accepted')
    bad=copy.deepcopy(spec);bad['ed']['files'].append('audit/check.py')
    try:freeze.build(bad,root/'bad-role')
    except ValueError:checks.append('refuses_wrong_ed_whitelist')
    else:raise AssertionError('wrong whitelist accepted')
    bad=copy.deepcopy(spec);bad['ed']['files'].append('ed/reference.py')
    try:freeze.build(bad,root/'bad-auxiliary')
    except ValueError:checks.append('refuses_auxiliary_reference_in_formal_ed')
    else:raise AssertionError('auxiliary reference accepted')
    bad=copy.deepcopy(spec);bad['reference']['ed_path']='mc/PLAN.md'
    try:freeze.build(bad,root/'bad-reference')
    except ValueError:checks.append('refuses_reference_mismatch')
    else:raise AssertionError('reference mismatch accepted')
    julia_asset=folder/'ed/formal.jl';original_julia=julia_asset.read_bytes();julia_asset.write_bytes(b'synthetic asset corruption\n')
    try:remote.read_bundle(folder,package['bundle_sha256'])
    except ValueError:checks.append('refuses_changed_julia_asset_bytes')
    else:raise AssertionError('Julia asset corruption accepted')
    julia_asset.write_bytes(original_julia)
    (folder/'mc/worker.py').write_text('synthetic corruption\n')
    try:remote.read_bundle(folder,package['bundle_sha256'])
    except ValueError:checks.append('refuses_changed_source_bytes')
    else:raise AssertionError('corruption accepted')
    text=remote.render_script(PurePosixPath('/tmp/synthetic_run'),'mc','synthetic-manifest',
                              {'partition':'synthetic','cpus_per_task':1,'memory':'1G','walltime':'00:01:00'},'/synthetic/runtime/bin/python','epyc9755-synthetic')
    check('fd3_uses_file_not_echo','exec 3<' in text and 'echo' not in text)
    check('scheduler_streams_private','/private/mc/%j.stdout' in text and '/private/mc/%j.stderr' in text)
    check('scheduler_identity_bound','GK_JOB="${SLURM_JOB_ID:?}"' in text)
    check('source_manifest_outside_source','/manifests/mc.json' in text and '/sources/mc/supervisor.py' in text)
    report={'kind':'infrastructure_only','synthetic_only':True,'checks':checks,'no_worker_executed':True,
            'no_remote_operation':True,'source_commit':commit,'bundle_sha256':package['bundle_sha256']}
    (root/'TEST_REPORT.json').write_text(json.dumps(report,indent=2))
    print(json.dumps({'report':str(root/'TEST_REPORT.json'),'checks':len(checks),'status':'passed'}))

if __name__=='__main__':main()
