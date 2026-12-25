"""Infrastructure-only copied-launcher tests; all worker payloads are synthetic."""
import contextlib
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import types
from cryptography.fernet import Fernet

HERE = Path(__file__).resolve().parent
WORK = HERE.parents[2]
MC = WORK / '.worktrees/ising-af-gk/experiments/ising_af_gk'
ED = WORK / '.worktrees/ising-af-gk-ed/experiments/ising_af_gk_reference'
SOURCES = {'supervisor.py': MC/'supervisor.py', 'transport.py': MC/'transport.py', 'sealed.py': ED/'sealed.py'}
RUN = HERE / ('run-' + str(time.time_ns()))
RUN.mkdir(mode=0o700)
RESULTS = []

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def record(name, passed, **details):
    RESULTS.append(dict(name=name, passed=bool(passed), **details))

def case(name, worker=None, reference=None, missing_parent=False, bad_manifest=False, hold_writer=False):
    base = RUN/name
    source = base/'src'
    source.mkdir(parents=True)
    shutil.copyfile(SOURCES['supervisor.py'], source/'supervisor.py')
    if reference is not None:
        shutil.copyfile(SOURCES['sealed.py'], source/'sealed.py')
        (source/'reference.py').write_text(reference)
        entry, role = 'sealed.py', 'ed'
    else:
        (source/'synthetic_worker.py').write_text(worker)
        entry, role = 'synthetic_worker.py', 'mc'
    target = base/'missing'/'target' if missing_parent else base/'target'
    manifest = dict(target=str(target), role=role,
                    sources={p.name:sha(p) for p in source.iterdir()},
                    python=sys.executable, attempt='synthetic-attempt', image='synthetic-image',
                    config='synthetic-config', key_id='synthetic-key-label', submitted='synthetic-submit', entry=entry)
    mp = base/'manifest.json'
    mp.write_text(json.dumps(manifest))
    receipt = base/'receipt.boxlines'
    key = Fernet.generate_key()
    box = Fernet(key)
    env = dict(os.environ, GK_MANIFEST=('bad' if bad_manifest else sha(mp)), GK_JOB='synthetic-job', SLURM_JOB_ID='different-synthetic-job')
    r, w = os.pipe()
    if r != 3:
        raise RuntimeError('smoke harness requires free descriptor 3')
    child = subprocess.Popen([sys.executable, '-B', str(source/'supervisor.py'), str(mp), str(receipt)],
                             pass_fds=(3,), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    os.close(r)
    os.write(w,key)
    blocked = None
    if hold_writer:
        time.sleep(0.5)
        blocked = child.poll() is None
    os.close(w)
    out,err = child.communicate(timeout=12)
    events = [json.loads(box.decrypt(line)) for line in receipt.read_bytes().splitlines()] if receipt.exists() else []
    products = {p.name:json.loads(box.decrypt(p.read_bytes())) for p in target.glob('*.box')} if target.is_dir() else {}
    return dict(code=child.returncode, stdout=out.decode(), stderr=err.decode(), events=events, products=products, blocked=blocked)

CLEAN = '''import os,sys,json
from pathlib import Path
from cryptography.fernet import Fernet
with os.fdopen(3,'rb') as stream: key=stream.read(45)
box=Fernet(key)
target=Path(sys.argv[2]); target.mkdir(mode=0o700)
(target/'synthetic.box').write_bytes(box.encrypt(json.dumps({'kind':'synthetic-only'}).encode()))
print('SYNTHETIC_PRIVATE_STDERR',file=sys.stderr)
print('{"process":"sealed"}')
'''
REFERENCE = '''import contextlib,sys
print('SYNTHETIC_PRIVATE_IMPORT_STDOUT')
print('SYNTHETIC_PRIVATE_IMPORT_STDERR',file=sys.stderr)
class DummyNP:
    @staticmethod
    def errstate(**kw): return contextlib.nullcontext()
np=DummyNP()
def _calculate():
    return {name:{'kind':'synthetic-only'} for name in ('spectra','matrices','diagnostics')}
'''

x=case('mc_clean',worker=CLEAN)
record('fd3_and_success_receipt', x['code']==0 and x['stdout']=='{"process":"sealed"}\n' and not x['stderr'] and len(x['products'])==1,
       encrypted_child_stderr=bool(x['events'] and bytes.fromhex(x['events'][-1].get('stderr',''))==b'SYNTHETIC_PRIVATE_STDERR\n'))
record('job_environment_not_crosschecked', x['code']==0 and x['events'][0].get('job')=='synthetic-job', observation='GK_JOB accepted despite different SLURM_JOB_ID; metadata binding only')
x=case('mc_exception',worker=CLEAN.replace("print('{\"process\":\"sealed\"}')", "raise RuntimeError('SYNTHETIC_WORKER_FAILURE')"))
record('worker_exception_captured', x['code']==1 and not x['stderr'] and 'SYNTHETIC_WORKER_FAILURE' not in x['stdout'] and 'SYNTHETIC_WORKER_FAILURE' in bytes.fromhex(x['events'][-1]['stderr']).decode())
x=case('mc_noisy_success',worker=CLEAN+"print('SYNTHETIC_EXTRA_STDOUT')\n")
record('unexpected_child_stdout_fails_closed',x['code']==1 and x['stdout']=='{"process":"failed"}\n' and not x['stderr'])
x=case('fd3_writer_hold',worker=CLEAN,hold_writer=True)
record('fd3_requires_writer_eof',x['blocked'] is True and x['code']==0,observation='44 bytes with writer open waits for EOF; closing writer completes launch')
x=case('ed_clean',reference=REFERENCE)
record('ed_stub_success_and_sealing',x['code']==0 and not x['stderr'] and len(x['products'])==3)
record('ed_private_streams_discarded',x['code']==0 and all('SYNTHETIC_PRIVATE_IMPORT' not in json.dumps(item) for item in x['events']),observation='Worker redirects stdout/stderr to devnull, so routine private streams are not retained in receipts')
x=case('ed_import_failure',reference="raise RuntimeError('SYNTHETIC_IMPORT_FAILURE')\n")
record('ed_import_exception_sealed',x['code']==1 and not x['stderr'] and 'SYNTHETIC_IMPORT_FAILURE' in x['products'].get('failure.box',{}).get('exception',''))
x=case('ed_target_parent_missing',reference=REFERENCE,missing_parent=True)
record('ed_pretry_failure_has_no_diagnostic',x['code']==1 and not x['stderr'] and not x['products'] and all(not e.get('error') for e in x['events']),observation='Directory creation exception swallowed by _main; supervisor records only process failure')
x=case('bad_manifest',worker=CLEAN,bad_manifest=True)
record('manifest_mismatch_fails_closed',x['code']==1 and x['stdout']=='{"process":"failed"}\n' and bool(x['events'][-1].get('error')))
record('supervisor_failure_requires_private_scheduler_stderr', 'Traceback' in x['stderr'],observation='Supervisor repeats caught infrastructure exception onto scheduler stderr after sealing receipt')

# Scalar serialization only: transport imports numpy but these calls do not use it.
# Deliberately do not call its target-environment or matrix preflight on this host.
transport_path=RUN/'transport.py'
shutil.copyfile(SOURCES['transport.py'],transport_path)
sys.modules['numpy']=types.ModuleType('numpy')
spec=importlib.util.spec_from_file_location('ops_transport',transport_path)
t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t)
payload={'kind':'synthetic-only','sequence':['a','b']}
ok=t.decode(t.encode(payload))==payload
rejected=[]
for raw in (b'{"a":1,"a":2}',b'{"a":NaN}',b'{"a":Infinity}'):
    try:t.decode(raw);rejected.append(False)
    except (ValueError,TypeError):rejected.append(True)
folder=RUN/'transport-save';folder.mkdir()
box=Fernet(Fernet.generate_key());t.save(folder,'synthetic',box,payload)
duplicate=False
try:t.save(folder,'synthetic',box,payload)
except FileExistsError:duplicate=True
record('transport_scalar_roundtrip_and_exclusive_save',ok and all(rejected) and duplicate and json.loads(box.decrypt((folder/'synthetic.box').read_bytes()))==payload)

report={'kind':'infrastructure_only','worker_inputs':'synthetic-only','source_hashes':{name:sha(path) for name,path in SOURCES.items()},
        'python':sys.version,'executable':sys.executable,'tests':RESULTS,
        'limitations':['No scientific module imported or read','No cluster job submitted','No target numerical preflight run','Transport scalar tests use a stub numpy import; no numerical claims']}
(RUN/'summary.json').write_text(json.dumps(report,indent=2))
(HERE/'latest-smoke.json').write_text(json.dumps({'run_directory':str(RUN),'summary':str(RUN/'summary.json')},indent=2))
print(json.dumps({'kind':'infrastructure_only','summary':str(RUN/'summary.json'),'checks':len(RESULTS),'all_expected_observations':all(x['passed'] for x in RESULTS)}))
