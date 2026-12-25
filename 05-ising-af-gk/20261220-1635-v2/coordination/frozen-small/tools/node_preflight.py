"""Compute-node imports and synthetic launcher checks; no physical entry runs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import socket
import subprocess
import sys
import time
import traceback
from prepare_remote import CONSTRAINT, read_bundle, runtime_check

PYTHON=None  # Set only from the exact frozen runtime inventory before child launch.

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def captured_process(command,diagnostics,stage,**kwargs):
    """Retain private streams even when subprocess.run raises after killing its child."""
    diagnostics.update(stage=stage,timed_out=False)
    try:
        proc=subprocess.run(command,capture_output=True,**kwargs)
    except subprocess.TimeoutExpired as exc:
        diagnostics.update(returncode=None,timed_out=True,timeout_seconds=exc.timeout,
                           stdout_hex=(exc.stdout or b'').hex(),stderr_hex=(exc.stderr or b'').hex())
        raise
    diagnostics.update(returncode=proc.returncode,stdout_hex=proc.stdout.hex(),stderr_hex=proc.stderr.hex())
    return proc

def regression_code():
    return '''import importlib, sys, unittest
from pathlib import Path
sys.path.insert(0, sys.argv[1])
if 'test_synthetic' in sys.argv[2:]:
    import inspect, model
    def blocked(*args, **kwargs):
        raise RuntimeError('model function prohibited in synthetic regression')
    for name, value in list(vars(model).items()):
        if inspect.isfunction(value) and value.__module__ == 'model':
            setattr(model, name, blocked)
suite = unittest.TestSuite()
for name in sys.argv[2:]:
    module = importlib.import_module(name)
    assert Path(module.__file__).resolve() == (Path(sys.argv[1]) / (name+'.py')).resolve()
    suite.addTests(unittest.defaultTestLoader.loadTestsFromModule(module))
result = unittest.TextTestRunner(verbosity=2).run(suite)
sys.exit(not result.wasSuccessful())
'''

def dummy(folder, supervisor, sealed, expect_failure=False, diagnostics=None):
    from cryptography.fernet import Fernet
    src=folder/'src';src.mkdir(parents=True)
    shutil.copyfile(supervisor,src/'supervisor.py')
    if sealed:
        shutil.copyfile(sealed,src/'sealed.py')
        (src/'reference.py').write_text('''import contextlib
class DummyNP:
 @staticmethod
 def errstate(**kwargs):return contextlib.nullcontext()
np=DummyNP()
def _calculate(done):
 for stage in ('spectra','unsplit','H0','projected','finite_0_matrices','finite_0','finite_1_matrices','finite_1','diagnostics'):
  done(stage, {'kind':'synthetic-only'})
 return {name:{'kind':'synthetic-only'} for name in ('spectra','matrices','diagnostics')}
''')
        role,entry='ed','sealed.py'
    else:
        (src/'dummy.py').write_text('''import os,sys
from pathlib import Path
from cryptography.fernet import Fernet
with os.fdopen(3,'rb') as stream:key=stream.read(45)
box=Fernet(key)
target=Path(sys.argv[2]);target.mkdir()
(target/'dummy.box').write_bytes(box.encrypt(b'{"kind":"synthetic-only"}'))
print('{"process":"sealed"}')
''')
        role,entry='mc','dummy.py'
    manifest=dict(target=str(folder/'target'),role=role,entry=entry,python=PYTHON,
                  sources={p.name:sha(p) for p in src.iterdir()},attempt='synthetic',
                  image='synthetic',config='synthetic',key_id='synthetic',submitted='synthetic')
    mp=folder/'manifest.json';mp.write_text(json.dumps(manifest))
    receipt=folder/'receipt.boxlines';key=Fernet.generate_key();box=Fernet(key)
    with (folder/'synthetic.key').open('xb') as stream:stream.write(key)
    (folder/'synthetic.key').chmod(0o600)
    env=dict(os.environ,GK_MANIFEST=('synthetic-mismatch' if expect_failure else sha(mp)),GK_JOB=os.environ['SLURM_JOB_ID'])
    r,w=os.pipe()
    if r!=3:
        os.close(r);os.close(w)
        raise RuntimeError('synthetic preflight descriptor 3 must be free')
    p=subprocess.Popen([PYTHON,'-B','-E','-s',str(src/'supervisor.py'),str(mp),str(receipt)],
                       pass_fds=(3,),env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,start_new_session=True)
    os.close(r);os.write(w,key);os.close(w)
    timed_out=False
    try:out,err=p.communicate(timeout=60)
    except subprocess.TimeoutExpired:
        timed_out=True
        try:os.killpg(p.pid,signal.SIGTERM)
        except ProcessLookupError:pass
        try:out,err=p.communicate(timeout=5)
        except subprocess.TimeoutExpired:
            try:os.killpg(p.pid,signal.SIGKILL)
            except ProcessLookupError:pass
            out,err=p.communicate()
    state={'kind':'synthetic-only','returncode':p.returncode,'stdout_hex':out.hex(),
           'stderr_hex':err.hex(),'timed_out':timed_out,'directory':str(folder)}
    if diagnostics is not None:diagnostics.update(state)
    if timed_out:raise RuntimeError('synthetic supervisor timeout; process group reaped')
    events=[json.loads(box.decrypt(line)) for line in receipt.read_bytes().splitlines()]
    if diagnostics is not None:diagnostics['events']=events
    expected=b'{"process":"failed"}\n' if expect_failure else b'{"process":"sealed"}\n'
    if out!=expected or (p.returncode==0)==expect_failure:raise RuntimeError('synthetic supervisor status mismatch')
    if not expect_failure and err:raise RuntimeError('unexpected synthetic scheduler stderr')
    if expect_failure and not any(x.get('error') for x in events):raise RuntimeError('synthetic failure not sealed')
    if not expect_failure:
        outputs={p.name:json.loads(box.decrypt(p.read_bytes())) for p in (folder/'target').glob('*.box')}
        expected_names={'spectra.box','matrices.box','diagnostics.box'} if sealed else {'dummy.box'}
        if set(outputs)!=expected_names or any(v!={'kind':'synthetic-only'} for v in outputs.values()):
            raise RuntimeError('synthetic worker products differ')
    return dict(state,receipt_events=len(events))

def run(args, details):
    global PYTHON
    bundle,meta=read_bundle(args.bundle,args.bundle_sha256)
    details['runtime']=runtime_check(json.loads((bundle/'evidence/runtime-inventory.json').read_text()))
    PYTHON=details['runtime']['executable']
    node=socket.gethostname().split('.')[0]
    if not os.environ.get('SLURM_JOB_ID','').isdecimal() or os.environ.get('SLURM_ARRAY_TASK_ID') or os.getenv('SLURM_RESTART_COUNT','0')!='0' or not node.startswith('epyc9755-') or os.environ.get('SLURM_JOB_NODELIST')!=node:
        raise RuntimeError('ordinary single epyc9755 compute-node allocation required')
    details['node']=node
    details['constraint']=CONSTRAINT
    details['job']=os.environ['SLURM_JOB_ID']
    details['bundle_sha256']=args.bundle_sha256
    details['imports']={}
    base=args.output/'fixtures';base.mkdir(mode=0o700)
    if True:  # Preserve private fixtures and receipts on both success and failure.
        for role in ('mc','ed'):
            target=base/('imports-'+role);shutil.copytree(bundle/role,target)
            names=sorted(p.stem for p in target.glob('*.py'))
            code='import importlib,json,sys,hashlib;from pathlib import Path;sys.path.insert(0,sys.argv[1]);mods=[importlib.import_module(n) for n in sys.argv[2:]];'
            code+='assert all(Path(m.__file__).resolve()==(Path(sys.argv[1])/(n+".py")).resolve() for n,m in zip(sys.argv[2:],mods));'
            code+=('import transport;transport.preflight();' if role=='mc' else '')
            code+='print(json.dumps({"process":"imports-verified","origins":{n:{"path":m.__file__,"sha256":hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest()} for n,m in zip(sys.argv[2:],mods)}}))'
            env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
            details['imports'][role]={}
            proc=captured_process([PYTHON,'-B','-E','-s','-c',code,str(target),*names],
                                  details['imports'][role],'imports/'+role,env=env,cwd=target,timeout=120)
            if proc.returncode:raise RuntimeError('role import preflight failed')
        for name,role,failed in (('dummy_mc','mc',False),('dummy_ed','ed',False),('dummy_rejection','mc',True)):
            details[name]={}
            dummy(base/name,bundle/role/'supervisor.py',bundle/'ed/sealed.py' if role=='ed' else None,failed,details[name])
        details['regressions']={}
        for role,tests in (('mc',('test_synthetic',)),('ed',('test_sealed','test_sector_contract'))):
            fixture=base/('regression-'+role);fixture.mkdir()
            origins=(bundle/'audit').glob('*.py') if role=='mc' else [bundle/'ed/sealed.py',bundle/'ed/sector_contract.py']
            for path in origins:shutil.copyfile(path,fixture/path.name)
            for test in tests:shutil.copyfile(bundle/'tests'/role/(test+'.py'),fixture/(test+'.py'))
            code=regression_code()
            env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
            details['regressions'][role]={}
            proc=captured_process([PYTHON,'-B','-E','-s','-c',code,str(fixture),*tests],
                                  details['regressions'][role],'regressions/'+role,env=env,cwd=fixture,timeout=120)
            if proc.returncode:raise RuntimeError('synthetic regression failed')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle',required=True,type=Path)
    parser.add_argument('--bundle-sha256',required=True)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    os.umask(0o077)
    args.output=args.output.absolute();args.output.mkdir(mode=0o700,exist_ok=False)
    from cryptography.fernet import Fernet
    key=Fernet.generate_key();box=Fernet(key)
    with (args.output/'custody.key').open('xb') as stream:stream.write(key)
    (args.output/'custody.key').chmod(0o600)
    details={'kind':'infrastructure_only','started_unix':time.time()};ok=False
    try:run(args,details);ok=True
    except BaseException:details['exception']=traceback.format_exc()
    details['ok']=ok
    data=box.encrypt(json.dumps(details,allow_nan=False).encode())
    with (args.output/'preflight.box').open('xb') as stream:
        stream.write(data);stream.flush();os.fsync(stream.fileno())
    public={'schema':'compute-preflight-selection/1','process':'preflight-passed' if ok else 'preflight-failed',
            'sealed_sha256':hashlib.sha256(data).hexdigest(),'bundle_sha256':args.bundle_sha256,
            'job':os.environ.get('SLURM_JOB_ID'),'node':socket.gethostname().split('.')[0],
            'python':sys.executable,'constraint':CONSTRAINT}
    with (args.output/'node-selection.json').open('xb') as stream:
        stream.write((json.dumps(public,sort_keys=True)+'\n').encode());stream.flush();os.fsync(stream.fileno())
    print(json.dumps(public,sort_keys=True))
    return 0 if ok else 1

if __name__=='__main__':sys.exit(main())
