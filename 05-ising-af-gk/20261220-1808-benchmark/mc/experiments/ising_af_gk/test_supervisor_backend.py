"""Synthetic byte/path/env and launcher tests; never run Julia or physics."""
import copy
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('proposed_supervisor',HERE/'supervisor.py')
api=importlib.util.module_from_spec(spec);spec.loader.exec_module(api)
def raw(obj):return (json.dumps(obj,sort_keys=True)+'\n').encode()
def sha(data):return hashlib.sha256(data).hexdigest()

DUMMY='''import json,os,sys
from pathlib import Path
from cryptography.fernet import Fernet
with os.fdopen(3,'rb') as f:key=f.read(45)
assert len(key)==44
target=Path(sys.argv[2]);target.mkdir()
payload={'kind':'synthetic-only','environment':dict(os.environ)}
(target/'dummy.box').write_bytes(Fernet(key).encrypt(json.dumps(payload).encode()))
print('{"process":"sealed"}')
'''

def fixture(base):
    src=base/'source';src.mkdir(parents=True)
    (src/'supervisor.py').write_bytes((HERE/'supervisor.py').read_bytes())
    (src/'sealed.py').write_text(DUMMY)
    for name in ('formal.py','formal.jl','sector_contract.py','CONTRACT.md'):(src/name).write_text('# inert synthetic asset\n')
    julia=base/'runtime/julia-synthetic/bin/julia';julia.parent.mkdir(parents=True);julia.write_bytes(b'inert interpreter identity; not executable\n')
    project=base/'project';project.mkdir();(project/'Project.toml').write_bytes(b'# synthetic project\n');(project/'Manifest.toml').write_bytes(b'# synthetic manifest\n')
    depot=base/'depot';(depot/'package').mkdir(parents=True);(depot/'package/module.jl').write_bytes(b'# inert package bytes\n')
    (depot/'package/link.jl').symlink_to('module.jl')
    roots=(julia.parent.parent,project,depot)
    index=dict(schema='runtime-file-bindings/1',files={},symlinks={})
    for root in roots:
        for p in root.rglob('*'):
            if p.is_symlink():index['symlinks'][str(p)]=os.readlink(p)
            elif p.is_file():index['files'][str(p)]=sha(p.read_bytes())
    external=base/'synthetic-system-library.so';external.write_bytes(b'inert external system library bytes\n')
    index['files'][str(external)]=sha(external.read_bytes())
    file_manifest=base/'runtime-files.json';inventory=base/'runtime-inventory.json'
    env=dict(ED_JULIA=str(julia),ED_PROJECT=str(project),JULIA_DEPOT_PATH=str(depot),
             JULIA_LOAD_PATH='@:@stdlib',JULIA_PKG_OFFLINE='true',JULIA_NUM_THREADS='1',JULIA_PKG_PRECOMPILE_AUTO='0')
    m=dict(role='ed',target=str(base/'attempt'),entry='sealed.py',python=sys.executable,
           sources=api.inventory(src),attempt='synthetic',image='synthetic',config='synthetic',key_id='synthetic',submitted='synthetic')
    b=dict(schema='ed-julia-backend/1',env=env,
           argv=[str(julia),'--startup-file=no','--history-file=no','--compiled-modules=no','--threads=1','--project='+str(project),str(src/'formal.jl')],
           assets={name:m['sources'][name] for name in ('sealed.py','formal.py','formal.jl','sector_contract.py','CONTRACT.md')})
    def bind():
        file_manifest.write_bytes(raw(index));b['file_manifest']=dict(path=str(file_manifest),sha256=sha(file_manifest.read_bytes()))
        inventory.write_bytes(raw(dict(schema='fuzzified-runtime-inventory/1',file_manifest=b['file_manifest'],kind='synthetic-only')))
        b['runtime_inventory']=dict(path=str(inventory),sha256=sha(inventory.read_bytes()))
    bind();m['ed_backend']=b
    return dict(base=base,src=src,manifest=m,backend=b,index=index,bind=bind,julia=julia,project=project,depot=depot,external=external)

def launch(f,role='ed',invalid=False,overflow=False):
    from cryptography.fernet import Fernet
    m=copy.deepcopy(f['manifest']);m['role']=role
    m['process_limits']=dict(wall_seconds=6, stdout_bytes=256, stderr_bytes=1024)
    if role=='mc':
        m.pop('ed_backend')
        src=f['base']/'mc-source'
        src.mkdir()
        (src/'supervisor.py').write_bytes((HERE/'supervisor.py').read_bytes())
        (src/'workflow.py').write_text(DUMMY)
        for name in ('model','sampler','estimator','spectrum','transport'):
            (src/(name+'.py')).write_text('# synthetic')
        f=dict(f,src=src)
        m.update(entry='workflow.py',sources=api.inventory(src))
    m['target']=str(f['base']/('attempt-'+role+('-invalid' if invalid else '')))
    if overflow:
        m['process_limits']['stdout_bytes']=8
        m['target']+='-overflow'
        role+='-overflow'
    if invalid:m['ed_backend']['env']['LD_PRELOAD']='/synthetic/forbidden'
    mp=f['base']/('manifest-'+role+('-invalid' if invalid else '')+'.json');mp.write_bytes(raw(m))
    receipt=mp.with_suffix('.receipt');key=Fernet.generate_key();box=Fernet(key)
    env=dict(PATH=os.defpath,SLURM_JOB_ID='900001',GK_JOB='900001',GK_MANIFEST=sha(mp.read_bytes()),
             JULIA_DEPOT_PATH='/synthetic/unapproved-parent',ED_JULIA='/synthetic/unapproved-parent',UNAPPROVED_DUMMY='not inherited')
    for name in ('SLURM_ARRAY_TASK_ID','SLURM_ARRAY_JOB_ID'):env.pop(name,None)
    r,w=os.pipe()
    if r!=3:raise RuntimeError('synthetic fd3 must be free')
    child=subprocess.Popen([sys.executable,'-B','-E','-s',str(f['src']/'supervisor.py'),str(mp),str(receipt)],
                           pass_fds=(3,),env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    os.close(r);os.write(w,key);os.close(w)
    out,err=child.communicate(timeout=15)
    events=[json.loads(box.decrypt(line)) for line in receipt.read_bytes().splitlines()]
    if overflow:
        assert child.returncode!=0 and out==b'{"process":"failed"}\n' and not err
        assert events[-1]['limit_violation']=='stdout_bytes'
        assert len(bytes.fromhex(events[-1]['stdout']))==8
        return dict(returncode=child.returncode,receipt_events=len(events))
    if invalid:
        assert child.returncode!=0 and out==b'{"process":"failed"}\n' and any('error' in e for e in events)
        assert not Path(m['target']).exists()
        return dict(returncode=child.returncode,worker_started=False,receipt_events=len(events))
    assert child.returncode==0 and out==b'{"process":"sealed"}\n' and err==b'' and len(events)==3
    assert events[1]['python_sources']=={k:v for k,v in m['sources'].items() if k.endswith('.py')}
    assert events[1]['process_limits']==m['process_limits'] and events[-1]['limit_violation'] is None
    payload=json.loads(box.decrypt((Path(m['target'])/'dummy.box').read_bytes()))
    actual=payload['environment'];assert 'UNAPPROVED_DUMMY' not in actual and 'LD_PRELOAD' not in actual
    if role=='ed':
        assert all(actual[k]==v for k,v in m['ed_backend']['env'].items())
        expected=api.ed_backend(m,f['src'])[1];assert events[1]['ed_backend']==expected
    else:
        assert not any(k.startswith(('ED_','JULIA_')) for k in actual) and 'ed_backend' not in events[1]
    return dict(returncode=0,receipt_events=3,environment_verified=True,backend_verified=(role=='ed'))

def main():
    if os.name!='posix':raise RuntimeError('Linux synthetic test required')
    root=Path(tempfile.mkdtemp(prefix='supervisor-backend-synthetic-'));f=fixture(root/'fixture');checks=[]
    env,evidence=api.ed_backend(f['manifest'],f['src']);assert env==f['backend']['env'] and evidence['files']==len(f['index']['files'])
    checks.append('complete_synthetic_binding_accepts')
    def reject(name,change):
        m=copy.deepcopy(f['manifest']);change(m)
        try:api.ed_backend(m,f['src'])
        except (ValueError,KeyError,FileNotFoundError):checks.append(name)
        else:raise AssertionError(name)
    reject('ed_requires_backend',lambda m:m.pop('ed_backend'))
    reject('mc_rejects_ed_runtime',lambda m:m.__setitem__('role','mc'))
    reject('unknown_backend_schema',lambda m:m['ed_backend'].__setitem__('schema','unknown'))
    reject('extra_backend_field',lambda m:m['ed_backend'].__setitem__('fallback',True))
    reject('extra_environment_forbidden',lambda m:m['ed_backend']['env'].__setitem__('LD_PRELOAD','/synthetic/x'))
    reject('missing_environment_forbidden',lambda m:m['ed_backend']['env'].pop('JULIA_PKG_OFFLINE'))
    reject('offline_required',lambda m:m['ed_backend']['env'].__setitem__('JULIA_PKG_OFFLINE','false'))
    reject('single_thread_required',lambda m:m['ed_backend']['env'].__setitem__('JULIA_NUM_THREADS','2'))
    reject('no_user_load_path',lambda m:m['ed_backend']['env'].__setitem__('JULIA_LOAD_PATH','@:@v#.#:@stdlib'))
    reject('no_automatic_precompile',lambda m:m['ed_backend']['env'].__setitem__('JULIA_PKG_PRECOMPILE_AUTO','1'))
    reject('no_relative_runtime_path',lambda m:m['ed_backend']['env'].__setitem__('ED_PROJECT','relative'))
    reject('command_requires_compiled_modules_no',lambda m:m['ed_backend']['argv'].remove('--compiled-modules=no'))
    reject('contract_asset_exact',lambda m:m['ed_backend']['assets'].__setitem__('CONTRACT.md','a'*64))
    reject('auxiliary_source_excluded',lambda m:m['sources'].__setitem__('reference.py','a'*64))
    reject('runtime_inventory_hash_required',lambda m:m['ed_backend']['runtime_inventory'].__setitem__('sha256','a'*64))
    reject('runtime_file_manifest_hash_required',lambda m:m['ed_backend']['file_manifest'].__setitem__('sha256','a'*64))
    prior=f['julia'].read_bytes();f['julia'].write_bytes(b'changed dummy interpreter')
    reject('changed_runtime_bytes_rejected',lambda m:None);f['julia'].write_bytes(prior)
    extra=f['depot']/'unregistered.jl';extra.write_bytes(b'# inert extra asset')
    reject('extra_runtime_file_rejected',lambda m:None);extra.unlink()
    link=f['depot']/'package/link.jl';link.unlink();link.symlink_to('./module.jl')
    reject('symlink_literal_binding',lambda m:None);link.unlink();link.symlink_to('module.jl')
    original_index=copy.deepcopy(f['index']);f['index']['files'].pop(str(f['project']/'Manifest.toml'));f['bind']()
    reject('project_manifest_must_be_indexed',lambda m:None);f['index'].clear();f['index'].update(original_index);f['bind']()
    try:json.loads('{"a":1,"a":2}',object_pairs_hook=api.unique)
    except ValueError:checks.append('duplicate_metadata_rejected')
    else:raise AssertionError('duplicate metadata accepted')
    for limits in ({},dict(wall_seconds=True,stdout_bytes=1,stderr_bytes=2),
                   dict(wall_seconds=1,stdout_bytes=-1,stderr_bytes=1)):
        try: api.limits_for(dict(process_limits=limits))
        except ValueError: pass
        else: raise AssertionError('bad process limits')
    checks.append('invalid_limits')
    limits=dict(wall_seconds=1,stdout_bytes=64,stderr_bytes=32)
    for name,code in [('stdout_bytes',"import os; os.write(1,b'X'*65536)"),
                      ('stderr_bytes',"import os; os.write(2,b'Z'*65536)"),
                      ('wall_seconds',"import os,time; pid=os.fork(); time.sleep(8) if not pid else None")]:
        r,w=os.pipe()
        os.close(w)
        rc,out,err,reason=api.guarded([sys.executable,'-B','-E','-s','-c',code],root,
                                      dict(PATH=os.defpath),limits,r)
        assert reason==name and len(out)<=64 and len(err)<=32
        if name=='stdout_bytes':assert out==b'X'*64
        if name=='stderr_bytes':assert err==b'Z'*32
        checks.append('guard_'+name)
    observations={'ed':launch(f),'mc':launch(f,'mc'),'invalid':launch(f,invalid=True)}
    observations['overflow']=launch(f,overflow=True)
    checks.append('encrypted_limit_receipt')
    checks.extend(('actual_ed_launcher_env_fd3_receipt','actual_mc_env_unchanged','invalid_backend_stops_before_worker'))
    report=dict(kind='infrastructure_only',synthetic_only=True,julia_executed=False,science_executed=False,
                fixture_root=str(root),checks=checks,observations=observations,supervisor_sha256=sha((HERE/'supervisor.py').read_bytes()))
    path=root/('TEST_REPORT-'+str(time.time_ns())+'.json');path.write_bytes(raw(report))
    print(json.dumps(dict(process='synthetic-supervisor-backend-passed',checks=len(checks),report=str(path))))

if __name__=='__main__':main()
