"""Synthetic only. Run from v3 MC worktree, python -B. No science entry points."""
from pathlib import Path
import types,sys,subprocess,hashlib,io,copy,tempfile,ast
from unittest.mock import patch
from cryptography.fernet import Fernet
import numpy as np
m='fa231542e3ffe3f41847def7455c721e24f9fd2c'
e='b010d9e91d4794c6272437c3eeca3e8e23fce5e7'
sha=lambda b:hashlib.sha256(b).hexdigest()
def blob(n,ed=False):
    return subprocess.check_output(['git','show',(e if ed else m)+':experiments/ising_af_gk'+('_reference' if ed else '')+'/'+n])
manifest=blob('SHA256SUMS',True)
assert sha(manifest)=='a4d3ed6a618f0923a3732752488e0bce51f732aa1665b3d296be7dbedc593889'
dig={n:h for h,n in (line.split() for line in manifest.decode().splitlines())}
for n in 'CONTRACT.md formal.jl formal.py sector_contract.py sealed.py MAPPING.md ED_RUNTIME_INTERFACE.md'.split():
    assert sha(blob(n,True))==dig[n]
assert blob('CONTRACT.md')==blob('CONTRACT.md',True)
for n in 'model spectrum transport evidence audit sector_contract formal sealed'.split():
    mod=sys.modules[n]=types.ModuleType(n)
    mod.__file__=__file__
    exec(compile(blob(n+'.py',n in ('formal','sector_contract','sealed')),n+'.py','exec'),vars(mod))
import spectrum as sp,audit as au,evidence as ev,formal,sealed
from transport import encode,decode
assert au.STAGES==list(sealed.STAGES)
env=next(x.value for x in ast.walk(ast.parse(blob('supervisor.py'))) if isinstance(x,ast.Assign) and getattr(x.targets[0],'id','')=='env')
required=set('ED_JULIA ED_PROJECT JULIA_DEPOT_PATH JULIA_LOAD_PATH JULIA_PKG_OFFLINE JULIA_NUM_THREADS'.split())
assert required.isdisjoint(k.arg for k in env.keywords)
print('pins OK. GAP supervisor drops six required variables')
rng=np.random.default_rng(99810453)
a=np.arange(4.)+4+rng.random(4)*.2
def split(x):return {'L0+':sorted(x[:2].tolist()),'L0-':x[2:3].tolist(),'L1-':x[3:].tolist()}
ref=split(a)
mat=dict(H0=np.diag(a).tolist(),projected=split(a),finite=[])
for t in (.02,.04):
    g=np.exp(-t*a)
    mat['finite'].append(dict(beta=t,G=np.diag(g).tolist(),K=np.diag(a*g).tolist(),metric=split(g),roots=split(a)))
diag=dict(dimension=6,multiplicities={'L0+':2,'L0-':1,'L1+':0,'L1-':3},failures=[],residuals=dict.fromkeys(formal.RESIDUALS,0.))
ev.check_ed(ref,mat,diag)
def reject(fn,*args):
    try:fn(*args)
    except (ValueError,RuntimeError):return
    raise AssertionError
L='L0-'
for j in (0,1):
    y=copy.deepcopy(mat);f=y['finite'][j]
    f['G'][2][2]+=8e-11;f['metric'][L][0]+=8e-11
    f['K'][2][2]=float(a[2])*f['G'][2][2]
    log=ev.inspect_ed(ref,y,diag)
    assert log[f'finite-{j}.K.absolute']=='failed' and log[f'finite-{j}.K.cross']=='passed'
    bad=copy.deepcopy(y)
    f['metric'][L][0]+=6e-11
    assert ev.inspect_ed(ref,y,diag)[f'finite-{j}.{L}.metric-G*']=='failed'
    x,y=copy.deepcopy((ref,mat));f=y['finite'][j]
    x[L][0]+=7e-11;f['K'][2][2]+=7e-11*f['G'][2][2];f['roots'][L][0]+=1.4e-10
    assert ev.inspect_ed(x,y,diag)[f'finite-{j}.{L}.roots-H0']=='failed'
    for key in ('G','K'):
        y=copy.deepcopy(mat);y['finite'][j][key][0][2]+=8e-11
        log=ev.inspect_ed(ref,y,diag)
        assert log[f'finite-{j}.{key}.hermitian']=='failed' and log[f'finite-{j}.{L}.pencil'].startswith('unattempted')
    for target in ('projected','finite'):
        y=copy.deepcopy(mat)
        (y['projected'] if target=='projected' else y['finite'][j]['roots'])[L][0]-=7e-11
        reject(ev.check_ed,x,y,diag)
for v in (False,0.,1):
    d=copy.deepcopy(diag);d['multiplicities']['L1+']=v
    reject(ev.check_ed,ref,mat,d)
print('absolute, metric, roots, pairwise, finite symmetry, empty-count vetoes OK')
y=copy.deepcopy(mat);y['H0'][2][0]=1.2e-10;y['H0'][0][2]=7e-11
for f in y['finite']:
    h=np.array(y['H0']);h[0,2]=h[2,0]
    w,u=np.linalg.eigh(h);g=(u*np.exp(-f['beta']*w))@u.T
    f.update(G=g.tolist(),K=(h@g).tolist())
ev.check_ed(ref,y,diag)
print('GAP lower H0 off-sector element over tolerance accepted')
done=dict(spectra=dict(spectra=ref,dimension=6,multiplicities=diag['multiplicities']),unsplit=dict(residuals=diag['residuals'],failures=[]),H0=mat['H0'],projected=mat['projected'],diagnostics=diag)
for i,f in enumerate(mat['finite']):
    done[f'finite_{i}']=f
    done[f'finite_{i}_matrices']={k:f[k] for k in ('beta','G','K')}
frames=[dict(stage=k,data=done[k],residuals=diag['residuals'],failures=[]) for k in sealed.SECTIONS]
def receive(data,code=0,tail=b''):
    p=types.SimpleNamespace(stdout=io.BytesIO(formal.READY+b''.join(encode(x)+b'\n' for x in data)+tail),wait=lambda:code)
    return formal.receive(p,lambda *args:None,sealed.SECTIONS)
payload=receive(frames)
for i in range(9):reject(receive,frames[:i])
reject(receive,frames,1);reject(receive,frames,0,b'x')
wrong=copy.deepcopy(frames);wrong[5]['data']['G']=np.eye(4).tolist()
reject(receive,wrong)
wrong=copy.deepcopy(frames);wrong[0]['failures']=['early'];wrong[0]['residuals']=dict(diag['residuals'],projection=1.)
assert receive(wrong)==payload
print('framing/truncation/exit vetoes OK. GAP earlier failure and excess can disappear')
with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as tmp:
    keys=[Fernet(Fernet.generate_key()) for _ in range(3)]
    att=dict.fromkeys('reviewed attempts_reconciled authorized locks_verified independent origins_verified scheduler_success'.split(),True)
    for role in ('mc','ed'):
        path=Path(tmp)/role;path.mkdir()
        att[role]=dict(folder=str(path),files={},manifest=sha(role.encode()),origins=['dummy'])
    def put(role,name,obj):
        lock=att[role];data=keys[int(role=='ed')].encrypt(encode(obj));name+='.box'
        (Path(lock['folder'])/name).write_bytes(data)
        lock['files'][name]=sha(data)
    run=att['mc']['manifest']
    put('mc','environment',dict(run=run,origins=['dummy']));put('mc','complete',dict(run=run))
    for i in range(4):
        f=mat['finite'][i//2]
        z=rng.normal(size=(8,32,2,4,4))*.0004
        data=np.array([f['G'],f['K']])+np.concatenate([z,-z],axis=1)
        mass=data[:,:,0].diagonal(axis1=-1,axis2=-2)+.01
        pred=sp.analyze(data.astype(complex),mass,run,i)
        for j in range(8):
            for b in range(64):
                put('mc',f'block-{i}-{j}-{b}',dict(identity=pred['identity'],chain=j,block=b,real=data[j,b],imag=np.zeros((2,4,4)),mass=mass[j,b]))
        put('mc',f'prediction-{i}',pred)
    for k,v in payload.items():put('ed',k,v)
    att.update(frozen_ed_bundle_sha256='a'*64,registered_execution_sha256='b'*64)
    proof=att['formal_ed']=dict(package='FuzzifiED.jl',version='2.0.1',verified=True,mapping_reviewed=True,manifest=att['ed']['manifest'],contract_sha256=au.CONTRACT_SHA256,bundle_sha256='a'*64,execution_sha256='b'*64)
    def synthetic():
        proof['inventory_sha256']=sha(encode(att['ed']['files']))
        return decode(keys[2].decrypt(keys[2].encrypt(encode(au.assess(*keys[:2],att)))))
    rep=synthetic()
    assert rep['status']=='passed',rep.get('error')
    assert len(rep['rows'])==4 and len(rep['matrix_checks'])==8
    for c in rep['grid_checks']:
        assert len(c['root_correlation']['values'])==4 and len(c['matrix_correlation']['values'])==32
    proof['verified']=False
    assert synthetic()['gates']['formal_ed']=='failed'
    proof['verified']=True
    put('ed','matrices',bad)
    assert synthetic()['status']=='inconclusive'
    put('ed','matrices',y)
    assert synthetic()['status']=='passed'
    print('2048 encrypted blocks and frame-to-report positive, provenance and K veto OK. H0 gap reaches passed')
    att['ed']=dict(att['ed'],folder=str(Path(tmp)/'interrupted'),files={})
    Path(att['ed']['folder']).mkdir()
    stop=au.STAGES.index('finite_0')
    env=dict(eligible=False,failed='finite_0',unattempted=au.STAGES[stop+1:],sealed=[],completed={k:done[k] for k in au.STAGES[5:stop]},partial={'finite_0':mat['finite'][0]})
    put('ed','failure',env)
    rep=synthetic()
    assert rep['status']=='inconclusive' and not rep['ed_conflicts']
    assert 'roots' not in rep['matrices']['finite'][0] and all('se' in c for c in rep['matrix_checks'])
    del env['completed']['H0'];put('ed','failure',env)
    assert 'matrices' not in synthetic()
    print('encrypted failure, matrix-only, missing target SE and prefix veto OK')
for idx in (0,1,2):
    calls=[];solver=sp.solve
    def inject(x):
        calls.append(None)
        if len(calls)==idx+1:raise np.linalg.LinAlgError()
        return solver(x)
    with patch.object(sp,'solve',inject):p=sp.analyze(data,mass,run,0)
    s=p['sectors']['L0+']
    assert len(calls)==1563 and len(s['replicates'])==520 and s['unstable']
    assert set(s['descriptive'])==[{'se','chain_se'},{'se','bias'},{'chain_se'}][idx]
print('central/stream/deletion fault isolation OK')
