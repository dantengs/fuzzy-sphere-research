"""Run from MC worktree with python -B. Synthetic algebra and wire tests only."""
import sys, subprocess, hashlib, types, tempfile, copy, json
from pathlib import Path
import numpy as np
from cryptography.fernet import Fernet
from itertools import combinations, product
from unittest.mock import patch
mc='1d42a239fd97bf83a6ee34463c54ca6a985c6402'
ed='28bdeac3158366ff19a42b7023328d6f0b635830'
sha=lambda x: hashlib.sha256(x).hexdigest()
def blob(name,ref=mc):
    return subprocess.check_output(['git','show',ref+':experiments/ising_af_gk'+('_reference_n3' if ref==ed else '')+'/'+name])
assert sha(blob('CONTRACT_N3.md'))=='a8f0799fbd39c81659a2264d6815a16e54c1811c8d173f6370d375d562d1c305'
assert blob('CONTRACT_N3.md')==blob('CONTRACT_N3.md',ed)==blob('CONTRACT_N3.md','7eef6bd95e38cc303be275ee580626f7cc21a065')
manifest=blob('SHA256SUMS',ed)
print('ED manifest',sha(manifest))
for line in manifest.decode().splitlines():
    digest,name=line.split()
    assert sha(blob(name,ed))==digest,name
for name in 'model estimator spectrum transport evidence audit sector_contract sealed'.split():
    module=sys.modules[name]=types.ModuleType(name)
    src=blob(name+'.py',ed if name in ('sector_contract','sealed') else mc)
    print(name,sha(src))
    exec(compile(src,name+'.py','exec'),vars(module))
import estimator, spectrum as sp, evidence as ev, audit as au, sector_contract as sc, sealed
from transport import encode,decode
assert list(sealed.STAGES)==au.STAGES
rng=np.random.default_rng(7741)
z=lambda *shape:rng.normal(size=shape)+1j*rng.normal(size=shape)
states=list(combinations(range(6),3))
def remove(state,modes):
    s=list(state); sign=1
    for k in modes:
        if k not in s:return (),0
        i=s.index(k); sign*=(-1)**i; s.pop(i)
    return tuple(s),sign
def wedge(d):
    return np.array([np.linalg.det(d[list(s)]) for s in states])
t=z(6,6); u=z(9,9)
def contract(a,b,tensor):
    return sum(tensor[i,j]*l*r for i,(s,l) in enumerate(a) for j,(v,r) in enumerate(b) if s==v)
def removals(s):
    return ([remove(s,[i]) for i in range(6)],[remove(s,[2*i,2*j+1]) for i,j in product(range(3),repeat=2)])
rr=list(map(removals,states))
ops=np.array([np.eye(20),[[contract(a,c,t)+contract(b,d,u) for c,d in rr] for a,b in rr]])
l=z(2,8,6,3); r=z(2,8,6,3)
for i in range(4):
    l[:,i]=np.eye(6)[:,:3]; r[:,i]=np.eye(6)[:,3-i:6-i]
r[:,4,:,1]=r[:,4,:,0]
q=np.linalg.qr(rng.normal(size=(8,8)))[0]
got=estimator.measure(l,r,t,u,q)
for n in range(2):
    a,b=[np.stack(list(map(wedge,x[n])),axis=1)@q for x in (l,r)]
    np.testing.assert_allclose(got[n],a.conj().T@ops@b,rtol=1e-11,atol=1e-10)
print('exterior rank 0-3, dependent and dense OK')
L=list(sc.WIDTH); slices=[slice(i,j) for i,j in zip([0,2,3,4,6,7],[2,3,4,6,7,8])]
def split(x):return {k:x[s].tolist() for k,s in zip(L,slices)}
a=np.sort(rng.uniform(3,8,8))
assert min(np.diff(a))>.001
full=split(a)
finite=[]
for beta in [.02,.04]:
    g=np.exp(-beta*a)
    finite.append(dict(beta=beta,G=np.diag(g).tolist(),K=np.diag(a*g).tolist(),metric=split(g),roots=copy.deepcopy(full)))
    for v in finite[-1]['metric'].values():v.sort()
mat=dict(H0=np.diag(a).tolist(),projected=copy.deepcopy(full),finite=finite)
diag=dict(dimension=20,multiplicities=dict(zip(L,[2,3,5,2,3,5])),residuals=dict.fromkeys(sc.RESIDUALS,0.),failures=[])
payload=dict(spectra=full,matrices=mat,diagnostics=diag)
assert not sc.validate(payload)
ev.check_ed(full,mat,diag)
def rejects(fn,*args):
    try:fn(*args)
    except ValueError:return
    raise AssertionError('accepted')
for obj in [b'{"a":1,"a":2}',b'[NaN]',b'[1e400]']:rejects(decode,obj)
for value in (True,2.,'2',1):
    d=copy.deepcopy(diag);d['multiplicities'][L[0]]=value
    rejects(ev.check_ed,full,mat,d)
for idx in range(3):
    x,y=copy.deepcopy((full,mat))
    x[L[1]][0]+=7e-11
    ([y['projected']]+[f['roots'] for f in y['finite']])[idx][L[1]][0]-=7e-11
    rejects(ev.check_ed,x,y,diag)
for i in range(8):
    for j in range(8):
        for key in ('G','K'):
            y=copy.deepcopy(mat);y['finite'][1][key][i][j]+=.01
            rejects(ev.check_ed,full,y,diag)
print('wire rejection and all 128 coordinates OK')
bad=copy.deepcopy(mat)
f=bad['finite'][0]
f['G'][2][2]+=8e-11; f['metric'][L[1]][0]+=8e-11
f['K'][2][2]=float(a[2])*f['G'][2][2]
assert abs(f['K'][2][2]-finite[0]['K'][2][2])>1e-10
ev.check_ed(full,bad,diag)
print('GAP K beyond direct H0 tolerance accepted')
stages=au.STAGES
done=dict(spectra=dict(spectra=full,dimension=20,multiplicities=diag['multiplicities']),unsplit={},H0=mat['H0'],projected=mat['projected'],diagnostics=diag)
for i,f in enumerate(finite):
    done[f'finite_{i}']=f
    done[f'finite_{i}_matrices']={k:f[k] for k in ('beta','G','K')}
for i,k in enumerate(stages):
    sealed_names=[s[5:] for s in stages[:i] if s.startswith('seal_')]
    fail=dict(eligible=False,failed=k,unattempted=stages[i+1:],sealed=sealed_names,completed={s:done[s] for s in stages[5:min(i,14)]},partial={})
    if k=='finite_0':fail['partial'][k]=dict(metric={L[0]:finite[0]['metric'][L[0]]},roots={L[0]:full[L[0]]})
    report=dict(ed_coverage=dict(failed=dict(failure=fail)))
    au.ingest_ed(report,{s:payload[s] for s in sealed_names})
    assert not report['ed_conflicts']
    rejects(au.decide,report)
    if k=='finite_0':
        assert 'roots' not in report['matrices']['finite'][0]
        print('GAP partial sector ignored')
print(len(stages),'failure envelopes vetoed')

from tempfile import TemporaryDirectory
with TemporaryDirectory(dir=Path(__file__).resolve().parent) as tmp:
    keys=[Fernet(Fernet.generate_key()) for _ in range(3)]
    att=dict.fromkeys('reviewed attempts_reconciled authorized locks_verified independent origins_verified scheduler_success'.split(),True)
    for role in ('mc','ed'):
        path=Path(tmp)/role;path.mkdir()
        att[role]=dict(folder=str(path),files={},manifest=sha(role.encode()),origins=['synthetic'])
    def put(role,name,obj):
        lock=att[role];b=keys[int(role=='ed')].encrypt(encode(obj))
        name+='.box'
        (Path(lock['folder'])/name).write_bytes(b)
        lock['files'][name]=sha(b)
    for k,v in payload.items():put('ed',k,v)
    run=att['mc']['manifest']
    put('mc','environment',dict(run=run,origins=['synthetic']))
    put('mc','complete',dict(run=run))
    def audit():return au.assess(*keys[:2],att)
    for i in range(4):
        f=finite[i//2]
        base=np.array([f['G'],f['K']])
        noise=rng.normal(size=(8,32,2,8,8))*.0003
        data=base+np.concatenate([noise,-noise],axis=1)
        mass=abs(data[:,:,0].diagonal(axis1=-2,axis2=-1))+.001
        pred=sp.analyze(data.astype(complex),mass,run,i)
        x=((data+data.swapaxes(-1,-2))/2).reshape(512,128)
        x-=x.mean(0)
        np.testing.assert_allclose(pred['matrix_cov'],x.T@x/(511*512),atol=1e-18)
        from scipy.linalg import eigvalsh
        m=(data+data.swapaxes(-1,-2)).reshape(512,2,8,8)/2
        rows=np.array([np.concatenate([eigvalsh(k[s,s],g[s,s]) for s in slices]) for g,k in (m.sum(0)-m)/511])
        y=rows-rows.mean(0)
        np.testing.assert_allclose(pred['cov'],511/512*y.T@y,atol=1e-16)
        np.testing.assert_allclose(pred['sectors'][L[0]]['bias'],511*(rows.mean(0)-a)[:2],atol=1e-10)
        for j,b in product(range(8),range(64)):
            put('mc',f'block-{i}-{j}-{b}',dict(identity=sp.identity(run,i),chain=j,block=b,real=data[j,b],imag=np.zeros_like(base),mass=mass[j,b]))
        put('mc',f'prediction-{i}',pred)
    def portable(folder,name,box,value):
        (Path(folder)/(name+'.box')).write_bytes(box.encrypt(encode(value)))
    out=Path(tmp)/'out'
    with patch.object(au,'save',portable):au.audit_once(out,*keys,att)
    positive=decode(keys[2].decrypt((out/'audit.box').read_bytes()))
    assert positive['status']=='passed',positive.get('error')
    assert len(positive['rows'])==8 and len(positive['matrix_checks'])==8
    print('2048 encrypted blocks, replay, independent covariance, positive audit OK')
    put('ed','matrices',bad)
    assert audit()['status']=='passed'
    print('GAP encrypted coupled G,K contradiction passes')
    put('ed','matrices',mat)
    pred['axes'].reverse()
    put('mc','prediction-3',pred)
    result=audit()
    assert result['status']=='inconclusive' and result['mc_coverage']['grids'][3]['source']=='recovered'
    print('axis permutation veto OK')
    for k in ['phase','matrix','tie','step','precision','basis']:
        rep=copy.deepcopy(positive)
        p=rep['predictions'][0]
        if k=='phase':p['phase'][0]=.19
        if k=='matrix':p['mean'][0][3][7]+=.1
        if k=='tie':p['sectors'][L[0]]['unresolved']=[True]
        if k=='step':p['sectors'][L[1]]['energies'][0]+=.1
        if k=='precision':p['sectors'][L[1]]['se'][0]=0
        if k=='basis':
            for w in p['mean']:w[1],w[2]=w[2],w[1]
        au.describe(rep)
        if k=='tie':rejects(au.decide,rep)
        else:
            au.decide(rep)
            assert rep['status']=='failed'
    print('phase, matrix, tie, step, precision, basis veto OK')
    for kind in ('central','delete','stream','exception'):
        raw=data.copy()
        if kind=='central':raw[:,:,0,2,2]=0
        if kind=='delete':raw[:,:,0,2,2]=0;raw[0,0,0,2,2]=512
        if kind=='stream':raw[0,:,0,2,2]=0
        solve=sp.solve
        def injected(v):
            if kind=='exception' and v.shape==(2,2,2):raise np.linalg.LinAlgError()
            return solve(v)
        with patch.object(sp,'solve',injected):p=sp.analyze(raw,mass,run,0)
        s=p['sectors'][L[int(kind!='exception')]]
        assert s['unstable']
        if kind=='exception':
            assert not s['replicates']
            print('GAP central exception skips replicates')
        else:assert len(s['replicates'])==520
    print('rank loss veto OK')

for obj in (mat['projected'],finite[0]['roots'],finite[1]['roots']):
    old=obj[L[1]]
    obj[L[1]]=[]
    rejects(ev.check_ed,full,mat,diag)
    obj[L[1]]=old
print('count veto OK')
assert sp.solve((np.diag([1e-9,1.]),np.eye(2)))['missing']==1
assert sp.solve((np.array([[1e-12]]),np.eye(1)))['missing']==1
print('strict rank thresholds OK')
# Three pairwise near-agreements need not imply direct H0 agreement.
y=copy.deepcopy(mat);x=copy.deepcopy(full)
x[L[1]][0]+=7e-11
f=y['finite'][0]
f['K'][2][2]+=7e-11*f['G'][2][2]
f['roots'][L[1]][0]+=1.4e-10
ev.check_ed(x,y,diag)
print('GAP supplied finite root outside direct H0 tolerance accepted')
# Fail only the first solve. All independent replicates remain computable.
first=[True]
def once(m):
    if first.pop() if first else False:raise np.linalg.LinAlgError()
    return solve(m)
with patch.object(sp,'solve',once):p=sp.analyze(data,mass,run,0)
assert not p['sectors'][L[0]]['replicates']
print('GAP single central failure skips 520 independent solves')
# Exercise actual worker control flow without loading ED physics or using real descriptors.
from unittest.mock import Mock
import builtins
original=builtins.__import__
for fail_at in stages+[None]:
    events={};errors=[]
    def trip(stage,value=None):
        if stage==fail_at:raise RuntimeError('synthetic')
        return value
    def calculation(callback):
        for k in sealed.SECTIONS:
            if k=='projected':callback(k,{L[0]:full[L[0]]},partial=True)
            trip(k)
            callback(k,done[k])
        trip('assemble')
        return payload
    fake=types.SimpleNamespace(np=np,_calculate=calculation)
    def imports(name,*args,**kwargs):
        if name=='reference':return trip('reference_import',fake)
        if name=='cryptography.fernet':
            trip('crypto_import')
            return types.SimpleNamespace(Fernet=lambda _:trip('key_init',object()))
        return original(name,*args,**kwargs)
    def seal(directory,cipher,name,obj):
        trip('seal_'+name)
        events[name]=decode(encode(obj))
    with patch.object(sealed,'_read_key',lambda:trip('key_read',b'dummy')),patch.object(sealed,'_destination',lambda:trip('destination','dummy')),patch.object(sealed,'_seal',seal),patch.object(sealed,'_diagnose',lambda fd,k,e:errors.append(k)),patch.object(builtins,'__import__',imports):
        code=sealed._worker(-1)
    if fail_at is None:
        assert code==0 and events==payload
    else:
        expected=fail_at
        assert code==1 and errors==[expected],(fail_at,errors)
        if stages.index(fail_at)>=4:
            env=events.pop('failure')
            rec=dict(ed_coverage=dict(failed=dict(failure=env)))
            au.ingest_ed(rec,events)
            assert not rec['ed_conflicts'],rec['ed_conflicts']
            if fail_at=='projected':assert env['partial']['projected']
        else:assert not events
print('worker 18 fault points and success OK')

