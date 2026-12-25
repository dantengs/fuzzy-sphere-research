"""Run from v2 MC checkout with python -B. No worker, custody or audit entry point."""
import sys,types,subprocess,hashlib,copy
from unittest.mock import patch
import numpy as np
m="392708389f66d4f1803faee8b9750f1491b70ed2"
e="aab9fc9d17fa743fa10d328251aacb8aa9907bd3"
def read(name,ed=False):
    path="experiments/ising_af_gk"+("_reference" if ed else "")+"/"+name
    return subprocess.check_output(["git","show",(e if ed else m)+":"+path])
contract=read("CONTRACT.md")
assert contract==read("REFERENCE.md")
digest=hashlib.sha256(contract).hexdigest()
print("contract",digest,"matches ED literal",digest.encode() in read("reference.py",True))
for name in ("model","spectrum","transport","evidence","audit","sealed"):
    mod=sys.modules[name]=types.ModuleType(name)
    exec(compile(read(name+".py",name=="sealed"),name+".py","exec"),vars(mod))
import evidence as ev,spectrum as sp,audit as au,sealed
assert au.STAGES==list(sealed.STAGES)
rng=np.random.default_rng(812455)
a=np.arange(4.)+4+rng.random(4)*.2
def split(x):return {"L0+":sorted(x[:2].tolist()),"L0-":x[2:3].tolist(),"L1-":x[3:].tolist()}
ref=split(a)
mat=dict(H0=np.diag(a).tolist(),projected=split(a),finite=[])
for beta in (.02,.04):
    g=np.exp(-beta*a)
    mat["finite"].append(dict(beta=beta,G=np.diag(g).tolist(),K=np.diag(a*g).tolist(),metric=split(g),roots=split(a)))
diag=dict(dimension=6,multiplicities={"L0+":2,"L0-":1,"L1+":0,"L1-":3},failures=[],
          residuals=dict.fromkeys("hermiticity commutators orthonormality projection completeness eigenpairs imaginary exponential spectral".split(),0.))
ev.check_ed(ref,mat,diag)
def reject(*args):
    try:ev.check_ed(*args)
    except ValueError:return
    raise AssertionError
L="L0-"
for j in (0,1):
    y=copy.deepcopy(mat)
    f=y['finite'][j]
    f['G'][2][2]+=8e-11
    f['metric'][L][0]+=8e-11
    f['K'][2][2]=float(a[2])*f['G'][2][2]
    err=abs(f['K'][2][2]-mat['finite'][j]['K'][2][2])
    assert err>1e-10
    ev.check_ed(ref,y,diag)
    d=copy.deepcopy(diag);d['residuals']['exponential']=err
    reject(ref,y,d)
    f['G'][2][2]=mat['finite'][j]['G'][2][2];f['metric']=mat['finite'][j]['metric']
    reject(ref,y,diag)
    x,y=copy.deepcopy((ref,mat));f=y['finite'][j]
    x[L][0]+=7e-11
    f['K'][2][2]+=7e-11*f['G'][2][2]
    f['roots'][L][0]+=1.4e-10
    ev.check_ed(x,y,diag)
    reject(ref,y,diag)
    y=copy.deepcopy(mat);y['projected'][L][0]-=7e-11
    reject(x,y,diag)
    y=copy.deepcopy(mat);y['finite'][j]['roots'][L][0]-=7e-11
    reject(x,y,diag)
print("both times: indirect K and root cases accepted, isolated K, reported excess and direct full disagreements rejected")
raw=np.broadcast_to(np.array([np.eye(4),np.diag(a)]),(8,64,2,4,4)).copy()
raw[:,:,1]+=rng.normal(size=(8,64,4,4))*.001
mass=np.ones((8,64,4))
def analyze():return sp.analyze(raw,mass,"dummy",0)
base=analyze()
solver=sp.solve
def fault(v):
    if fault.first:
        fault.first=False
        raise np.linalg.LinAlgError
    return solver(v)
fault.first=True
with patch.object(sp,'solve',fault):res=analyze()
assert len(base['sectors']['L0+']['replicates'])==520
assert res['sectors']['L0+']['replicates']=={} and len(res['axes'])==2
raw[:,:,0,0,0]=0
lost=analyze()['sectors']['L0+']
assert lost['missing']==1 and len(lost['replicates'])==520 and lost['unstable']
print("central exception skips 520, rank loss retains 520, neither supports full axes")
st=au.STAGES
f=mat['finite'][0]
done=dict(spectra=dict(spectra=ref,dimension=6,multiplicities=diag['multiplicities']),unsplit={},H0=mat['H0'],projected=mat['projected'],finite_0_matrices={k:f[k] for k in ('beta','G','K')})
env=dict(eligible=False,failed='finite_0',completed=done,sealed=[],unattempted=st[st.index('finite_0')+1:])
rep=dict(ed_coverage=dict(failed=dict(failure=env)),predictions=[base]*4,mc_coverage=dict(grids=[dict(source='recovered') for _ in range(4)]))
au.ingest_ed(rep,{})
assert not rep['ed_conflicts'] and rep['matrices']['finite']==[done['finite_0_matrices']]
au.describe(rep)
assert all('delta' in c for c in rep['matrix_checks'][:4])
assert all('se' not in c for c in rep['matrix_checks'][4:])
assert all('matrix-only' in r['grids'][0]['target_reasons']['finite'] for r in rep['rows'])
assert not ev.intact(rep['ed_coverage'])
print("completed matrix checkpoint retained, no fabricated roots, missing beta lacks SE display, failure veto")
