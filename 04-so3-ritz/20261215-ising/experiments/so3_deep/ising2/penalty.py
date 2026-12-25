"""A second reference check using the full M=0 matrix and a symmetry penalty."""
import json
from pathlib import Path
import subprocess
import sys
import traceback

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("isolated verification required")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from proof import ROOT,HERE,REMOTE,PREFIX,digest,offline,slurm_reader,d,git

PROBE=r"""
os.environ['OPENBLAS_CORETYPE']='Haswell'
for name in ('OMP','MKL','OPENBLAS','BLIS','NUMEXPR'):
    os.environ[name+'_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigvalsh


def matrices(label):
    rec=primary['jobs'][label]
    parent=Path(primary['directory'])/'scratch/so3_blind'/label
    raw=engine.payload(parent,rec['receipt'],rec['freeze'])
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        b=z.read('data/result.json')
        assert sha(b)==pins[label]['sha256']
        c=z.read('data/raw.npz')
        assert sha(c)==json.loads(b)['measurements']
    return np.load(io.BytesIO(c),allow_pickle=False)


def confirm(n,sample,ref):
    p=''
    h=sample[p+'H']
    words=list(map(int,sample[p+'keys']))
    assert np.array_equal(words,ref[p+'keys']) and len(set(words))==len(words)
    d=len(words)
    idx={x:i for i,x in enumerate(words)}
    eye=np.eye(d)
    xflip=np.zeros((d,d))
    up={}
    for j,w in enumerate(words):
        other=0
        sign=1
        for i in range(n):
            a=(w>>(2*i))&3
            other|=((0,2,1,3)[a]<<(2*i))
            if a==3:
                sign=-sign
        xflip[idx[other],j]=sign
        for b in range(2*n-2):
            if (w>>b)&1 and not ((w>>(b+2))&1):
                f=w^(5<<b)
                # Only bit b+1 can change the fermion sign.
                k=b//2+1
                up.setdefault(f,np.zeros(d))[j]=(-1)**((w>>(b+1))&1)*np.sqrt(k*(n-k))
    a=np.array(list(up.values()))
    angular=a.T@a
    for u,key in ((xflip,'X'),(angular,'L2'),(h,'H')):
        assert np.isfinite(u).all() and np.max(abs(u-ref[p+key]))<=2.e-10
    scale=1+2*np.linalg.norm(h,ord=np.inf)
    def target(parity,ell,take):
        step={0:2,2:4}[ell]
        z=(angular-ell*(ell+1)*eye)/step
        penalty=z@z+(eye-parity*xflip)/2
        # Non-target eigenstates incur at least scale. All original
        # energy differences are smaller by the infinity norm bound.
        u=h+scale*penalty
        return eigvalsh(u,lower=False,driver='evr',subset_by_index=(0,take-1))
    lo,ex=target(1,0,2)
    sig,=target(-1,0,1)
    stress,=target(1,2,1)
    assert np.allclose([lo,sig,ex,stress],ref[p+'energy'],atol=2.e-9,rtol=2.e-9)


for n in (4,5,6,7,8):
    with matrices('ibs'+str(n)) as trial,matrices('ibr'+str(n)) as ed:
        confirm(n,trial,ed)
print('PASS',os.environ['SLURM_JOB_ID'])
"""


def run():
    tag="ib_check1"
    path=HERE/"proofs"/(tag+".json")
    proof=json.loads(path.read_bytes())
    assert proof["stage"]==tag and proof["verified"] is True
    primary,fixed=offline("ib1")
    review,other=offline(tag)
    assert proof["sources"]==fixed==other
    for rec in (primary,review):
        key=rec["stage"]
        assert proof["records"][key]==digest((HERE/"records"/(key+".json")).read_bytes())
    pins={}
    for f in (path,Path(__file__).resolve(),HERE/"proof.py"):
        name=f.relative_to(ROOT).as_posix()
        assert f.read_bytes()==git("cat-file","blob","HEAD:"+name)
        pins[name]=digest(f.read_bytes())
    dest=HERE/"proofs/penalty_ib_check1.json"
    assert not dest.exists()
    values={"primary":primary,"review":review,"pins":proof["jobs"]}
    code=("".join(k+"="+repr(v)+"\n" for k,v in values.items())+
          REMOTE.split("raw, evidence = {}, {}")[0]+PROBE).encode()
    res=subprocess.run(["ssh",*d.SSH,d.TARGET,slurm_reader(review["directory"])],
                       input=code,cwd=ROOT,capture_output=True,check=True)
    a,b=res.stdout.decode("ascii").split()
    assert a=="PASS" and b.isdigit()
    d.write(dest,dict(stage=tag,verified=True,sources=pins,reader=b,payload=digest(code)))
    print("PASS reference replay",b,digest(dest.read_bytes()))


if __name__=="__main__":
    try:
        run()
    except BaseException as exc:
        print("BLOCKED",type(exc).__name__,[f.lineno for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
