"""Re-run the published estimators in an empty project copy without reference spectra or prior estimates."""
import os,sys,time,hashlib,shutil,json,runpy,subprocess
from pathlib import Path
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parent
REPO=BASE.parent
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
def read(p):return json.loads(p.read_text(encoding='utf8'))
jobs={'rotation':'rotation','project':'project','scalar':'scalar','lag_test':'lag_results','moment_fit':'moment_fit','matrix_fit':'matrix_results','stress':'stress','robust':'robust'}
if len(sys.argv)==3 and sys.argv[1]=='--child':
    import platform
    platform.machine()  # Windows may check its version when importing NumPy.
    target=Path(sys.argv[2]).resolve()
    sys.path.insert(0,str(target.parent))
    seen=set()
    def check(event,args):
        if event in ('subprocess.Popen','os.system','socket.connect','socket.getaddrinfo'):
            raise RuntimeError(event)
        if event=='open' and isinstance(args[0],(str,bytes)):
            path=Path(os.fsdecode(args[0])).absolute().resolve()
            if path.is_relative_to(REPO):
                if not path.is_relative_to(target.parents[2]):raise RuntimeError('Outside project copy: '+str(path))
                seen.add(str(path.relative_to(target.parents[2])))
            if path.name.lower() in ('ed.json','all_methods.csv'):raise RuntimeError('reference file access')
    sys.addaudithook(check)
    runpy.run_path(str(target),run_name='__main__')
    write(target.with_suffix('.access.json'),sorted(seen))
    sys.exit(0)

for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
import numpy as np
from concurrent.futures import ThreadPoolExecutor
def paired(path,n):
    # Derive only the values and SE checked by assertions. Do not copy paired.json.
    with np.load(path,allow_pickle=False) as z:
        a=z['id']%3==0
        n0=np.count_nonzero(a)
        n1=len(a)-n0
        ref={}
        for key in ['dJ','tensor_T','dT','phi_perp']:
            x=z[key].sum(1)
            train=x[a].sum(0)
            A=np.concatenate([train[None],train-x[a],np.broadcast_to(train,(n1,*train.shape))])
            b=x[~a].sum(0)
            B=np.concatenate([np.broadcast_to(b,(n0+1,*b.shape)),b-x[~a]])
            h=(A+A.swapaxes(2,3).conj())/2
            # Overall weight and vector length cancel from slopes.
            lam,vs=np.linalg.eig(np.linalg.solve(h[:,2],h[:,6]))
            v=vs[np.arange(len(lam)),:,lam.real.argmax(1)]
            opt=np.einsum('bi,btij,bj->bt',v.conj(),B,v).real
            val={}
            for tag,curve in [('optimized',opt),('baseline',B[:,:,0,0].real)]:
                fit={}
                for label,u in [('original',0),('delayed',5)]:
                    i,j=(6,15) if n==8 else (7,18)
                    pts=np.arange(i+u,j+u+1)
                    H=np.column_stack([np.ones(len(pts)),-.04*pts])
                    fit[label]=np.linalg.lstsq(H,np.log(curve[:,pts].T),rcond=None)[0][1]
                fit['delayed_minus_original']=fit['delayed']-fit['original']
                for label,y in fit.items():
                    e=np.hypot(np.std(y[1:n0+1])*np.sqrt(n0-1),np.std(y[n0+1:])*np.sqrt(n1-1))
                    val.setdefault(label,{})[tag]={'value':float(y[0]),'se':float(e)}
            ref[key]={'ols':val}
    return {'channels':ref}

S='var_scale_20261212'
M=S+'_methods'
P=ROOT/(sys.argv[1] if len(sys.argv)>1 else 'copy')
if P.parent!=ROOT:raise ValueError(P)
D=P/'dqcp_data'/S
W=P/'dqcp_data'/M
P.mkdir(exist_ok=False)
D.mkdir(parents=True);W.mkdir()
frozen=read(BASE/M/'fits.sha256.json')
shadow={'sha256':{}}
for n in [8,12]:
    name=f'new{n}.npz'
    shutil.copyfile(BASE/S/name,D/name)
    shadow['sha256'][name]=digest(D/name)
    assert shadow['sha256'][name]==frozen[S+'/'+name]
    shadow[str(n)]=paired(D/name,n)
write(D/'paired.json',shadow)
for name in jobs:
    f=name+'.py'
    shutil.copyfile(BASE/M/f,W/f)
    assert digest(W/f)==frozen[M+'/'+f]
frontend=P/'dqcp_standalone'/'frontend'
frontend.mkdir(parents=True)
for f in (REPO/'dqcp_standalone'/'frontend').glob('*.py'):shutil.copyfile(f,frontend/f.name)
def execute(name):
    with (P/(name+'.log')).open('w',encoding='utf8') as log:
        r=subprocess.run([sys.executable,'-I','-B','-X','utf8',__file__,'--child',str(W/(name+'.py'))],cwd=W,stdout=log,stderr=log)
    if r.returncode:raise RuntimeError((P/(name+'.log')).read_text(encoding='utf8')[-1000:])
    filename=jobs[name]+'.json'
    sha=digest(W/filename)
    old=frozen[M+'/'+filename]
    print(name,'IDENTICAL' if sha==old else 'DIFFERENT',sha,flush=True)
    return dict(result=filename,replayed=sha,frozen=old,identical=sha==old,access=read(W/(name+'.access.json')))
log={}
with ThreadPoolExecutor(4) as pool:
    running={name:pool.submit(execute,name) for name in ['rotation','matrix_fit','moment_fit','project','scalar','lag_test']}
    log['matrix_fit']=running['matrix_fit'].result()
    running['stress']=pool.submit(execute,'stress')
    for name in ['project','lag_test','moment_fit','scalar','stress']:log[name]=running[name].result()
    log['robust']=execute('robust')
    log['rotation']=running['rotation'].result()
write(ROOT/(P.name+'-replay.json'),dict(python=sys.version,inputs=shadow['sha256'],jobs=log))

