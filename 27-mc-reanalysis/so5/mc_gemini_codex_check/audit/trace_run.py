"""Second execution of an unchanged Gemini revision. Record every solver call."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import io,runpy,sys,json,contextlib,hashlib
import numpy as np
import scipy.optimize
root=Path(__file__).resolve().parents[1]
out=root/'audit'
def run(a,rel='refit/fit_v3.py'):
    folder=root/a
    os.chdir(folder)
    sys.path.insert(0,str(folder))
    sys.path.insert(0,str(folder/'refit'))
    old=scipy.optimize.least_squares
    calls=[]
    def observed(fun,x0,*args,**kwargs):
        x0=np.array(x0).copy()
        sol=old(fun,x0,*args,**kwargs)
        frame=sys._getframe(1)
        calls.append(dict(func=frame.f_code.co_name,line=frame.f_lineno,x0=x0.tolist(),x=sol.x.tolist(),status=int(sol.status),
                  nfev=sol.nfev,optimality=float(sol.optimality),cost2=2*float(sol.cost),active=sol.active_mask.tolist()))
        return sol
    scipy.optimize.least_squares=observed
    log=io.StringIO()
    script=folder/rel
    sys.argv=[str(script)]
    try:
        with contextlib.redirect_stdout(log):runpy.run_path(str(script),run_name='__main__')
    finally:
        scipy.optimize.least_squares=old
        (out/f'{a}_trace.json').write_text(json.dumps(calls,ensure_ascii=False,indent=1,default=float),encoding='utf8')
        (out/f'{a}_replay.log').write_text(log.getvalue(),encoding='utf8')
    print(a,'attempts',len(calls),'budget hits',sum(s['status']==0 for s in calls),'script',hashlib.sha256(script.read_bytes()).hexdigest())
if __name__=='__main__':run(*sys.argv[1:])

