"""Post hoc Codex numerical check. Launch from B. Original B output is never changed.
Collect the exact best seeds from Gemini on both panels, both omega bounds. Restart
both panels at all matching best seeds, clipped to bounds. Same residuals, bounds and
SciPy tolerances. This only diagnoses numerical sensitivity. No target fed to Gemini.
"""
import os,sys,io,json,contextlib,functools
from pathlib import Path
for k in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
sys.path.insert(0,str(Path.cwd()))
import parallel as b
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import scipy.optimize as opt
g=b.g
def rerun(data):
    job,panel,n,initials=data
    idx,fn,args,kw,state=job
    sols=[]
    def solve(fun,x,**options):
        sol=opt.least_squares(fun,x,**options)
        if not sols:
            lo,hi=options['bounds']
            for u in initials:
                sols.append(opt.least_squares(fun,np.clip(u,lo+1.e-7,hi-1.e-7),**options))
        sols.append(sol)
        return min(sols,key=lambda s:s.cost)
    g.least_squares=solve
    out=b.original[fn](*args,**kw)
    assert args[-1].bit_generator.state==state
    best=min(sols,key=lambda s:s.cost)
    assert abs(best.cost*2-out['chi2'])<0.001
    return dict(idx=idx,panel=panel,n_min=n,method=fn,model=args[-2],solution=best.x.tolist(),
                chi2=best.cost*2,npar=len(best.x),p=out['p'],AIC=out['aic'],omega=out['params']['omega'],
                boundary=np.flatnonzero(best.active_mask).tolist(),success=bool(best.success))
def main():
    jobs=[]
    for s in b.names:setattr(g,s,functools.partial(b.plan,jobs,s))
    with contextlib.redirect_stdout(io.StringIO()):g.main()
    ds=g.parse_b2()
    chosen={}
    for idx,fn,args,kw,state in jobs:
        if idx>=295 or args[0].shape[0] not in [5,6] or args[-2] not in [
          'boot_fs_strict','boot_fs_freeom','cfp_fs_8p','cfp_fs_10p','cfp_fs_freeom',
          'ode_fs_boot_strict','ode_fs_boot_freeom','ode_fs_cfp_strict','ode_fs_cfp_freeom']:continue
        n=49 if args[0].shape[0]==5 else 25
        for label,src in [('2a','fig2_a_Q_7/8_3/8'),('S1','figs1_r3_Q_7/8_3/8')]:
            if np.array_equal(args[0],ds[src]['Q'][g.NORBS>=n,-args[0].shape[1]:]):
                chosen[idx]=(jobs[idx],label,n,[])
    assert len(chosen)==36,len(chosen)
    with ProcessPoolExecutor(max_workers=10) as ex:
        one=list(ex.map(rerun,chosen.values()))
        def key(r):
            return r['method'],r['n_min'],('boot' in r['model']),r['npar']
        repeat=[]
        for r in one:
            seeds=[p['solution'] for p in one if key(p)==key(r)]
            j=chosen[r['idx']]
            repeat.append((*j[:3],seeds))
        two=list(ex.map(rerun,repeat))
    report=[]
    for a,c in zip(one,two):
        assert a['idx']==c['idx'] and c['chi2']<=a['chi2']+1e-7
        row={k:v for k,v in c.items() if k!='solution'}
        for k in ['chi2','p','AIC','omega']:row['original_'+k]=a[k]
        row['improvement']=a['chi2']-c['chi2']
        report.append(row)
    t=pd.DataFrame(report)
    t.to_csv('../audit/check_starts.csv',index=False)
    Path('../audit/check_starts.json').write_text(json.dumps(dict(first=one,second=two),indent=1),encoding='utf8')
    print(t[t.improvement>0.01].drop(columns=['method']).to_string(index=False))
if __name__=='__main__':main()

