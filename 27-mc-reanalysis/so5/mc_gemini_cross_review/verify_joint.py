"""Post-review check by Codex. Never write into either analyst's delivered files.
Replay Gemini B's planning order. For both nofs models remove just the false-positive
'fs' match. Retain four original random coordinates for each of the 18 starts.
"""
from pathlib import Path
import os,sys,contextlib,io,functools,copy,json,importlib.util,difflib,csv
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parent
source=root/'inputs'/'A'/'peer'
out=root/'checks'
os.chdir(source)
sys.path.insert(0,str(source))
import parallel as p
import scipy.optimize as opt
import numpy as np
def correct():
    text=(source/'fit.py').read_text(encoding='utf8')
    assert text.count('"fs" in mode')==3
    fixed=text.replace('"fs" in mode','"fs" in mode.split("_")')
    (out/'fit_B_checked.py').write_text(fixed,encoding='utf8')
    d=difflib.unified_diff(text.splitlines(True),fixed.splitlines(True),'B/fit.py','checks/fit_B_checked.py')
    (out/'branch.diff').write_text(''.join(d),encoding='utf8')
def module():
    spec=importlib.util.spec_from_file_location('fixed',out/'fit_B_checked.py')
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
class PreserveStarts:
    def __init__(self,rng):
        self.rng=rng
        self.calls=0
    def uniform(self,*a,**kw):
        val=self.rng.uniform(*a,**kw)
        self.calls+=1
        if self.calls%4==0:self.rng.random() # original omega draw, no longer used
        return val
def task(payload):
    job,ref,strict,window=payload
    idx,s,args,kw,state=job
    mode=args[-2]
    rargs=copy.deepcopy(args)
    orig=p.original[s](*rargs,**kw)
    assert rargs[-1].bit_generator.state==state
    assert abs(orig['chi2']-ref['chi2'])<0.002
    assert orig['k']==ref['k'] and 'omega' in orig['params']
    m=module()
    rng=PreserveStarts(args[-1])
    history=[]
    def record(fun,x,**kwargs):
        sol=opt.least_squares(fun,x,**kwargs)
        history.append(sol)
        return sol
    m.least_squares=record
    got=m.fit_joint_s1_window(*args[:-1],rng,**kw)
    assert rng.calls==72 and rng.rng.bit_generator.state==state and len(history)==18
    assert 'omega' not in got['params'] and got['k']==(11 if mode=='j_boot_nofs' else 16)
    assert got['k']==orig['k']-9
    best=min(history,key=lambda v:v.cost)
    xx=best.x
    u=xx[0]+xx[1]*args[4]+xx[2]*args[4]**2
    if mode=='j_boot_nofs':_,pen=m.riccati_boot_y(u,args[3],m.YS_BOOT,xx[3])
    else:_,pen=m.riccati_cfp_y(u,args[3],1.0,xx[3])
    return dict(job=idx,window=window,model=mode,n=got['n'],old_k=orig['k'],old_chi2=orig['chi2'],old_omega=orig['params']['omega'],strict_chi2=strict['chi2'],correct_k=got['k'],correct_chi2=got['chi2'],dof=got['dof'],red_chi2=got['red_chi2'],p=got['p'],best_converged=bool(best.success),converged_starts=sum(int(y.success) for y in history),max_penalty=float(np.max(np.abs(pen))))
def main():
    out.mkdir(exist_ok=True)
    correct()
    jobs=[]
    for s in p.names:setattr(p.g,s,functools.partial(p.plan,jobs,s))
    with contextlib.redirect_stdout(io.StringIO()):p.g.main()
    original=[]
    for line in (source/'B3.txt').read_text(encoding='utf8').splitlines():
        if not line.startswith('JOINT_S1 '):continue
        win,values=line.split(': ',1)
        v=json.loads(values)
        for family in ['j_boot','j_cfp']:
            original.append((v[family+'_nofs'],v[family+'_fs_strict'],win.replace('JOINT_S1 win=','')))
    selected=[job for job in jobs if job[2][-2] in {'j_boot_nofs','j_cfp_nofs'}]
    assert len(selected)==len(original)==16
    with ProcessPoolExecutor(max_workers=8) as ex:
        results=list(ex.map(task,[(a,*b) for a,b in zip(selected,original)]))
    with (out/'B_joint.csv').open('w',encoding='utf8',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=list(results[0]))
        wr.writeheader()
        wr.writerows(results)
    print('Original outputs reproduced. No-correction fits replayed:',len(results))
    print('Successful selected solutions:',sum(r['best_converged'] for r in results),'max penalty',max(r['max_penalty'] for r in results))
    for r in results:
        if r['window'].endswith('=49'):print(r)
if __name__=='__main__':main()

