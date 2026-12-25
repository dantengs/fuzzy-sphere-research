"""Codex: distribute whole Gemini fit calls without changing their sequential random stream.
A planning pass only advances the generator to the end of seed generation. Joint jobs advance the same number of uniform draws. No planning
output is used as a fit. Each worker runs the unmodified function, checking the final RNG.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]='1'
import contextlib,io,json,sys,copy,time,hashlib,functools
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
import fit_v2 as g
import scipy.optimize as opt
names=['fit_local_v2','fit_ode_v2','fit_joint_s1_v2']
original={s:getattr(g,s) for s in names}
stamp=hashlib.sha256(b''.join(Path(f).read_bytes() for f in ['fit_v2.py','B2.txt','parallel_v2.py'])).hexdigest()[:12]
def worker(job):
    idx,s,args,kw,expected=job
    fn=Path('jobs_v2')/f'{stamp}_{idx:03d}.json'
    if fn.exists():
        return json.loads(fn.read_text('utf8'))
    t=time.perf_counter()
    sols=[]
    def record(fun,x,*a,**k):
        res=opt.least_squares(fun,x,*a,**k)
        sols.append(dict(status=int(res.status),nfev=int(res.nfev),chi2=float(np.sum(res.fun**2)),x=res.x.tolist(),active=np.flatnonzero(res.active_mask).tolist()))
        return res
    g.least_squares=record
    r=original[s](*args,**kw)
    picked=sols[-1] if s=='fit_joint_s1_v2' else min(sols,key=lambda v:v['chi2'])
    assert abs(picked['chi2']-r['c2'])<0.0051,(picked['chi2'],r)

    assert args[-1].bit_generator.state==expected,(idx,s)
    out=dict(idx=idx,func=s,shape=args[0].shape,mode=args[-2],extra=kw,seconds=time.perf_counter()-t,output=r,picked=picked,all_status=[v['status'] for v in sols])
    fn.write_text(json.dumps(out,ensure_ascii=False),encoding='utf8')
    return out
class SeedDone(Exception):pass
def noopt(*a,**k):
    raise SeedDone()
def plan(jobs,s,*args,**kw):
    saved=copy.deepcopy(args)
    rng=args[-1]
    assert isinstance(rng,np.random.Generator)
    if s=='fit_joint_s1_v2':
        # Each of 16 starts consumes (4 or 5) uniform draws plus one when fitting omega.
        cfg=g.JOINT_SPECS[args[-2]]
        rng.random(16*((4 if cfg['is_boot'] else 5)+int(cfg['has_fs'])))
        jobs.append((len(jobs),s,saved,kw,copy.deepcopy(rng.bit_generator.state)))
        return {}
    old=g.least_squares,g.rk4_integrate
    g.least_squares=noopt
    g.rk4_integrate=lambda f,init,t,*a,**k:np.broadcast_to(init[None,:], (len(t),len(init))).copy()
    try:
        original[s](*args,**kw)
        raise RuntimeError('unexpected planner path')
    except SeedDone:
        pass
    finally:
        g.least_squares,g.rk4_integrate=old
    jobs.append((len(jobs),s,saved,kw,copy.deepcopy(rng.bit_generator.state)))
    return {'chi2':None,'p':None,'params':{'omega':None,'n_above_gstar':None}}
def main():
    jobs=[]
    for s in names:
        setattr(g,s,functools.partial(plan,jobs,s))
    with contextlib.redirect_stdout(io.StringIO()):
        g.main()
    Path('jobs_v2').mkdir(exist_ok=True)
    print('planned',stamp,len(jobs),flush=True)
    diag={}
    results={}
    with ProcessPoolExecutor(max_workers=12) as ex:
        fs={ex.submit(worker,j):j[0] for j in jobs}
        for f in as_completed(fs):
            try: r=f.result()
            except Exception:
                print('failure at',fs[f],flush=True)
                for x in fs:x.cancel()
                raise
            results[r['idx']]=r['output']
            diag[r['idx']]=r
            print(len(results),r['idx'],r['mode'],round(r['seconds'],2),flush=True)
    Path('solver_status.json').write_text(json.dumps([diag[k] for k in sorted(diag)],ensure_ascii=False,indent=1),encoding='utf8')
    seq=iter(jobs)
    def serve(s,*args,**kw):
        idx,kind,saved,kwargs,expected=next(seq)
        assert s==kind and kw==kwargs and args[-2]==saved[-2]
        assert args[-1].bit_generator.state==saved[-1].bit_generator.state
        for x,y in zip(args[:-1],saved[:-1]):np.testing.assert_equal(x,y)
        args[-1].bit_generator.state=expected
        return results[idx]
    for s in names:setattr(g,s,functools.partial(serve,s))
    with open('B_refit.txt','w',encoding='utf8') as fh,contextlib.redirect_stdout(fh):g.main()
    assert next(seq,None) is None
    print('All tasks complete, order and RNG checked.')
if __name__=='__main__':main()



