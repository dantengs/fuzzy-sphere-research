"""Pipeline A1. All output below the directory from which this script is run."""
from models import *
from joint import make_joint
from scipy.optimize import least_squares
from scipy.stats import chi2
from concurrent.futures import ProcessPoolExecutor,as_completed
import traceback
def build(task,names):
    if task[1]=='global':
        from ode import make_global
        return make_global(task,names)
    if task[1]=='joint9':return make_joint(task,names)
    return make_local(task,names)
def pack(v):
    return json.dumps(v,default=lambda x:x.item(),separators=(',',':'))
def startrows(task):
    names,lo,hi,starts=initial(task)
    for j,s in enumerate(starts):
        yield dict(**key(task),start=j,names=pack(names),lb=pack(lo.tolist()),ub=pack(hi.tolist()),x0=pack(s.tolist()))
def execute(task):
    names,lo,hi,starts=initial(task)
    fn=build(task,names)
    saved=None
    def cached(x):
        nonlocal saved
        if saved is None or not np.array_equal(x,saved[0]):
            res,J,pen,P,info=fn(x)
            saved=x.copy(),np.concatenate([res,pen]),np.vstack([J,P])
        return saved
    records=[]
    for s,x0 in enumerate(starts):
        for attempt,limit in enumerate((1600,3200)):
            row=dict(**key(task),start=s,attempt=attempt,x0=pack(x0.tolist()),valid=False)
            try:
                opt=least_squares(lambda x:cached(x)[1],x0,jac=lambda x:cached(x)[2],bounds=(lo,hi),
                                  method='trf',x_scale='jac',max_nfev=limit,
                                  gtol=1e-10,xtol=1e-10,ftol=1e-10)
                x=opt.x
                res,J,pen,P,info=fn(x)
                pars=dict(zip(names,x))
                pars.update(info.pop('co',{}))
                dof=len(res)-len(pars)
                stat=res@res
                violation=np.max(np.abs(pen))
                full=info.get('linear_rank',0)==info.get('linear_k',0)
                bnd=[b+sign for b,f in zip(names,(x-lo)/(hi-lo)) for sign,active in (('-',f<=1e-5),('+',f>=1-1e-5)) if active]
                row.update(n=len(res),k=len(pars),chi2=stat,omega=pars.get('omega',''),nu=dof,
                       p=chi2.sf(stat,dof),aic=stat+2*len(pars),params=pack(pars),
                       status=opt.status,nfev=opt.nfev,njev=opt.njev,optimality=opt.optimality,
                       valid=bool(opt.success and violation==0 and np.isfinite(stat) and full),
                       boundary=','.join(bnd),guard=violation,cond=np.linalg.cond(J),
                       max_abs_res=np.max(np.abs(res)),**info)
                records.append(row)
                if opt.status!=0:break
                x0=x.copy()
            except Exception:
                row.update(error=traceback.format_exc())
                records.append(row)
                break
    csvfile('attempts/task%03d.csv'%task[0],records)
    completed=[d for d in records if d['valid']]
    fallback=[d for d in records if 'chi2' in d]
    ordered=sorted(completed or fallback,key=lambda d:d['chi2'])
    if not ordered:return dict(**key(task),valid=False)
    winner=ordered[0].copy()
    winner.update(successes=len(completed),nstarts=len(starts),attempts=len(records),
                  nrepeat=sum(abs(a['chi2']-winner['chi2'])<=1e-4 for a in completed),
                  second_chi2=ordered[1]['chi2'] if len(ordered)>1 else '')
    return winner

def check_derivative():
    out=[]
    for task in tasks:
        names,lo,hi,starts=initial(task)
        fn=build(task,names)
        # Verify the intended interior models on the deterministic leading starts.
        # Clip activation is a diagnostic at fitted points, not part of the models.
        for j,x in enumerate(starts):
            res,J,pen,P,info=fn(x)
            if np.max(np.abs(pen))==0:break
        else:raise RuntimeError(key(task))
        h=1e-6
        fd=np.stack([(fn(x+v)[0]-fn(x-v)[0])/(2*h) for v in h*np.eye(len(x))],axis=1)
        rel=np.linalg.norm(fd-J,axis=0)/np.maximum(np.linalg.norm(J,axis=0),1.)
        out.append(dict(**key(task),start=j,max_rel=max(rel),column=names[np.argmax(rel)]))
    csvfile('derivatives.csv',out)
    assert max(d['max_rel'] for d in out)<1e-4
def pipeline():
    Path('attempts').mkdir(exist_ok=True)
    stamp('run.json')
    np.savetxt('R.csv',R,delimiter=',')
    np.savetxt('Z.csv',Z,delimiter=',')
    csvfile('starts.csv',(row for task in tasks for row in startrows(task)))
    check_derivative()
    print('Validated derivatives, starting',len(tasks),'tasks',flush=True)
    result=[]
    with ProcessPoolExecutor(max_workers=8) as pool:
        pending=[pool.submit(execute,z) for z in tasks]
        for f in as_completed(pending):
            result.append(f.result())
            if len(result)%5==0:print('completed',len(result),flush=True)
    csvfile('fits.csv',sorted(result,key=lambda row:row['task']))
if __name__=='__main__':
    pipeline()
