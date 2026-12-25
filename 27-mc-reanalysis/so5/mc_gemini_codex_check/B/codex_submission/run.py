"""Execute B models with deterministic multi-start and complete per-start log."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[key]='1'
import csv, datetime, json, hashlib, sys, platform, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
import scipy
import numba
from scipy.optimize import least_squares
from scipy.stats import chi2 as dist
from models import Fit, data, correlations, PANEL, QS, Y, TASK
from starts import starts
from verify import verify

OUT=Path('run1')


def jsonstr(obj):
    def tolist(v):
        if isinstance(v, np.ndarray):
            return v.tolist()
        if isinstance(v, np.generic):
            return v.item()
        raise TypeError(type(v))
    return json.dumps(obj,default=tolist,ensure_ascii=False,allow_nan=False,separators=(',',':'))


def savecsv(file,rows):
    fields=list(dict.fromkeys(k for row in rows for k in row))
    with open(file,'w',newline='',encoding='utf8') as datafile:
        writer=csv.DictWriter(datafile,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def begin():
    freeze=json.loads(Path('freeze.json').read_text())
    for path,h in freeze['sha256'].items():
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==h,path
    versions=dict(python=sys.version,platform=platform.platform(),cpu=os.environ.get('PROCESSOR_IDENTIFIER'),
                  numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__,
                  workers=7,threads=1,seed=743821,when=datetime.datetime.now().astimezone().isoformat())
    versions.update(sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in map(Path,['freeze.json','synthetic.json','run.py','models.py','ode.py','verify.py','starts.py'])})
    OUT.mkdir(exist_ok=False)
    (OUT/'version.json').write_text(json.dumps(versions,indent=2))
    Q,E=data()
    R,S,lam,Z=correlations(Q,E)
    np.savetxt(OUT/'cheby_z.csv',Z,delimiter=',')
    (OUT/'weights.json').write_text(jsonstr(dict(R=R,S=S,shrink=lam,R_eig=np.linalg.eigvalsh(R),
                                   y=Y,Qstar=QS,panels=PANEL[:-1])))
    return Q,E,R


def proc(f,x0,tag):
    tol,maxev=(1.e-12,4000) if tag=='refine' else (1.e-10,1600)
    old=f.invalid
    record=dict(start=tag,x0=x0)
    try:
        res=least_squares(f.fun,x0,jac=f.jac,bounds=(f.lo,f.hi),method='trf',x_scale='jac',
                           ftol=tol,xtol=tol,gtol=tol,max_nfev=maxev)
        valid=bool(np.isfinite(res.cost) and res.cost<1.e15 and np.all(res.x>=f.lo) and np.all(res.x<=f.hi))
        record.update(status=res.status,success=res.success,nfev=res.nfev,njev=res.njev,
                      chi2=2*res.cost,optimality=res.optimality,valid=valid,x=res.x)
    except (ValueError,ArithmeticError,np.linalg.LinAlgError) as exc:
        record.update(valid=False,success=False,status=-99,error=repr(exc))
    record['guard_rejections']=f.invalid-old
    return record


def diagnostics(f,w,R):
    vals=f.full(w,24) if f.global_fit else f.near(w)
    pred,jac,z,fs,guard=vals
    r,J=f.pack(pred,jac)
    sv=np.linalg.svd(J,compute_uv=False)
    raw=(pred-f.target)/f.sigma
    peak=np.unravel_index(np.argmax(abs(raw)),raw.shape)
    act=(w-f.lo)/(f.hi-f.lo)
    bounds=[f.names[i]+('-' if a<.5 else '+') for i,a in enumerate(act) if min(a,1-a)<1.e-5]
    g=z if f.global_fit else (z+f.r if f.real else z)
    out=dict(active='|'.join(bounds),max_sigma=np.max(abs(raw)),max_white=np.max(abs(r)),
             max_at_N=f.N[peak[0]],max_at_j=17-f.na+peak[1],max_at_m=peak[2] if f.joint else '',
             rank=int(np.sum(sv>max(J.shape)*np.finfo(float).eps*sv[0])),
             jac_condition=sv[0]/sv[-1] if sv[-1]>0 else '',
             min_den=guard if not f.global_fit else '',guard_active=False,
             min_flow=g.min(),max_flow=g.max(),min_pred=pred.min(),max_pred=pred.max(),
             peak_FS=np.max(abs(fs)),FS_193=np.max(abs(fs[-1])),FS_193_16=np.max(abs(fs[-1,-1])))
    out.update(verify(f,w,R))
    p=dict(zip(f.names,w))
    if f.real:
        low,high=(float(g.min()),float(g.max()))
        if f.global_fit:
            roots=np.roots([p.get('b2',0),p['b1'],Y/f.r])+f.r
            scale=w[:16]-f.r
        else:
            roots=np.roots([p['h'],Y])+f.r
            scale=f.design@w[:f.np0]
        real_roots=sorted([float(root.real) for root in roots if abs(root.imag)<1.e-8])
        out.update(extra_roots=jsonstr(real_roots),extra_in_flow=any(low<=u<=high for u in real_roots),
                   offset_16=scale[-1],offset_max=scale.max(),straddles=bool(scale.min()<=0<=scale.max()),
                   r=f.r)
    if f.global_fit and not f.real:
        out.update(factor_min=1+np.min(p.get('s',0)*(z-p['g0'])/max(p['g0'],.9-p['g0'])))
    return out


def fit(f,prior,R,folder):
    results=[]
    for label,x0 in starts(f,prior):
        results.append(proc(f,x0,label))
    def best():
        return min((u for u in results if u['valid']),key=lambda u:u['chi2'],default=None)
    pre=best()
    if pre is not None:
        results.append(proc(f,pre['x'],'refine'))
    log=dict(seed=f.seed,fields=f.names,bounds=f.bounds,trials=results)
    (folder/(f.model+'.json')).write_text(jsonstr(log))
    row=dict(block=f.block,panel=f.panel,Nmin=f.nmin,model=f.model,n=f.n,k=f.k,chi2='',omega='',
             nu=f.n-f.k,p='',AIC='',n_trials=len(results),valid=sum(bool(u['valid']) for u in results),
             n_success=sum(bool(u['success']) for u in results))
    pick=best()
    if pick is None:
        row['status']='failed'
        return row
    w=pick['x']
    params=dict(zip(f.names,w))
    prior[f.model]=params
    chi2=float(pick['chi2'])
    row.update(chi2=chi2,omega=params.get('omega',''),p=dist.sf(chi2,f.n-f.k),AIC=chi2+2*f.k,
               start=pick['start'],converged=pick['success'],status=pick['status'],optimality=pick['optimality'],
               near_1e_3=sum(u['valid'] and u['chi2']-chi2<.001 for u in results[:-1]),
               guard_rejections=sum(u['guard_rejections'] for u in results),
               params=jsonstr(params),**diagnostics(f,w,R))
    return row


def group(job):
    order,block,panel,nmin,Q,E,R=job
    folder=OUT/f'{order:02d}_{block}_{panel}_{nmin}'
    folder.mkdir()
    prior={}
    rows=[]
    for model in TASK[block]:
        f=Fit(block,panel,nmin,model,Q,E,R)
        rows.append(fit(f,prior,R,folder))
        (folder/'progress.txt').write_text(str(len(rows)))
    savecsv(folder/'group.csv',rows)
    return order,rows


def main():
    Q,E,R=begin()
    t0=time.perf_counter()
    tasks=[]
    for block in ['global','joint9','joint6','local']:
        for panel in PANEL[-1:] if block.startswith('joint') else PANEL[:-1]:
            for nmin in [25,49]:
                tasks.append((len(tasks),block,panel,nmin,Q,E,R))
    batches={}
    with ProcessPoolExecutor(max_workers=7) as pool:
        jobs=[pool.submit(group,job) for job in tasks]
        for j in as_completed(jobs):
            order,rows=j.result()
            batches[order]=rows
            print('groups',len(batches),'fits',sum(map(len,batches.values())),'time',round(time.perf_counter()-t0,1),flush=True)
    fits=[r for o in sorted(batches) for r in batches[o]]
    assert len(fits)==len({(r['block'],r['panel'],r['Nmin'],r['model']) for r in fits})==198
    savecsv(OUT/'fits.csv',fits)
    savecsv('fits.csv',fits)
    (OUT/'complete.txt').write_text(datetime.datetime.now().astimezone().isoformat())


if __name__=='__main__':
    main()
