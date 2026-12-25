"""E1 fixed search. Write all trials and seal before inspecting any fitted values."""
from flow import *
import scipy, sys, json, traceback, hashlib, platform, time
from pathlib import Path
from datetime import datetime, timezone
from scipy.optimize import least_squares
from scipy.linalg import expm
from scipy.stats import chi2

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def utc(): return datetime.now(timezone.utc).isoformat()
def native(x):
    if isinstance(x,np.ndarray): return x.tolist()
    if isinstance(x,np.generic): return x.item()
    raise TypeError(type(x))
def dump(x): return json.dumps(x,default=native,allow_nan=False,ensure_ascii=False)
def seal(path,record):
    with open(path,'x',encoding='utf-8') as f: f.write(dump(record)+'\n')

def roots_of(abc):
    a,b,c=abc
    D=b*b-4*a*c
    dtol=128*np.finfo(float).eps*max(b*b,abs(4*a*c),1e-20)
    if c==0:
        if b==0: return ('constant' if a else 'stationary'),[]
        return 'linear',[.5-a/b]
    if D < -dtol: return 'complex',[]
    if abs(D)<=dtol: return 'double',[.5-b/(2*c)]
    s=-.5*(b+np.copysign(np.sqrt(D),b))
    return 'real',sorted([.5+s/c,.5+a/s])

def future_poles(abc,u):
    a,b,c=abc
    D=b*b-4*a*c
    k=np.sqrt(abs(D))*.5
    values=[]
    for p in c*(u-.5)+b/2:
        if D<0: t=np.arctan2(k,p)/k
        elif D>0 and p>k: t=np.arctanh(k/p)/k
        elif D==0 and p>0: t=1/p
        else: t=None
        values.append(t)
    return values

def characterize(model,rec):
    """Per-branch best feasible candidate, matrix check and local curvature."""
    x=np.asarray(rec['x'])
    fit=model.evaluate(x)
    u=x[:model.n]
    a,b,c=fit['abc']
    V=np.array([u-.5,np.ones_like(u)])
    M=np.array([[b/2,a],[-c,-b/2]])
    ref=np.stack([expm(t*M)@V for t in model.t[:,0]])
    pred=.5+ref[:,0,:]/ref[:,1,:]+fit["amp"]*(np.exp(-x[-1]*model.tau) if model.k else 0)
    check=np.max(np.abs(pred-fit["pred"]))
    assert check < 1e-7,check
    data_jac=fit['jac'][:model.obs.size]
    _,sv,vh=np.linalg.svd(data_jac,full_matrices=False)
    rank=int(np.sum(sv>sv[0]*1e-10))
    se=None
    if rank==len(x):
        def se(g): return np.linalg.norm((vh@g)/sv)
    kind,all_roots=roots_of(fit['abc'])
    denom=2*np.log(np.sin(3*np.pi/16)/np.sin(7*np.pi/16))
    roots=[]
    for r in all_roots:
        y=r-.5
        s=b+2*c*y
        phys=0<r<1
        within=bool(phys and u.min()<r<u.max())
        support=[[model.theta[i],model.theta[i+1]] for i in range(len(u)-1)
                 if min(u[i],u[i+1])<=r<=max(u[i],u[i+1])]
        item=dict(r=r,s=s,physical=phys,reachable=within,
                  near_edge=min(abs(r-u.min()),abs(r-u.max()))<=1e-4*max(np.ptp(u),1e-12),
                  theta_brackets=support,delta_phi=np.log1p(-r)/denom if phys else None,
                  delta_s=3-s if phys else None,local_se=None)
        if se and abs(s)>1e-7 and kind!='double':
            dr=-np.array([1,y,y*y])@fit['Jabc']/s
            ds=np.array([0,1,2*y])@fit['Jabc']+2*c*dr
            item["local_se"]=dict(r=se(dr),s=se(ds),delta_phi=se(dr)/abs((1-r)*denom) if phys else None,
                                  delta_s=se(ds) if phys else None)
        roots.append(item)
    Dgrad=np.array([-4*c,2*b,-4*a])@fit['Jabc']
    tt=future_poles(fit['abc'],u)
    first=min((t for t in tt if t is not None),default=None)
    return dict(kind=kind,roots=roots,matrix_check=check,rank=rank,sv=sv,
                D_se=se(Dgrad) if se else None,omega_se=se(model.I[-1]) if model.k and se else None,
                pred=fit['pred'],latent=fit['latent'],amplitude=fit['amp'],obs_change=model.obs[0]-model.obs[-1],
                max_correction=np.max(abs(fit['amp'])),max_raw_size_change=np.max(abs(model.obs[0]-model.obs[-1])),
                max_size_correction=np.max(abs(fit['amp']))*(1-np.exp(x[-1]*model.t[0,0])) if model.k else 0.,
                max_standard_residual=np.max(abs(fit['raw'])),standard_residual=fit['raw'],
                future_pole_log_ratios=tt,first_future_ratio=np.exp(first) if first is not None and first<700 else None,
                latent_envelope=[u.min(),u.max()],names=model.names)

def run_trial(model,initial,start):
    record=dict(branch=model.branch,start=start,initial=initial,valid=False)
    try:
        sol=least_squares(model.residual,initial,jac=model.jacobian,bounds=(model.lb,model.ub),x_scale='jac',
                          max_nfev=600,ftol=1e-9,xtol=1e-9,gtol=1e-9)
        x=sol.x
        fit=model.evaluate(x)
        chi=np.sum(fit["raw"]**2)
        dof=fit["raw"].size-len(x)
        failures=[]
        for name,arr in [('latent',fit['latent']),('pred',fit['pred'])]:
            if arr.min()<=0 or arr.max()>=1: failures.append(name)
        if fit['den'].min()<1e-5 or fit['D']<=model.Dmin: failures.append('pole_or_guard')
        if np.any(abs(fit['abc'])>LIMIT): failures.append('abc_outside')
        if not np.isfinite(chi): failures.append('nonfinite')
        edge=[name for val,low,hi,name in zip(x,model.lb,model.ub,model.names) if min(val-low,hi-val)<=(hi-low)*1e-4]
        if model.branch!='general':
            edge.extend("domain_"+k for k,v,lim in zip('abc',fit['abc'],LIMIT) if abs(v)>=lim*(1-2e-4))
        if min(fit["latent"].min(),1-fit["latent"].max(),fit["pred"].min(),1-fit["pred"].max())<=1e-5:
            edge.append('physical_edge')
        record.update(valid=not failures,reason=failures,terminated=sol.success,status=sol.status,message=sol.message,
                      nfev=sol.nfev,optimality=sol.optimality,x=x,abc=fit['abc'],D=fit['D'],chi=chi,nu=dof,
                      p=chi2.sf(chi,dof),p_double=chi2.sf(chi/4,dof),edges=edge,omega=x[-1] if model.k else None,
                      min_den=fit["den"].min(),penalty=np.sum(fit["res"][model.obs.size:]**2))
        dump(record)
    except Exception:
        record=dict(branch=model.branch,start=start,initial=initial,valid=False,error=traceback.format_exc())
    return record

def choose(trials):
    return min((r for r in trials if r['valid']),key=lambda r:r['chi'],default=None)

def run():
    files=['source.tar','fig2.pdf','figs2.pdf','PLAN.md','PLAN.lock.json','extract.py','input.csv',
           'extraction.json','flow.py','fit.py','check.py','checks.json']
    seal('RUN.lock.json',dict(UTC=utc(),run_id='E1_identity_fix',python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
                              platform=platform.platform(),processor=platform.processor(),threads=1,
                              hashes={f:sha(f) for f in files}))
    data=np.loadtxt("input.csv",delimiter=",",skiprows=1).reshape(8,16,4)
    ns=data[:,0,0].astype(int)
    angles=data[0,:,1]
    results=[]
    start=time.perf_counter()
    with open('trials.jsonl','x',encoding='utf-8') as stream, open('progress.txt','x',encoding='utf-8') as status:
        for lower in [7,25,49]:
            for window,(left,right) in WINDOWS.items():
                for corr in ['zero','linear','free']:
                    key=f'N{lower}_{window}_{corr}'
                    rows=data[ns>=lower,left:right]
                    args=(ns[ns>=lower],angles[left:right],1-rows[:,:,2],rows[:,:,3],corr)
                    models={br:Model(*args,br) for br in BRANCHES}
                    trials={br:[] for br in BRANCHES}
                    def append(br,initial,label):
                        rec=run_trial(models[br],initial,label)
                        trials[br].append(rec)
                        print(dump(dict(group=key,**rec)),file=stream,flush=True)
                    for br,model in models.items():
                        for j in range(3): append(br,model.start(j),j)
                    constrained=choose([r for br in BRANCHES[1:] for r in trials[br]])
                    if constrained:
                        old=models[constrained['branch']]
                        x=constrained['x']
                        append('general',np.r_[x[:old.n],constrained["abc"],x[old.n+old.m:]],"best_constrained")
                    select={br:choose(v) for br,v in trials.items()}
                    overall=choose([r for r in select.values() if r])
                    out={}
                    for br,rec in select.items():
                        if rec:
                            extra=characterize(models[br],rec)
                            d=rec['chi']-overall['chi']
                            out[br]=dict(**rec,**extra,delta=d,competitive=bool(d<=4 and rec['p']>=.01),
                                         competitive_double=bool(d<=16 and rec['p_double']>=.01))
                        else: out[br]=None
                    results.append(dict(group=key,ns=args[0],theta=args[1],corr=corr,best=overall['branch'] if overall else None,fits=out))
                    print(len(results),key,'done',round(time.perf_counter()-start,2),file=status,flush=True)
    seal("results.json",results)
    seal("RESULTS.lock.json",dict(UTC=utc(),hashes={f:sha(f) for f in ['RUN.lock.json','trials.jsonl','progress.txt','results.json']}))

if __name__=="__main__": run()

