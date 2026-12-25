"""Direct finite-pair flow. All config and stopping rules in PLAN.md."""
import os
for env in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[env]="1"
import sys,json,math,hashlib,time,platform
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
import scipy
from scipy.stats import chi2
from numpy.polynomial.polynomial import polyder,polyroots,polyval
from functools import cached_property

PAIRS=[(7,13),(13,25),(25,49),(49,97),(69,137),(97,193)]
MINS=[7,13,25,49]
ANGLES=[(1,16),(1,12),(5,16),(1,8),(5,12),(9,16)]
DEGREES=[(2,1),(2,0),(2,2),(3,1)]
GRID=np.geomspace(.05,10.,81)
NRES=256
SEED=267431
H0=.5*math.log(2.)
MAP=2*math.log(math.sin(3*math.pi/16)/math.sin(7*math.pi/16))
def fingerprint(files):
    return {f:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in files}
def dto(v):
    if isinstance(v,np.ndarray): return v.tolist()
    if isinstance(v,np.generic): return v.item()
    raise TypeError(str(type(v)))
def write(f,data):
    Path(f).write_text(json.dumps(data,allow_nan=False,default=dto,ensure_ascii=False),encoding='utf-8')
def stamp():return datetime.now(timezone.utc).isoformat()
def name(n,ab,pv):
    return f"{n}_{ab[0]}-{ab[1]}_{pv[0]}_{pv[1]}"

def continuous(g,h=H0):
    return 2*math.atanh(.5*h*g)/h if abs(.5*h*g)<1 else None

class Model:
    def __init__(self,data,n,ab,pv,rho=0.,mult=1.):
        N,t,Q,s=data.T
        self.q=1-Q
        self.S=np.outer(s,s)*mult**2*((1-rho)*np.eye(len(N))+rho*(t[:,None]==t))
        self.p,self.v=pv
        self.w=GRID if self.v>=0 else np.array([0.])
        self.k=self.p+1+self.v+1+int(self.v>=0)
        k=np.searchsorted(np.unique(t),t)+1
        idx={(int(nn),int(ii)):i for i,(nn,ii) in enumerate(zip(N,k)) if s[i]>0}
        starts=[]
        ends=[]
        for u,z in PAIRS:
            if u<n: continue
            for j in range(ab[0],ab[1]+1):
                if (u,j) in idx and (z,j) in idx:
                    starts.append(idx[u,j]);ends.append(idx[z,j])
        self.low=N[starts].astype(int)
        self.high=N[ends].astype(int)
        self.t=t[starts]
        self.h=.5*np.log(self.high/self.low)
        ll=.25*np.log(self.high*self.low)
        self.ref=np.exp(ll.mean())
        self.f=np.exp(-np.outer(self.w,ll-ll.mean()))
        e=np.eye(len(N))
        self.D=(e[ends]-e[starts])/self.h[:,None]
        self.M=(e[ends]+e[starts])*.5
        self.d=self.D@self.q
        self.m=self.M@self.q
        self.dof=len(starts)-self.k
        self.shift=.5*(min(self.m)+max(self.m))
        self.scale=.5*(max(self.m)-min(self.m))
        ranges=[self.m[self.low==u] for u in np.unique(self.low)]
        self.lo=max(0.,max(min(ms) for ms in ranges))
        self.hi=min(1.,min(max(ms) for ms in ranges))

    def z(self,m):
        return (m-self.shift)/self.scale

    def design(self,m):
        z=self.z(m)
        g=z[...,None]**np.arange(self.p+1)
        a=z[...,None]**np.arange(self.v+1)
        g=np.broadcast_to(g[...,None,:,:],(*g.shape[:-2],len(self.w),*g.shape[-2:]))
        return np.concatenate((g,a[...,None,:,:]*self.f[...,None]),axis=-1)

    def gm(self,c,m):
        return polyval(self.z(m),polyder(c[:self.p+1]))/self.scale

    def slope(self,c,j):
        return self.gm(c,self.m)+self.f[j]*polyval(self.z(self.m),polyder(c[self.p+1:]))/self.scale if self.v>=0 else self.gm(c,self.m)

    def whiten(self,slope):
        J=self.D-slope[:,None]*self.M
        cov=J@self.S@J.T
        return np.linalg.inv(np.linalg.cholesky(cov))

    def fitgrid(self,X,d,B):
        # X: (..., omega, pair-angle, parameter). B whitens residuals.
        T=B@X
        z=(d@B.T)[...,None,:,None]
        U,s,Vt=np.linalg.svd(T,full_matrices=False)
        V=Vt.swapaxes(-1,-2)/np.maximum(s[...,None,:],1e-200)
        cond=s[...,0]/np.maximum(s[...,-1],1e-200)
        coeff=V@(U.swapaxes(-1,-2)@z)
        loss=np.sum((T@coeff-z)**2,axis=(-1,-2))
        return loss,coeff[...,0],cond,V

    def roots(self,c):
        if np.all(c[:self.p+1]==0):
            return dict(identically_zero=True,roots=[],count=0,count_neg=0,count_pos=0)
        roots=[]
        for z in polyroots(c[:self.p+1]):
            q=self.shift+self.scale*z
            rec=dict(q=q.real,im=q.imag,real=abs(q.imag)<=1e-8)
            rec['inside']=rec['real'] and self.lo<q.real<self.hi
            if rec['real']:
                g=self.gm(c,q.real)
                y=continuous(g)
                rec.update(g=g,y=y,sign=int(np.sign(g)),y_min_h=continuous(g,min(self.h)),y_max_h=continuous(g,max(self.h)))
                if rec['inside'] and y is not None:
                    rec.update(phi=math.log1p(-q.real)/MAP,s=3-y)
            roots.append(rec)
        valid=[r for r in roots if 's' in r]
        return dict(roots=roots,count=len(valid),
                    count_neg=sum(r['sign']==-1 for r in valid),count_pos=sum(r['sign']==1 for r in valid))

    def profile(self,loss,C,V,B):
        # Ellipsoid at each omega with covariance V V^T. All linearly projected G values.
        budget=chi2.ppf(.95,self.k)
        if self.lo>=self.hi:
            return dict(opposite=False,reason="empty support")
        m=np.linspace(self.lo,self.hi,201)
        x=self.z(m)[:,None]**np.arange(self.p+1)
        x=np.pad(x,((0,0),(0,self.v+1)))
        mu=C@x.T
        sa=np.linalg.norm(x@V,axis=-1)
        delta=loss-loss.min()
        ok=delta<=budget
        radius=np.sqrt(budget-delta[ok])[:,None]*sa[ok]
        lower=np.min(mu[ok]-radius,axis=0)
        upper=np.max(mu[ok]+radius,axis=0)
        plus,minus=[],[]
        s0=np.linalg.norm(B@np.ones(len(self.m)))**2
        for i,c in enumerate(C):
            # Min/max of G by endpoint and critical-point enumeration
            endpoints=[self.z(self.lo),self.z(self.hi)]
            critical=polyroots(polyder(c[:self.p+1]))
            zz=endpoints+[v.real for v in critical if abs(v.imag)<1.e-8 and endpoints[0]<v.real<endpoints[1]]
            gg=polyval(np.array(zz),c[:self.p+1])
            for store,sh in ((plus,max(0.,1e-10-min(gg))),(minus,min(0.,-1e-10-max(gg)))):
                store.append(dict(i=i,delta=delta[i]+sh*sh*s0,shift=sh))
        return dict(m=m,lower=lower,upper=upper,opposite=max(lower)>0 and min(upper)<0,budget=budget,
             pos=min(plus,key=lambda d:d['delta']),neg=min(minus,key=lambda d:d['delta']))

    def center(self,offset=0.):
        result=dict(Lref=self.ref,scale=self.scale,shift=self.shift,lo=self.lo,hi=self.hi,
                    rows=len(self.d),dof=self.dof,success=False,min_h=min(self.h),max_h=max(self.h))
        if len(np.unique(self.low))<3 or self.dof<3:
            result['reason']='insufficient design'
            return result,None
        X=self.design(self.m)
        slope=np.zeros_like(self.m)
        last=-1
        d=self.d-offset
        history=[]
        for it in range(24):
            B=self.whiten(slope)
            loss,C,cond,V=self.fitgrid(X,d,B)
            if not np.isfinite(loss).all() or np.max(cond)>1e10:
                result['reason']='ill-conditioned design'
                return result,None
            j=int(np.argmin(loss))
            c=C[j]
            new=self.slope(c,j)
            diff=np.max(np.abs(new-slope))
            history.append([j,loss[j],diff])
            if last==j and diff<1e-7:
                result['success']=True
                break
            slope=new
            last=j
        if not result['success']:result['reason']='did not converge'
        near=np.flatnonzero(loss<=loss[j]+3.84)
        pval=chi2.sf(loss[j],self.dof)
        result.update(history=history,i=j,omega=self.w[j],chi2=loss[j],pval=pval,coeff=c,
                      omegaRange=[self.w[near[0]],self.w[near[-1]]],
                      touch=(0 in near or len(self.w)-1 in near) and self.v>=0,
                      edge=j in [0,len(self.w)-1] and self.v>=0,
                      grid=self.w,loss=loss,C=C,cond=cond,profile=self.profile(loss,C,V,B),
                      **self.roots(c))
        return result,B

    def adjust(self,c):
        g=self.gm(c,self.m)
        if np.max(np.abs(g*H0/2))>=1:raise ValueError('invalid slope for step correction')
        y=2*np.arctanh(g*H0/2)/H0
        gh=2*np.tanh(self.h*y/2)/self.h
        return polyval(self.z(self.m),c[:self.p+1])*(np.divide(gh,g,out=np.ones_like(g),where=g!=0)-1)

    def resample(self,y,B):
        # All omega nodes per replicate. Isolate linear algebra failures.
        def solvebatch(q):
            try:
                m=q@self.M.T
                d=q@self.D.T
                L,C,cond,_=self.fitgrid(self.design(m),d,B)
            except np.linalg.LinAlgError:
                if len(q)==1:return [dict(success=False,reason='svd')]
                mid=len(q)//2
                return solvebatch(q[:mid])+solvebatch(q[mid:])
            batch=[]
            for i,j in enumerate(L.argmin(1)):
                if np.max(cond[i])>1e10 or not np.isfinite(L[i]).all():
                    batch.append(dict(success=False,reason='ill-conditioned design'))
                    continue
                try:
                    c=C[i,j]
                    batch.append(dict(success=True,edge=j in (0,len(self.w)-1),omega=self.w[j],
                        coeff=c,chi2=L[i,j],i=j,**self.roots(c)))
                except np.linalg.LinAlgError:
                    batch.append(dict(success=False,reason='polynomial roots'))
            return batch
        return [r for i in range(0,len(y),16) for r in solvebatch(y[i:i+16])]

def summarize(rows):
    ok=[r for r in rows if r['success']]
    valid=lambda r:[v for v in r['roots'] if 's' in v]
    info=dict(total=len(rows),failure=len(rows)-len(ok),
        no_real=sum(not any(v['real'] for v in r['roots']) for r in ok),
        no_valid=sum(r['count']==0 for r in ok),multiple=sum(r['count']>1 for r in ok),
        outside=sum(any(v['real'] and not v['inside'] for v in r['roots']) for r in ok),
        zero=sum(any(v['sign']==0 for v in valid(r)) for r in ok),
        invalid_slope=sum(any(v['inside'] and v['y'] is None for v in r['roots']) for r in ok),
        edge=sum(r['edge'] for r in ok),edge_lo=sum(r['i']==0 for r in ok),
        edge_hi=sum(r['i']==len(GRID)-1 for r in ok))
    for sign,key in [(-1,'neg'),(1,'pos')]:
        same=[r for r in ok if r['count_'+key]==1]
        roots=[next(v for v in valid(r) if v['sign']==sign) for r in same]
        info[key]=dict(one=len(same),oneFree=sum(not r['edge'] for r in same),
            any=sum(r['count_'+key]>0 for r in ok),
            pct={k:np.percentile([v[k] for v in roots],[2.5,50,97.5]) for k in ('q','g','y','s','phi')} if roots else {})
    return info

def acceptance(out):
    base=name(25,ANGLES[0],DEGREES[0])
    center=out[base]
    def convergence(r):return r['success'] and r['pval']>=.01
    acc={}
    for key,sgn in [('neg',-1),('pos',1)]:
        def has(r,interval=None):
            return any(v['sign']==sgn and (interval is None or interval[0]<=v['q']<=interval[-1])
                for v in r.get('roots',[]) if 's' in v)
        info=center['boot'][key]
        ci=info['pct'].get('q',[-1,-1])
        def holds(k,eight=False):
            r=out[k]
            return (convergence(r) and has(r,ci) and (not eight or any(
              r['lo']<v['q']<r['hi'] for v in center['roots'] if 's' in v and v['sign']==sgn)))
        tests=dict(good=convergence(center),profile_interior=not center.get('touch',True),
                   envelope=center.get('profile',{}).get('opposite',False),
                   central=has(center),stable=info['oneFree']>=.95*NRES,
                   degree=all(holds(name(25,ANGLES[0],d)) for d in DEGREES[1:]),
                   size=all(holds(name(n,ANGLES[0],DEGREES[0])) for n in (13,49)),
                   local=any(holds(name(25,a,DEGREES[0]),True) for a in ANGLES[3:]),
                   sensitivity=all(out[k]['success'] and has(out[k]) for k in ('rho','double','step')))
        acc[key]=dict(passed=all(tests.values()),tests=tests)
    return acc

def run(data):
    rng=np.random.Generator(np.random.PCG64(SEED))
    draws=1-data[:,2]+rng.standard_normal((NRES,len(data)))*data[:,3]
    out={}
    sims={}
    for n in MINS:
        for ab in ANGLES:
            for pv in DEGREES:
                label=name(n,ab,pv)
                model=Model(data,n,ab,pv)
                try:
                    r,B=model.center()
                except np.linalg.LinAlgError as e:
                    r=dict(success=False,reason=str(e))
                if pv==DEGREES[0] or (n==25 and ab==ANGLES[0]):
                    rows=model.resample(draws,B) if r['success'] else [dict(success=False,reason='center failed') for _ in range(NRES)]
                    r['boot']=summarize(rows)
                    sims[label]=rows
                out[label]=r
        print('center+resampling completed for min N',n,flush=True)
    for label,pv,rho,mult in [('base',(2,-1),0,1),('rho',(2,1),.5,1),('double',(2,1),0,2),('step',(2,1),0,1)]:
        model=Model(data,25,ANGLES[0],pv,rho,mult)
        try:
            if label=='step':
                base=out[name(25,ANGLES[0],DEGREES[0])]
                if not base['success']:raise ValueError('center failed')
                offset=model.adjust(base['coeff'])
            else:offset=0.
            out[label],_=model.center(offset)
            out[label]['offset']=offset
        except (np.linalg.LinAlgError,ValueError) as e:
            out[label]=dict(success=False,reason=str(e))
    assert len(out)==100 and len(sims)==27 and all(len(v)==NRES for v in sims.values())
    write('fits.json',out)
    write('resamples.json',sims)
    write('decision.json',acceptance(out))

def check(data):
    # Exact finite step transformation for a signed linear flow
    for y in [-1.8,-.5,0.,.5,1.8]:
        q0=.14;start=.2
        z2=q0+(start-q0)*math.exp(H0*y)
        g=(z2-start)/H0/(.5*(start+z2)-q0)
        assert abs(continuous(g)-y)<1e-14
    # Gaussian endpoint propagation, shared point between first and second pair.
    m=Model(data,25,ANGLES[0],DEGREES[0])
    slope=np.linspace(-1,1,len(m.d))
    Binv=np.linalg.inv(m.whiten(slope))
    cov=Binv@Binv.T
    mid=np.flatnonzero((data[:,0]==49)&(data[:,1]==data[0,1]))[0]
    expected=(1/m.h[0]-slope[0]/2)*(-1/m.h[16]-slope[16]/2)*data[mid,3]**2
    assert abs(cov[0,16]-expected)<1e-15
    assert abs(cov[0,1])<1e-15
    # Fixed synthetic model and derivative, check vectorization independently.
    i=30;c=np.array([-.03,.014,.03,.002,-.03])
    X=m.design(m.m)
    t=X[i]@c
    B=m.whiten(slope)
    L,C,_,_=m.fitgrid(X,t,B)
    assert np.argmin(L)==i and np.max(abs(C[i]-c))<1e-12
    der=(m.design(m.m+1e-6)[i]@c-m.design(m.m-1e-6)[i]@c)/(2e-6)
    assert max(abs(der-m.slope(c,i)))<1e-8
    assert m.roots(np.array([1.,0.,1.,0.,0.]))['count']==0
    assert m.roots(np.array([0.,-.2,0.,0.,0.]))['count_neg']==1
    assert m.roots(np.array([0.,.2,0.,0.,0.]))['count_pos']==1
    return dict(linear='pass',cov_cross_error=float(abs(cov[0,16]-expected)),
        synthetic_coeff_max_error=float(max(abs(C[i]-c))),synthetic_derivative_max_error=float(max(abs(der-m.slope(c,i)))))

if __name__=='__main__':
    info=json.loads(Path("CODE.lock.json").read_text(encoding='utf-8-sig'))
    assert info['files']==fingerprint(info['files'])
    before=time.perf_counter()
    data=np.loadtxt("input.csv",delimiter=',',skiprows=1)
    assert np.array_equal(np.lexsort((data[:,1],data[:,0])),np.arange(len(data)))
    runinfo=dict(utc0=stamp(),python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
               processor=platform.processor(),threads=1,pcg64=SEED,check=check(data))
    run(data)
    runinfo.update(utc1=stamp(),seconds=time.perf_counter()-before)
    write("run.json",runinfo)
