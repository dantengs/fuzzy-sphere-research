"""Exact Riccati propagator, constrained quadratics and derivatives. E1."""
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[var]='1'
import numpy as np

EPS=1e-7
LIMIT=np.array([1.,6.,20.])
BRANCHES=("general","global+","global-","physical+","physical-","root+","root-","double")
WINDOWS={"all":(0,16),"low":(0,8),"mid":(4,12),"high":(8,16)}

def hyper(D,t):
    """H=cosh(sqrt(D)*t/2), S=2*sinh(sqrt(D)*t/2)/sqrt(D), and d/dD."""
    if abs(D)<1e-5:
        u=D*t*t/4
        H=1+u*(.5+u*(1/24+u/720))
        S=t*(1+u*(1/6+u*(1/120+u/5040)))
        Sp=t**3/4*(1/6+u*(1/60+u/1680))
    elif D>0:
        z=np.sqrt(D)
        H=np.cosh(z*t/2)
        S=2*np.sinh(z*t/2)/z
        Sp=(t*H-S)/(2*D)
    else:
        z=np.sqrt(-D)
        H=np.cos(z*t/2)
        S=2*np.sin(z*t/2)/z
        Sp=(t*H-S)/(2*D)
    return H,S,t*S/8,Sp

def quadratic(branch,u,p):
    """a,b,c in y=q-1/2; Jacobian is with respect to (u, p) only."""
    n=len(u)
    J=np.zeros((3,n+len(p)))
    sign=-1 if branch.endswith('-') else 1
    if branch=="general":
        J[:,n:]=np.eye(3)
        return p,J
    if branch.startswith("global"):
        d,h,v=p
        R=.5-v
        abc=[d+h*R**2,2*h*R,h]
        J[:,n:]=[[1,R**2,-2*h*R],[0,2*R,-2*h],[0,1,0]]
    elif branch.startswith("physical"):
        f,g,w=p
        P=(f-g)/2
        M=-f-g
        abc=[EPS+P**2+w/4,2*P*M,M**2-w]
        J[:,n:]=[[P,-P,.25],[M-2*P,-M-2*P,0],[-2*M,-2*M,-1]]
    else:
        z,c=p[:2]
        s=0 if branch=='double' else sign*p[2]
        i,j=np.argmin(u),np.argmax(u)
        R=.5-u[i]*(1-z)-u[j]*z
        abc=[s*R+c*R**2,s+2*c*R,c]
        dR=np.array([s+2*c*R,2*c,0])
        J[:,i]-=dR*(1-z)
        J[:,j]-=dR*z
        J[:,n]=(u[i]-u[j])*dR
        J[:,n+1]=[R**2,2*R,1]
        if branch!='double': J[:,n+2]=sign*np.array([R,1,0])
        return np.array(abc),J
    return sign*np.array(abc),sign*J

class Model:
    def __init__(self,ns,theta,obs,sigma,corr,branch):
        self.ns,self.theta,self.obs,self.sigma=ns,theta,obs,sigma
        self.corr,self.branch=corr,branch
        self.t=.5*np.log(ns[:,None]/ns[-1])
        self.tau=self.t-self.t[0]
        self.n=n=len(theta)
        self.m=m=2 if branch=="double" else 3
        self.Dmin=-(2*np.pi/float(self.t[0,0]))**2
        self.C={"zero":np.empty((n,0)),"linear":np.stack([np.ones(n),2*(theta-theta[0])/(theta[-1]-theta[0])-1],axis=1),
                "free":np.eye(n)}[corr]
        k=self.C.shape[1]
        self.k=k
        if branch=="general": lo,hi=-LIMIT,LIMIT
        elif branch.startswith("global"): lo,hi=[EPS,EPS,-1],[1,20,2]
        elif branch.startswith("physical"): lo,hi=[0,0,0],[3,3,20]
        else: lo,hi=[1e-5,-20,0][:m],[1-1e-5,20,6][:m]
        self.lb=np.r_[np.zeros(n),lo,np.full(k,-.75),[.1] if k else []]
        self.ub=np.r_[np.ones(n),hi,np.full(k,.75),[6] if k else []]
        self.I=np.eye(len(self.lb))
        self.names=[f'u{i+1}' for i in range(n)]+{
            "general":['a','b','c'],"global":['d','h','v'],"physical":['f','g','w'],
            "root":['z','c','abs_s'],"double":['z','c']}[branch.rstrip('+-')]+[f'A{i+1}' for i in range(k)]+(['omega'] if k else [])
        self.cache=None

    def start(self,j):
        omega=[.3,1.5,4][j]
        if self.k:
            A=np.linalg.lstsq(self.C,(self.obs[0]-self.obs[-1])*(j*.5),rcond=None)[0]
            A=np.clip(A,-.7,.7)
            u=self.obs[-1]-(self.C@A)*np.exp(omega*self.t[0,0])
            tail=np.r_[A,omega]
        else:
            u=self.obs[-1]
            tail=[]
        p={
          "general":[[0,0,0],[-.02,.15,.2],[.02,-.15,-.2]],
          "global":[[.0001,.001,.5],[.015,.4,.3],[.04,.2,.7]],
          "physical":[[.01,.01,.0004],[.2,.1,.15],[.15,.25,.04]],
          "root":[[.5,0,.02],[.25,.2,.3],[.75,-.2,.5]],
          "double":[[.5,.01],[.25,.2],[.75,-.2]]}[self.branch.rstrip("+-")][j]
        return np.r_[np.clip(u,.01,.99),p,tail]

    def evaluate(self,x):
        if self.cache is not None and np.array_equal(x,self.cache[0]): return self.cache[1]
        n,m=self.n,self.m
        u=x[:n]
        abc,partial=quadratic(self.branch,u,x[n:n+m])
        J=np.zeros((3,x.size))
        J[:,:n+m]=partial
        a,b,c=abc
        D=b*b-4*a*c
        H,S,Hp,Sp=hyper(D,self.t)
        y=u-.5
        G=a+b*y/2
        K=c*y+b/2
        top=H*y+S*G
        den=H-S*K
        safe_den=np.maximum(den,1e-5)
        z=top/safe_den
        latent=z+.5
        latent[-1]=u  # t=0, exact initial value even if u is very small
        W=J[1]*(2*b)-J[0]*(4*c)-J[2]*(4*a)
        Jtop=(Hp*y+Sp*G)[...,None]*W+S[...,None]*(J[0]+.5*y[:,None]*J[1])+(H+b*S/2)[...,None]*self.I[:n]
        Jden=(Hp-Sp*K)[...,None]*W-S[...,None]*(.5*J[1]+y[:,None]*J[2]+c*self.I[:n])
        Jlatent=(Jtop-(z*(den>1e-5))[...,None]*Jden)/safe_den[...,None]
        if self.k:
            amp=self.C@x[n+m:-1]
            scale=np.exp(-x[-1]*self.tau)
            correction=scale*amp
            pred=latent+correction
            Jpred=Jlatent.copy()
            Jpred[:,:,n+m:-1]=scale[...,None]*self.C
            Jpred[:,:,-1]=-self.tau*correction
        else:
            amp=np.zeros(n)
            pred,Jpred=latent,Jlatent
        raw=(pred-self.obs)/self.sigma
        N=raw.size
        res=np.zeros(4*N+4)
        jac=np.zeros((4*N+4,x.size))
        res[:N]=raw.ravel()
        jac[:N]=(Jpred/self.sigma[...,None]).reshape(N,-1)
        # Numerical safeguards inactive at fully feasible solutions.
        for index,arr,darr,lo,hi in ((1,den,Jden,1e-5,np.inf),(2,latent,Jlatent,EPS,1-EPS),(3,pred,Jpred,EPS,1-EPS)):
            if arr.min()<lo or arr.max()>hi:
                sl=slice(index*N,(index+1)*N)
                err=(arr-np.clip(arr,lo,hi)).ravel()
                res[sl]=1e4*err
                jac[sl]=(1e4*(err!=0)[:,None])*darr.reshape(N,-1)
        if D<self.Dmin+1e-5:
            res[-4]=1e4*(D-self.Dmin-1e-5)
            jac[-4]=1e4*W
        if np.any(np.abs(abc)>LIMIT):
            err=abc-np.clip(abc,-LIMIT,LIMIT)
            res[-3:]=1e4*err
            jac[-3:]=1e4*(err!=0)[:,None]*J
        record=dict(res=res,jac=jac,abc=abc,Jabc=J,D=D,latent=latent,pred=pred,amp=amp,raw=raw,den=den)
        self.cache=(x.copy(),record)
        return record

    def residual(self,x): return self.evaluate(x)['res']
    def jacobian(self,x): return self.evaluate(x)['jac']

