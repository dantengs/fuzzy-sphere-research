"""Definitions and Jacobians for the frozen route B. Arrays are ordered N,j,(m)."""
import csv, zlib
from pathlib import Path
import numpy as np
from ode import evolve, grid_trajectories

Y=3-2.258388
PANEL=['fig2_a']+['figs1_r'+str(i) for i in range(4)]+['all_S1']
N=np.array([7,13,25,49,69,97,137,193])
TH=np.pi*np.r_[np.arange(1,16)/32,255/512]
GAMMA,GP=np.array([(7/8,3/8),(1,1/2),(1,7/12),(7/8,1/2),(7/8,3/8)]).T
QS=(np.sin(np.pi*GP/2)/np.sin(np.pi*GAMMA/2))**(2*.613735)
LOCAL=['boot_nofs','cfp_nofs_6p','nordic_nofs_6p','boot_fs_in','boot_fs_out',
       'boot_fs_any','cfp_fs_8p','nordic_fs_8p','cfp_fs_10p']
GLOBAL=['ode_nofs_boot4','ode_nofs_cfp4','ode_fs_cub_boot','ode_fs_cub_cfp',
        'ode_fs_qrt_boot_in','ode_fs_qrt_boot_out','ode_fs_qrt_boot_any','ode_fs_qrt_cfp']
JOINT=['j_boot_nofs','j_cfp_nofs','j_boot_fs_in','j_boot_fs_out','j_boot_fs_any',
       'j_cfp_fs_strict','j_nordic_fs']
TASK={'local':LOCAL,'global':GLOBAL,'joint9':JOINT,'joint6':JOINT}


def data():
    q = np.full((8,16,5,2),np.nan)
    with open('points.csv', newline='') as f:
        for row in csv.DictReader(f):
            i = list(N).index(int(row['N']))
            j = int(row['j'])-1
            m = PANEL.index(row['panel'])
            assert np.isnan(q[i,j,m,0])
            q[i,j,m,:]=float(row['Q']),float(row['sigma'])
    assert np.all(np.isfinite(q)) and np.all(q>0.)
    return q[:,:,:,0],q[:,:,:,1]


def correlations(Q,E):
    x=2*(TH-TH.min())/np.ptp(TH)-1
    design=np.polynomial.chebyshev.chebvander(x,4)
    Z=np.empty((6,16,4))
    for i in range(6):
        for m in range(4):
            y=Q[i+2,:,m+1]
            err=E[i+2,:,m+1]
            b=np.linalg.lstsq(design/err[:,None],y/err,rcond=None)[0]
            Z[i,:,m]=(y-design@b)/err
    Z=Z.reshape(-1,4)
    Z=(Z-Z.mean(axis=0))/Z.std(axis=0)
    S=Z.T@Z/96.
    A=Z[:,:,None]*Z[:,None,:]
    lam=np.clip(((A-S)**2).sum()/(96*66*((S-np.eye(4))**2).sum()),.05,1.)
    R=(1-lam)*S+lam*np.eye(4)
    return R,S,float(lam),Z


class Fit:
    def __init__(self,block,panel,nmin,model,Q,E,R):
        self.block,self.panel,self.nmin,self.model=block,panel,nmin,model
        self.global_fit=(block=='global')
        self.joint=block.startswith('joint')
        self.real='boot' in model
        self.fs='nofs' not in model
        self.small=model.endswith('_8p')
        self.quartic=self.global_fit and 'cub' not in model
        self.nordic='nordic' in model
        m=PANEL.index(panel)
        self.r=1-QS[4 if self.joint else m]
        na={'global':16,'local':9,'joint9':9,'joint6':6}[block]
        self.na=na
        self.N=N[N>=nmin]
        self.x=TH[-na:]-TH[-1]
        self.t=0.5*np.log(self.N/193.)
        self.times=np.ascontiguousarray(self.t[::-1])
        self.T=self.t[:,None]
        self.design=np.stack((np.ones(na),self.x,self.x**2),axis=-1)[:,int(self.small):]
        self.np0=self.design.shape[-1]
        if self.joint:
            self.target=Q[N>=nmin,-na:,1:]
            self.sigma=E[N>=nmin,-na:,1:]
            self.whiten=np.linalg.inv(np.linalg.cholesky(R))
        else:
            self.target=1-Q[N>=nmin,-na:,m]
            self.sigma=E[N>=nmin,-na:,m]
        self.bounds={}
        self.set_bounds()
        self.names=list(self.bounds)
        self.ind={name:i for i,name in enumerate(self.names)}
        self.lo,self.hi=np.array(list(self.bounds.values()),float).T.copy()
        self.k=len(self.names)
        self.n=self.target.size
        self.seed=[743821,m,nmin,na,zlib.crc32(model.encode())]
        self.rng=np.random.default_rng(np.random.SeedSequence(self.seed))
        self.last=None
        self.invalid=0
        self.BAD=(np.full(self.n,1.e8),np.zeros((self.n,self.k)))
        if self.joint:
            assert self.k==11+5*(not self.real)+9*self.fs

    def set_bounds(self):
        b=self.bounds
        if self.global_fit:
            for j in range(1,17):
                lo=.001
                hi=.9
                if self.model.endswith('_in') and j==16:
                    lo=self.r+.0005
                if self.model.endswith('_out'):
                    hi=self.r-.001
                b['U'+str(j)]=[lo,hi]
            if self.real:
                b['b1']=[-8,8]
                if self.quartic:
                    b['b2']=[-15,15]
            else:
                b.update(g0=[.15,.65],gi=[.04,.6],k0=[.05,40])
                if self.quartic:
                    b['s']=[-.85,.85]
            self.beta_end=len(b)
        else:
            if not self.small:
                b['p0']=[-.45,.35] if self.real else [-.35,.35]
                if self.model.endswith('_in'):
                    b['p0']=[0,.35]
                if self.model.endswith('_out'):
                    b['p0']=[-.45,-.002]
            b.update(p1=[-1.5,.5],p2=[-2.5,2.5])
            if self.real:
                b['h']=[-3,3]
            else:
                b.update(b=[.008,.35 if self.joint else .4],kappa=[0. if self.nordic else .05,25])
                if not self.joint:
                    b['g0']=[.15,.65]
        if self.fs:
            b['omega']=[1,4]
        self.linear_start=len(b)
        if self.joint:
            if not self.real:
                for m in range(4):
                    b['q'+str(m)]=[.2,.95]
            for m in range(3):
                b['a'+str(m)]=[.1,3]
            for m in range(4):
                b['d'+str(m)]=[-8,8]
            if self.fs:
                for m in range(4):
                    b['C'+str(m)]=[-.6,.6]
                for m in range(4):
                    b['D'+str(m)]=[-2,2]
        elif self.fs:
            b['c0']=[-.4,.4] if self.global_fit else [-.5,.5]
            b['c1']=[-1.5,1.5]
            if not self.small:
                b['c2']=[-2,2]

    def coeff(self,w):
        # Polynomial coefficients and their derivatives wrt shape parameters.
        b=w[16:self.beta_end]
        I=np.eye(len(b))
        r=self.r
        if self.real:
            b1,db1=b[0],I[0]
            b2,db2=(b[1],I[1]) if self.quartic else (0.,0.*I[0])
            u=Y/r-b1*r+b2*r*r
            v=b1-2*b2*r
            du=-r*db1+r*r*db2
            dv=db1-2*r*db2
            c=[0.,-r*u,u-r*v,v-r*b2,b2]
            dc=[0.*db1,-r*du,du-r*dv,dv-r*db2,db2]
        else:
            a,d,k=b[:3]
            da,dd,dk=I[:3]
            s,ds=(b[3],I[3]) if self.quartic else (0.,0.*I[0])
            scale=max(a,.9-a)
            B=s/scale
            dB=(ds-B*(1 if a>=.45 else -1)*da)/scale
            A=1-a*B
            dA=-a*dB-B*da
            u=a*a+d*d
            du=2*a*da+2*d*dd
            v=np.array([0.,u*A,u*B-2*a*A,A-2*a*B,B])
            dv=np.array([da*0,du*A+u*dA,du*B+u*dB-2*da*A-2*a*dA,
                         dA-2*da*B-2*a*dB,dB])
            c=-k*v
            dc=-k*dv-v[:,None]*dk
        return np.asarray(c),np.asarray(dc)

    def full(self,w,steps):
        idx=self.ind
        u=w[:16]
        c,dc=self.coeff(w)
        states,ok=evolve(u,self.times,c,0.,steps)
        if not ok:
            return None
        states=states[::-1]
        values=states[:,:,0]
        J=np.zeros(values.shape+(self.k,))
        angles=np.arange(16)
        J[:,angles,angles]=states[:,:,1]
        J[:,:,16:self.beta_end]=states[:,:,2:]@dc
        fs=np.zeros_like(values)
        if self.fs:
            C=w[-3:]
            mult=np.exp(-self.T*w[idx['omega']])
            fs=mult*(C[0]+C[1]*u+C[2]*u*u)
            J[:,angles,angles]+=mult*(C[1]+2*C[2]*u)
            J[:,:,idx['omega']]=-self.T*fs
            J[:,:,-3:]=mult[:,:,None]*np.stack([np.ones(16),u,u*u],axis=-1)
        return values+fs,J,values,fs,1.

    def near(self,w):
        idx=self.ind
        T=self.T
        p=self.design@w[:self.np0]
        J=np.zeros((len(self.N),self.na,self.k))
        if self.real:
            E=np.exp(Y*T)
            A=np.expm1(Y*T)/Y
            H=1-w[idx['h']]*p*A
            if H.min()<1.e-9:
                return None
            z=p*E/H
            dp=E/(H*H)
            J[:,:,idx['h']]=z*p*A/H
        else:
            b,k=w[idx['b']],w[idx['kappa']]
            w2=b*k
            freq=np.sqrt(w2)
            if np.arctan(p.max()*np.sqrt(k/b))-freq*self.t[0]>=np.pi/2-1.e-9:
                return None
            C=np.cos(freq*T)
            F=np.sin(freq*T)/freq if freq>1e-5 else T*(1-w2*T*T/6)
            dC=-T*F/2
            dF=(T*C-F)/(2*w2) if w2>1.e-6 else -T**3/6+w2*T**5/60
            H=C+p*k*F
            if H.min()<1.e-9:
                return None
            z=(p*C-b*F)/H
            dp=1/(H*H)
            dz=(p*dC-b*dF-z*(dC+p*k*dF))/H
            J[:,:,idx['b']]=k*dz-F/H
            J[:,:,idx['kappa']]=b*dz-z*p*F/H
        fs=np.zeros_like(z)
        if self.fs:
            M=np.exp(-T*w[idx['omega']])
        if not self.joint:
            if self.real:
                center=self.r
            else:
                center=w[idx['g0']]
                J[:,:,idx['g0']]=1.
            if self.fs:
                fs=M*(w[idx['c0']]+w[idx['c1']]*self.x)
                J[:,:,idx['c0']]=M
                J[:,:,idx['c1']]=M*self.x
                if not self.small:
                    fs+=M*w[idx['c2']]*p
                    dp=dp+M*w[idx['c2']]
                    J[:,:,idx['c2']]=M*p
                J[:,:,idx['omega']]=-T*fs
            J[:,:,:self.np0]=dp[:,:,None]*self.design
            return center+z+fs,J,z,fs,H.min()
        J[:,:,:self.np0]=dp[:,:,None]*self.design
        q=QS[1:] if self.real else w[idx['q0']:idx['q0']+4]
        a=np.empty(4)
        a[:3]=w[idx['a0']:idx['a0']+3]
        a[3]=1.
        d=w[idx['d0']:idx['d0']+4]
        Z=z[:,:,None]
        pred=q-Z*a+d*Z*Z
        J=J[:,:,None,:]*(-a+2*d*Z)[:,:,:,None]
        m=np.arange(4)
        if not self.real:
            J[:,:,m,idx['q0']+m]=1.
        J[:,:,m[:3],idx['a0']+m[:3]]=-Z
        J[:,:,m,idx['d0']+m]=Z*Z
        fs=np.zeros_like(pred)
        if self.fs:
            fs=M[:,:,None]*(w[-8:-4]+self.x[:,None]*w[-4:])
            J[:,:,:,idx['omega']]=-T[:,:,None]*fs
            J[:,:,m,idx['C0']+m]=M[:,:,None]
            J[:,:,m,idx['D0']+m]=(M*self.x)[:,:,None]
        return pred+fs,J,z,fs,H.min()

    def pack(self,pred,J):
        residual=(pred-self.target)/self.sigma
        jac=J/self.sigma[...,None]
        if self.joint:
            residual=residual@self.whiten.T
            jac=self.whiten@jac
        return residual.ravel(),jac.reshape(-1,self.k)

    def eval(self,w):
        if self.last is not None and np.array_equal(w,self.last):
            return self.cached
        self.last=w.copy()
        out=self.full(w,24) if self.global_fit else self.near(w)
        if out is None:
            self.invalid+=1
            self.cached=self.BAD
        else:
            self.cached=self.pack(out[0],out[1])
        return self.cached

    def fun(self,w):
        return self.eval(w)[0]

    def jac(self,w):
        return self.eval(w)[1]

