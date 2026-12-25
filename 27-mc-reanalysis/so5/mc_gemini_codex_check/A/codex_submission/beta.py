"""Direct two-stage beta extraction. The 6th solve is retained in addition to 6 updates."""
from common import *
from scipy.stats import chi2
from itertools import product
from math import sqrt

def wls(A,v,s):
    a,b=A/s[:,None],v/s
    U,d,Vt=np.linalg.svd(a,full_matrices=False)
    x=(Vt.T/d)@(U.T@b)
    cov=(Vt.T/d**2)@Vt
    chi=np.sum(((v-A@x)/s)**2)
    nu=len(v)-len(x)
    return x,cov,chi,nu,sqrt(max(1.,chi/nu))
def two_stage():
    arows,brows,itrows=[],[],[]
    for p,idx in product(range(5),[2,3]):
        head=dict(panel=labels[p],Nmin=N[idx])
        sizes=N[idx:]
        first=np.column_stack([np.ones(len(sizes)),.5*np.log(sizes)])
        means,halferr,slopes,betaerr,factors=[],[],[],[],[]
        for j in range(16):
            gs,es=g[p,idx:,j],sigma[p,idx:,j]
            a,A,chi,nu,f=wls(first,np.log(gs),es/gs)
            u,du=(gs[0]+gs[-1])/2,np.hypot(es[0],es[-1])/2
            z,dz=u*a[1],u*sqrt(A[1,1])
            arows.append(dict(**head,j=j+1,intercept=a[0],slope=a[1],u=u,sigma_u=du,beta=z,sigma_beta=dz,
                              chi2=chi,nu=nu,p=chi2.sf(chi,nu),Birge1=f))
            means.append(u); halferr.append(du); slopes.append(z); betaerr.append(dz); factors.append(f)
        u,du,z,s0,f1=map(np.array,[means,halferr,slopes,betaerr,factors])
        B=np.column_stack([u,u*u,u**3])
        for improved in [False,True]:
            err=s0*f1 if improved else s0
            for solve in range(1,8 if improved else 2):
                c,V,chi,n2,f2=wls(B,z,err)
                tag='raw' if not improved else ('improved_6solves' if solve==6 else 'improved_6updates')
                itrows.append(dict(**head,kind='improved' if improved else 'raw',solve=solve,
                                   c1=c[0],c2=c[1],c3=c[2],chi2=chi,err=json.dumps(err.tolist())))
                if solve>=6 or not improved:
                    cov=V*(f2**2 if improved else 1.)
                    a,b,h=c
                    D=b*b-4*a*h
                    grad=np.array([-4*h,2*b,-4*a])
                    sd=np.sqrt(grad@cov@grad)
                    root=np.roots(c[::-1])
                    rr=sorted(root,key=lambda w:(w.real,w.imag))
                    brows.append(dict(**head,mode=tag,c1=a,c2=b,c3=h,
                        se1=np.sqrt(cov[0,0]),se2=np.sqrt(cov[1,1]),se3=np.sqrt(cov[2,2]),
                        D=D,sd_D=sd,D_over_sd=D/sd,r1=rr[0].real,im1=rr[0].imag,r2=rr[1].real,im2=rr[1].imag,
                        umin=u.min(),umax=u.max(),n_in=sum(np.isreal(w) and u.min()<=w.real<=u.max() for w in rr),
                        chi2=chi,nu=n2,p=chi2.sf(chi,n2),Birge2=f2,cov=json.dumps(cov.tolist())))
                err=np.hypot(s0*f1,(c[0]+2*c[1]*u+3*c[2]*u*u)*du)
    csvfile('beta_stage1.csv',arows)
    csvfile('beta_stage2.csv',brows)
    csvfile('beta_iterations.csv',itrows)
if __name__=='__main__':
    two_stage()
