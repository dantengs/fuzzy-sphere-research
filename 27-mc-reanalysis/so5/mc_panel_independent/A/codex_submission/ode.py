"""RK4 with tangent equations, independent 0 -> t_i stepping; clipping is audited."""
from models import *
from numba import njit
@njit(cache=True)
def step_batch(U,times,ref,y,mc,b1,b2,k0,nstep):
    n=len(U)
    values=np.zeros((n*len(times),5))
    guard=np.zeros_like(values)
    K=np.zeros((4,5))
    a=np.zeros(5)
    y0=np.zeros(5)
    ymin=1.e20
    ymax=-1.e20
    for i in range(len(times)):
        h=times[i]/nstep
        for j in range(n):
            row=i*n+j
            y0[:]=0.
            y0[0]=U[j]
            y0[1]=1.
            for z in range(nstep):
                for stage in range(5):
                    for d in range(5):
                        if stage==0:
                            a[d]=y0[d]
                        elif stage==4:
                            a[d]=y0[d]+(h/6)*(K[0,d]+2*(K[1,d]+K[2,d])+K[3,d])
                        else:
                            a[d]=y0[d]+(h if stage==3 else h*.5)*K[stage-1,d]
                    u=a[0]
                    ymin=min(ymin,u)
                    ymax=max(ymax,u)
                    if u<-.3 or u>1.5:
                        u=max(-.3,min(u,1.5))
                        if abs(a[0]-u)>abs(guard[row,0]):
                            for d in range(5):guard[row,d]=a[d]
                            guard[row,0]-=u
                        a[0]=u
                        for d in range(1,5):a[d]=0.
                    if stage==4:
                        for d in range(5):y0[d]=a[d]
                        continue
                    if mc:
                        v=u-ref
                        f=y/ref+v*(b1+b2*v)
                        beta=u*v*f
                        J=(u+v)*f+u*v*(b1+2*b2*v)
                        d1=u*v*v
                        d2=u*v*v*v
                        d3=0.
                    else:
                        v=u-b1
                        f=v*v+b2*b2
                        beta=-k0*u*f
                        J=-k0*(f+2*u*v)
                        d1=2*k0*u*v
                        d2=-2*k0*u*b2
                        d3=-u*f
                    K[stage,0]=beta
                    K[stage,1]=J*a[1]
                    K[stage,2]=J*a[2]+d1
                    K[stage,3]=J*a[3]+d2
                    K[stage,4]=J*a[4]+d3
            for d in range(5):values[row,d]=y0[d]
    return values,guard,ymin,ymax

def make_global(task,names,steps=16):
    _,_,p,idx,m=task
    opt=tc(task)
    mc,fs=opt['mc'],opt['fs']
    B=np.tile(cheb,(len(N)-idx,1))
    tx=np.repeat(t[idx:],16)
    G,E=g[p,idx:].ravel(),sigma[p,idx:].ravel()
    def fun(a):
        U=cheb@a[:5]
        A,bar,mn,mx=step_batch(U,t[idx:],r[p],y,mc,a[5],a[6],0. if mc else a[7],steps)
        def jac(M):
            J=np.zeros((len(M),len(names)))
            J[:,:5]=M[:,1,None]*B
            if mc:J[:,5:7]=M[:,2:4]
            else:J[:,5:8]=M[:,2:5]
            return J
        J=jac(A)
        pred=A[:,0].copy()
        if fs:
            w=B@a[:5]
            c0,c1,c2,omega=a[-4:]
            F=np.exp(-tx*omega)
            f=F*(c0+c1*w+c2*w*w)
            pred+=f
            J[:,:5]+=(F*(c1+2*c2*w))[:,None]*B
            J[:,-4:]=np.column_stack([F,F*w,F*w*w,-tx*f])
        return (pred-G)/E,J/E[:,None],1e5*bar[:,0],1e5*jac(bar),dict(Gmin=mn,Gmax=mx)
    return fun

