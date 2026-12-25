"""Common bare critical coupling from archived, non-interpolated SO5 ED spectra.
Read only fixed scan and ground-state tables. Profile linear nuisance parameters analytically.
"""
import csv,sys,json,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
from analyze import table,SRC
raw=SRC/'fixed.csv'; ground=D.parents[1]/'ED.csv'
def save(name,rows):
    with (D/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for a in rows for k in a)))
        w.writeheader();w.writerows(rows)
NAMES=['s','phi','t','T','Pphi','curlJ','Zphi','R','logm2']
def load():
    L=[]
    gs={(int(a['N']),float(a['g'])):a for a in table(ground)}
    for a in table(raw):
        n,g=int(a['N']),float(a['g'])
        if not .5<=g<=2:continue
        s,phi,t,T,p,j,pp=[float(a[k]) for k in ('S','phi','t','stress','dphi','curlJ','ddphi')]
        b=gs[n,g]
        R=float(b['R'])
        assert abs(1-float(b['S1'])/float(b['S0'])-R)<2e-12
        if a['dphi_gap']:assert abs(float(a['dphi_gap'])-p+phi)<1e-10
        L.append([n,g,s,phi,t,T-3,p-phi-1,j-3,pp-2*p+phi,R,np.log(float(b["S0"])*5)])
    L=np.array(sorted(L))
    assert L.shape==(128,11) and len(set(map(tuple,L[:,:2])))==128
    return L[:,0].astype(int),L[:,1],L[:,2:]
N,g,Y=load()
sets={'all':list(range(9)),'stat':[7,8],'full':list(range(8)),'spec':list(range(7)),'ground':[7],'anchors':[3,4,5,6],
      'noZ':[0,1,2,3,4,5,7],'noJ':[0,1,2,3,4,6,7],'noT':[0,1,2,4,5,6,7],
      'basic':[0,1,2,3,7],'primary':[0,1,2,3],'low':[0,1,2,7]}
def CFT(ds,dp):
    C=ds*(ds-3)
    # v_phi, j are unnormalized responses to the singlet. s,t,T,R have free normalized responses.
    B=np.zeros((9,6));B[[0,2,3,7],np.arange(4)]=1
    B[1,4:]=[1,-dp/2]
    B[4,4:]=[C/(6*dp),-.5]
    B[5,5]=C/4-.5
    B[6,4]=C*(C-10)/(60*dp*(1+dp))
    return B

def rms(x):return np.sqrt(np.mean(x*x))
def fit(label='trial',group='full',lo=7,hi=12,a=.7,b=1.3,order=2,irr='cross',
        p=1.,gc=None,curv=False,cpt=True,shift=0,holdg=(),omitn=(),norm='equal',qfix=None,coord='g',
        starts=None,Yobs=Y,domain=(.1,2.)):
    chan=np.array(sets[group])
    use=(N>=lo)&(N<=hi)&(g>=a)&(g<=b)&~np.isin(g,holdg)&~np.isin(N,omitn)
    valid=~use&(N>=lo)&(N<=12)&(g>=a)&(g<=b)
    y=Yobs[:,chan]
    w=np.ones(len(chan))
    if norm=='sd': w=.05/np.std(y[use],axis=0)
    if norm=='R5':w[chan==7]=5
    if norm=='R10':w[chan==7]=10
    if norm=='ground10':w[chan>=7]=10
    if norm=='ground50':w[chan>=7]=50
    x=(N-shift)/(10-shift)
    args={}
    if gc is None:args['gc']=domain
    if qfix is None:args['q']=(.0001,1.2499)
    if 1 in chan or 8 in chan:args['phi']=(.500001,1.8)
    if 2 in chan:args['t']=(.500001,3.5)
    if p is None:args['p']=(.3,2.)
    if curv:args['r']=(-.7,.7)
    bounds=np.array(list(args.values())).T
    def run(v,full=False):
        d=dict(zip(args,v))
        h=d.get('gc',gc);q=d.get('q',qfix);ds=3-2*q;dp=d.get('phi',.6);dt=d.get('t',1.4)
        omega=d.get('p',p);r=d.get('r',0.)
        z=g-h
        if coord=='log':z=h*np.log(g/h)
        if coord=='reciprocal':z=h*(1-h/g)
        if coord=='rational':z=(g-h)*(1+.75*(h-1))/(1+.75*(g-1))
        X=(z+r/x)*x**q
        I=x**(-omega)
        A=[X**k for k in range(2,order+1)]+[I]
        if irr in ('cross','quad'): A+=[I*X]
        if irr=='quad':A+=[I*X**2]
        if irr in ('bare','bare2'): A+=[I*(g-1)]
        if irr=='bare2':A+=[I*(g-1)**2]
        if irr=='two':A+=[I*X,I/x]
        if irr=='double':A+=[I*X,I/x,I*X/x]
        A=np.stack(A,axis=1)
        base=np.array([ds,dp,dt,0,0,0,0,0,0])[chan]
        # Project the data and X off each channel's higher-order and irrelevant columns.
        z=y[use]-base
        U=A[use]
        coef=np.linalg.lstsq(U,np.column_stack([z,X[use]]),rcond=None)[0]
        beta=coef[:,:-1];alpha=coef[:,-1]
        z0=z-U@beta;v0=X[use]-U@alpha
        B=CFT(ds,dp)[chan] if cpt else np.eye(len(chan))
        active=(chan<7)
        B=B[active];B=B[:,np.any(B!=0,axis=0)]
        amp=np.zeros(len(chan))
        if active.any():
            target=v0@z0[:,active]/(v0@v0)
            amp[active]=B@np.linalg.lstsq(w[active,None]*B,target*w[active],rcond=None)[0]
        co=beta-alpha[:,None]*amp
        pred=base+X[:,None]*amp+A@co
        ac={}
        for jj in [7,8]:
            if jj in chan:
                j0=np.flatnonzero(chan==jj)[0]
                rcols=np.column_stack([np.ones(len(N)),X,A])
                offset=np.zeros(len(N)) if jj==7 else -dp*np.log(x)
                ac[jj]=np.linalg.lstsq(rcols[use],y[use,j0]-offset[use],rcond=None)[0]
                pred[:,j0]=rcols@ac[jj]+offset
        if not full:return ((pred[use]-y[use])*w).ravel()
        result=dict(gc=h,ds=ds,q=q,p=omega,r=r,phi=d.get('phi',''),t=d.get('t',''),
                    g0_12=h-r/x[-1] if coord=='g' else '',cond=np.linalg.cond(np.column_stack([X[use],U])))
        if 7 in chan:result['Rc']=ac[7][0]
        for k,j in enumerate(chan):
            result[NAMES[j]+'_rms']=rms(pred[use,k]-y[use,k])
            result[NAMES[j]+'_A']=ac[j][1] if j>=7 else amp[k]
        if full:
            for j,k in enumerate(chan):
                xx=co[:,j] if k<7 else ac[k][2:]
                for i,zcoef in enumerate(xx):result[NAMES[k]+'_b'+str(i)]=zcoef
                if k>=7:result[NAMES[k]+'_offset']=ac[k][0]
        return pred,result
    if starts is None:starts=[(.75,.15,.56,1.35,.75,0.),(1.25,.39,.62,1.55,1.3,0.),(1.,.72,.8,1.6,1.75,.15)]
    sols=[];attempts=[]
    for st in starts:
        z=dict(zip(('gc','q','phi','t','p','r'),st))
        init=np.array([z[k] for k in args])
        if not args:
            pred,res=run([],True)
            return res,pred
        op=least_squares(run,np.clip(init,*bounds),bounds=bounds,xtol=1e-10,ftol=3e-11,gtol=5e-13,max_nfev=520)
        attempts.append(dict(label=label,initial=str(st),cost=op.cost,ok=op.success,steps=op.nfev,status=op.status,**dict(zip(args,op.x))))
        if op.success:sols.append(op)
    if not sols:raise ValueError((label,attempts))
    opt=min(sols,key=lambda op:op.cost)
    pred,res=run(opt.x,True)
    check=run(opt.x)
    err=pred-y
    assert abs(np.sum(check**2)-2*opt.cost)<1e-10
    edge=[k for k,v in zip(args,opt.x) if min(abs(t-v) for t in args[k])<1e-5]
    sm=dict(label=label,group=group,coord=coord,lo=lo,hi=hi,gmin=a,gmax=b,holdg=str(holdg),omitn=str(omitn),
        order=order,irr=irr,pfix=p,gfix=gc,curv=curv,cpt=cpt,shift=shift,norm=norm,qfix=qfix,
        nrow=use.sum(),nobs=check.size,bound=','.join(edge),train=rms(err[use]),weighted=rms(check),
        test=rms(err[valid]) if valid.any() else '',cost=opt.cost,**res)
    return sm,attempts,dict(pred=pred,err=err,use=use,valid=valid,chan=chan,theta=opt.x,run=run)

