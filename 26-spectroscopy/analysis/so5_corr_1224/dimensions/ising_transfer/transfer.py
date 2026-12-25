"""Re-use the SO5 input audit in ../multi.py. Extend Ising diagonal CPT to SO5 towers."""
from pathlib import Path
import csv,sys,json,hashlib
import numpy as np
from scipy.optimize import least_squares
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
from multi import (read, ROOT, R1, SRC, HASH, NN, GG, TUNED, OBS, OPE, ALTERNATE,
                   TRANSPORT, G, FIELDS, training_h)
from shared import AUDIT
names='s phi t phi1 phi22 phi20 s1 t1 phi31 phi33 t20 s20'.split()
idx=np.array([0,1,2,1,1,1,0,2,1,1,2,0])
lev=np.array([0,0,0,1,2,2,1,1,3,3,2,2])
def save(name,records):
    with (D/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in records for k in r)))
        writer.writeheader();writer.writerows(records)

def get_data():
    t7=read(R1/'T7_levels_revised.csv')
    Y=np.full((len(NN),len(names)),np.nan)
    Y[:,:3]=OBS[:,:3]
    Y[:,[6,3,7]]=OBS[:,4:7]+1+Y[:,:3]
    Y[:,4]=OBS[:,11]+2*Y[:,3]-Y[:,1]
    log=[]
    for i in np.flatnonzero(TUNED):
        n=NN[i]
        raw=read(AUDIT/f'N{n:02}/unified/levels_dedup.csv')
        for j,L in enumerate((1,2,0,1,1,1,3,0,0),3):
            p=('T0002','T0041','T0085')[idx[j]]
            r,=[a for a in t7 if int(a['N'])==n and a['parent_track']==p and float(a['parent_level'])==lev[j] and int(a['L'])==L]
            assert r['revised_class']=='descendant' and r['guarded']=='True'
            v=float(r['Delta'])
            if np.isfinite(Y[i,j]): assert abs(Y[i,j]-v)<1e-9
            candidates=sorted(float(b['Delta']) for b in raw if all(float(b[k])==float(r[k]) for k in ('C2','L','P')))
            order=np.argmin(abs(np.asarray(candidates)-v))
            assert abs(candidates[order]-v)<1e-10
            Y[i,j]=v
            log.append(dict(N=n,g=GG[i],name=names[j],track=p,level=lev[j],L=L,C2=r['C2'],P=r['P'],rank=order+1,
                       weight=r['parent_weight'],gate=r['gate_band'],Delta=v,raw_delta=candidates[order]))
    return Y,log
Y,log=get_data()
efm={a['OPE_basis']:a for a in read(ROOT/'SO5DQCP/compare_L23_navigator_20261009/efm_ope_component_changes.csv')
     if a['baseline']=='L19_Gt4' and a['representation']=='S' and a['spin']=='6' and a['new_root_index']=='1'}
assert len(efm)==3 and all(a['L23_rank_warning']=='False' for a in efm.values())
def factors(v,h,l):
    L=l*(l+1); c=h*(h-3)+L;q=L*(h-1)*(h-2)
    return np.array([np.ones_like(c),1+c/(6*v),
        1+(c*c+c*(8*v-2)-4*q)/(12*v*(2*v-1)),
        1+(c*c+10*c*(2*v+1)+2*q)/(60*v*(v+1)),
        1+(c**3+c*c*(22*v+6)+20*c*(6*v*v+2*v-1)-4*q*(c+14*v+8))/(120*v*(v+1)*(2*v-1)),
        1+(c**3+c*c*(42*v+46)+140*c*(3*v*v+6*v+2)+2*q*(3*c+42*v+44))/(840*v*(v+1)*(v+2))])
def rms(a):
    return np.sqrt(np.mean(a*a))
def mask(w):
    return TUNED | ((GG>=w[0])&(GG<=w[1]))
def settings(hi,mode,six):
    o=OPE.copy()
    o[-1,3]=o[-2,3] # N=12 test only
    if mode=='extrap':o[-1,3]=2*o[-2,3]-o[-3,3]
    if mode=='constant':o[:]=o[hi-5]
    if mode=='extraConst':o[:,1:]=o[hi-5,1:]
    if mode=='alternate':o[:,0,1:]=[[a['phi_alt'],a['t_alt']] for a in ALTERNATE]
    if mode in TRANSPORT:o[:,0]=TRANSPORT[mode][:,:3]
    hs=training_h(hi)
    if six:
        col='old_amplitude' if six=='L19' else 'new_raw_amplitude'
        direction=np.array([float(efm[k][col]) for k in ('ssO','vvO','ttO')])
        direction*=np.sign(direction[0])
        h6=float(efm['vvO']['old_delta' if six=='L19' else 'new_delta'])
        if isinstance(six,float):h6=six
        hs=np.r_[hs,h6]
        o=np.concatenate([o,np.tile(direction[None,None,:],(8,1,1))],axis=1)
    return o[NN-5],hs

def solve(label,lo=7,hi=11,w=(.9,1),ops=(1,3,2),box=True,first=False,curv=True,mode='byN',
          six=None,slopes=False,gc0=None,shift=0,drop=None,fixedonly=False,freepower=None,
          Y0=Y,starts=((2.5,.56,1.35),(1.7,.7,1.),(2.93,.515,1.5)),bound=3.):
    assert hi<=11
    o,hs=settings(hi,mode,six)
    tr=mask(w)&(NN>=lo)&(NN<=hi)
    if drop:tr&=NN!=drop
    if fixedonly:tr&=~TUNED
    use=np.array([True]*5+[box,first,first]+[False]*4)
    u=np.isfinite(Y0)&use
    fit=u&tr[:,None]
    y=np.where(u,Y0,0)
    yn=(y*y).sum(axis=1)
    assert np.min(yn)>0
    x=(NN-shift)/(11-shift)
    z=(GG-.95)/.1
    fields=(0,)+ops+((4,) if six else ())
    def run(d,full=False):
        h=np.r_[d[0],hs]
        l=np.array([0,0,2,4,6][:len(h)])
        v=d[idx]+lev
        F=np.array([factors(di,h,l) for di in d])
        A=F[idx,[0,0,0,1,3,2,1,1,4,5,2,2]]
        M={'offset':np.broadcast_to(v,y.shape)}
        for j in fields:
            a=FIELDS[j] if j<4 else 'C6'
            power=(3-h[j])/2 if j or freepower is None else freepower
            B=A[:,j]*o[:,j,idx]*x[:,None]**power
            if j==0:
                if gc0 is None:M['a']=B
                M['b']=B*(z if gc0 is None else (GG-gc0)/.1)[:,None]
                if curv:M['c']=B/x[:,None]
            elif j==4 and isinstance(six,float):
                for k in range(3):M[a+str(k)]=A[:,j]*(idx==k)*x[:,None]**power
            else:
                M[a]=B
                if slopes:M[a+'_g']=B*z[:,None]
        mat=np.stack(list(M.values()),axis=2)
        scale=np.einsum('ij,ijk->ik',y,mat)/yn[:,None]
        H=(mat-y[:,:,None]*scale[:,None,:])[fit]
        c,_,rank,sv=np.linalg.lstsq(H[:,1:],-H[:,0],rcond=None)
        res=H[:,0]+H[:,1:]@c
        if not full:return res
        coeff=dict(zip(list(M)[1:],c))
        pred=mat@np.r_[1,c]
        alpha=scale@np.r_[1,c]
        return pred,alpha,coeff,rank,sv,res
    attempts=[];opts=[]
    for initial in starts:
        out=least_squares(run,initial,bounds=(.500001,bound),xtol=3e-11,ftol=1e-12,gtol=1e-11)
        attempts.append(dict(label=label,initial=str(initial),s=out.x[0],phi=out.x[1],t=out.x[2],cost=out.cost,success=out.success,nfev=out.nfev))
        if out.success:opts.append(out)
    opt=min(opts,key=lambda a:a.cost)
    d=opt.x
    pred,scale,coeff,rank,sv,r=run(d,True)
    assert np.min(scale[tr])>0
    m=scale[:,None]*Y0
    err=pred-m
    np.testing.assert_allclose(err[fit],r,atol=2e-11)
    b=coeff['b']
    gc=gc0 if gc0 is not None else .95-.1*coeff['a']/b
    g0=gc-.1*coeff.get('c',0)/b/x
    if w[0]>w[1]:gc=np.nan;g0[:]=np.nan
    sm=dict(label=label,Nmin=lo,Nmax=hi,win=str(w),ops=str(ops),box=box,first=first,curv=curv,mode=mode,
            six=six,slopes=slopes,shift=shift,drop=drop,fixedonly=fixedonly,fixgc=gc0,freepower=freepower,
            bound=bound,rows=tr.sum(),obs=fit.sum(),p=len(coeff)+3,rank=rank,cond=sv[0]/sv[-1],
            s=d[0],phi=d[1],t=d[2],gc=gc,g0_11=g0[-11],g0_12=g0[-1],train=rms(r),**coeff)
    for key,test in [('common',TUNED&(NN>=7)&(NN<=11)),('in',TUNED&tr),('at11',TUNED&(NN==11)),('at12',TUNED&(NN==12))]:
        if not test.any():continue
        a=err[test]
        for suffix,ds in [('core',a[:,:5]),('phi20',a[:,5]),('first',a[:,6:8]),('hold',a[:,8:]),
                          ('third',a[:,8:10]),('split',a[:,8]-a[:,9]),('s20',a[:,11]),('t20',a[:,10])]:
            sm[key+'_'+suffix]=rms(ds)
    return sm,attempts,dict(pred=pred,m=m,alpha=scale,err=err,g0=g0,fit=fit,tr=tr,hs=hs)

