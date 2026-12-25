"""Independent evaluator for the original unrounded parameter vectors.

Uses explicit unconstrained Riccati solutions. Checks each protection separately.
Reads only prior outputs unless given a new points.csv file.
"""
import os
for env in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[env]='1'
from pathlib import Path
import csv,json,hashlib
import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.linalg import solve_triangular

HERE=Path(__file__).resolve().parent
REF=HERE/'reference'
ROOT=HERE.parent
PANELS=['fig2_a']+[f'figs1_r{i}' for i in range(4)]
SIZES=np.array([7,13,25,49,69,97,137,193])
THETA=np.r_[np.arange(1,16)/32,255/512]*np.pi
TIME=np.log(SIZES/193)/2
NORM=lambda t:2*(t-t.min())/np.ptp(t)-1
PAIRS=np.array([[7/8,3/8],[1,1/2],[1,7/12],[7/8,1/2],[7/8,3/8]])
SINES=np.sin(PAIRS*np.pi/2)
RHO=SINES[:,1]/SINES[:,0]
YSTAR=3-2.258388
QSTAR=RHO**(2*.613735)

def records(filename):
    with open(filename,encoding='utf-8-sig',newline='') as fp:
        return list(csv.DictReader(fp))

def save(name,rows):
    with (HERE/name).open('w',encoding='utf8',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def data(route,filename=None):
    arr=np.full((2,5,8,16),np.nan)
    suffix='_'+route if filename is None else ''
    rows=records(REF/'matched_data.csv' if filename is None else filename)
    for row in rows:
        j=int(row['j'] if 'j' in row else row['angle_1_based'])
        n=int(row['N'])
        assert 1<=j<=16 and n in SIZES
        arr[:,PANELS.index(row['panel']),SIZES.tolist().index(n),j-1]=[float(row[k+suffix]) for k in ('Q','sigma')]
    assert len(rows)==640 and np.isfinite(arr).all() and arr.min()>0 and arr.max()<1
    return arr

def correlation(route,arr):
    """Use the weighted residual projector. The two smoothers differ."""
    T=chebvander(NORM(THETA),4 if route=='B' else 5)
    if route=='A':
        X=np.kron(chebvander(NORM(TIME[2:]),2),T)
    else:
        X=np.kron(np.eye(6),T)
    Z=[]
    for Q,s in arr[:,1:,2:].transpose(1,0,2,3):
        P=np.linalg.qr(X/s.reshape(-1,1),mode='reduced')[0]
        b=(Q/s).ravel()
        Z.append(b-P@(P.T@b))
    Z=np.stack(Z,axis=1)
    if route=='B':
        Z-=Z.mean(axis=0)
    Z/=np.sqrt((Z*Z).mean(axis=0))
    R=Z.T@Z/96
    shrink=.05
    if route=='B':
        b=np.linalg.norm(Z[:,:,None]*Z[:,None,:]-R)**2
        shrink=np.clip(b/(96*66*np.linalg.norm(R-np.eye(4))**2),.05,1)
    return R*(1-shrink)+np.eye(4)*shrink,shrink

def newkey(route,row):
    name=row['model']
    if route=='A' and row['block'] in ('global','local'):
        name+=f"({row['k']}p)"
    return route,row['block'],row['panel'],int(row['Nmin']),name

def prior():
    for name,h in json.loads((REF/'hashes.json').read_text()).items():
        assert hashlib.sha256((REF/name).read_bytes()).hexdigest()==h
    jobs={i:json.loads((REF/i/'solver_status.json').read_text()) for i in 'AB'}
    table={}
    for row in records(REF/'model_results.csv'):
        a,m,p,n,w,k=(row[f] for f in ('analyst','model','panel','N_min','angles','k'))
        item=jobs[a][int(row['job'])]['picked']
        if a=='A':item=item[m]
        block={'16':'global','9':'local','6':'joint6'}[w] if p!='all_S1' else 'joint'+w
        key=(a,block,p,int(n),m)
        assert key not in table and abs(item['chi2']-float(row['chi2']))<.00501
        assert int(row['dof'])+int(k)==int(row['n']) and item['status']>0
        table[key]=(row,np.array(item['x']),item['chi2'])
    assert len(table)==298
    return table

def riccati(u,t,real,c,d):
    if real:
        denom=1-(d/c)*np.expm1(c*t)*u
        return np.exp(c*t)*u/denom,denom.min(),0.
    if d==0:
        return u-c*t,1.,0.
    scale=np.sqrt(c/d)
    angle=np.sqrt(c*d)*t
    denom=1+np.tan(angle)*u/scale
    z=scale*np.tan(np.arctan(u/scale)-angle)
    return z,denom.min(),abs(angle).max()

def global_g(route,m,v,t,r,real,fs):
    nstep,lo,hi=(16,-.3,1.5) if route=='A' else (24,-.4,1.8)
    if route=='A':
        u=chebvander(NORM(THETA),4)@v[-5:]
        head=v[:-5]
    else:
        u=v[-16:]
        head=v[:-16]
    if fs:
        omega,c0,c1,c2=head[-4:]
        corr=np.exp(-omega*t)*(c0+u*(c1+c2*u))
        head=head[:-4]
    else:
        corr=0.
        omega=None
    if real:
        b1,b2=np.pad(head,(0,2-head.size))
        def flow(z):
            return z*(z-r)*(YSTAR/r+(z-r)*(b1+b2*(z-r)))
    else:
        g0,gi,k0,qu=np.pad(head,(0,4-head.size))
        def flow(z):
            return -k0*z*((z-g0)**2+gi**2)*(1+qu*(z-g0)/max(g0,.9-g0))
    margin=np.inf
    def safe(z):
        nonlocal margin
        margin=min(margin,z.min()-lo,hi-z.max())
        return z.clip(lo,hi)
    y=np.broadcast_to(u,(t.size,u.size)).copy()
    dt=t/nstep
    for _ in range(nstep):
        a=flow(y)*dt
        b=flow(safe(y+a/2))*dt
        c=flow(safe(y+b/2))*dt
        d=flow(safe(y+c))*dt
        y=safe(y+(a+2*b+2*c+d)/6)
    return y+corr,omega,margin

def local_g(route,m,v,t,x,r,real,fs):
    if 'DQCP' in m:
        r,c,p0,p1,p2,omega,a,b=v
        d=0
        u=p0+x*(p1+p2*x)
        corr=np.exp(-omega*t)*(a+b*x)
    elif real:
        p0,p1,p2,d=v[:4]
        c=YSTAR
        u=p0+x*(p1+p2*x)
        if fs:
            omega,a,b,e=v[4:]
            corr=np.exp(-omega*t)*(a+b*x+e*(x*x if route=='A' else u))
    else:
        r,c,d=v[:3]
        if len(v)==8:
            u=np.polyval([0,v[4],v[3]] if route=='A' else [v[4],v[3],0],x)
            omega,a,b=v[5:]
            corr=np.exp(-omega*t)*(a+b*x)
        else:
            u=np.polyval(v[3:6][::-1],x)
            if fs:
                omega,a,b,e=v[6:]
                corr=np.exp(-omega*t)*(a+b*x+e*u)
    if not fs:
        corr,omega=0.,None
    z,den,angle=riccati(u,t,real,c,d)
    return r+z+corr,omega,den,angle

def joint(route,m,v,t,x,Q,s,R,real,fs,k):
    q=QSTAR[1:].copy()
    if real:
        p0,p1,p2,d=v[:4]
        c=YSTAR
        if 'DQCP' in m:
            c,d=d,0.
            q=RHO[1:]**1.58
        index=4
    elif route=='A':
        p0,p1,p2,d=v[:4]
        c=1.
        index=4
    else:
        c,d,p0,p1,p2=v[:5]
        index=5
    omega=v[index] if fs else None
    index+=int(fs)
    z,den,angle=riccati(p0+x*(p1+p2*x),t,real,c,d)
    # Construct columns from individual panel identity vectors in Q units.
    design=[]
    y=Q.copy()
    if real:
        y-=q
    else:
        design.extend(np.broadcast_to(e,Q.shape) for e in np.eye(4))
    nfree=4 if (not real and route=='A') else 3
    if nfree==3:
        y[...,3]+=z
    design.extend(-z[...,None]*e for e in np.eye(4)[:nfree])
    design.extend(z[...,None]**2*e for e in np.eye(4))
    if fs:
        for multiplier in (np.ones_like(x),x):
            F=multiplier*np.exp(-omega*t)
            design.extend(F[...,None]*e for e in np.eye(4))
    L=np.linalg.cholesky(R)
    def whiten(y):
        return solve_triangular(L,(y/s).reshape(-1,4).T,lower=True).T.ravel()
    X=np.array([whiten(j) for j in design]).T
    Y=whiten(y)
    assert X.shape[1]+index==k
    if route=='A':
        coef=np.linalg.lstsq(X,Y,rcond=None)[0]
    else:
        coef=v[index:]
    return Y-X@coef,omega,den,angle

def score(key,v,arr,R,k,*,return_residual=False):
    a,block,p,nmin,m=key
    real=('MC' in m or 'DQCP' in m or 'boot' in m)
    fs='nofs' not in m.lower()
    i=np.searchsorted(SIZES,nmin)
    t=TIME[i:,None]
    den,angle,margin=np.nan,np.nan,np.nan
    if block.startswith('joint'):
        j=-int(block[-1])
        Q,s=arr[:,1:,i:,j:].transpose(0,2,3,1)
        residues,om,den,angle=joint(a,m,v,t,THETA[j:]-THETA[-1],Q,s,R,real,fs,k)
    else:
        row=PANELS.index(p)
        j=-9 if block=='local' else -16
        Q,s=arr[:,row,i:,j:]
        r=1-QSTAR[row]
        if block=='local':
            gpred,om,den,angle=local_g(a,m,v,t,THETA[j:]-THETA[-1],r,real,fs)
        else:
            gpred,om,margin=global_g(a,m,v,t,r,real,fs)
        residues=(Q+gpred-1)/s
    result=dict(chi2=np.sum(residues**2),omega=om,min_den=den,max_phase=angle,rk_margin=margin,
                guard=int(den<.05 or angle>1.48 or margin<0))
    if return_residual:
        return residues.ravel(),result
    return result

if __name__=='__main__':
    source={a:data(a) for a in 'AB'}
    corrs={a:correlation(a,source[a])[0] for a in 'AB'}
    logs=[]
    for key,(rec,x,val) in prior().items():
        a=key[0]
        s=score(key,x,source[a],corrs[a],int(rec['k']))
        logs.append(dict(zip(('route','block','panel','Nmin','model'),key)) | s | dict(reference=val,diff=s['chi2']-val))
        if abs(s['chi2']-val)>1e-5 or s['guard']:
            print(key, 'score difference',s['chi2']-val,s['guard'])
    save('reference_replay.csv',logs)
    stable=[r for r in logs if not r['guard']]
    print('prior fits',len(logs),'max discrepancy without guards',max(abs(r['diff']) for r in stable),
          'guarded solutions (check separately with check_branch.py)',sum(r['guard'] for r in logs))

