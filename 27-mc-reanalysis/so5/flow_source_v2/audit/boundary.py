"""Boundary sensitivity for every stored E1 attempt. No optimizer calls."""
import json
from pathlib import Path
from collections import Counter
import mpmath as mp
from scipy.special import gammaincc
mp.mp.dps=70
f=mp.mpf
half=f('.5')
def reconstruct(g,r):
    branch,cor=r['branch'],g['corr']
    theta=list(map(f,g['theta']))
    n=len(theta)
    x=list(map(f,r['x']))
    U=x[:n]
    p=x[n:]
    S=1 if not branch.endswith('-') else -1
    if branch=='general':a,b,c=p[:3]
    elif branch.startswith('global'):
        d,h,v=p[:3]
        y=half-v
        a,b,c=S*(d+h*y*y),S*2*h*y,S*h
    elif branch.startswith('physical'):
        F,G,w=p[:3]
        a=S*(f(1e-7)+(F-G)**2/4+w/4)
        b=S*(G**2-F**2)
        c=S*((F+G)**2-w)
    else:
        z,c=p[:2]
        root=(1-z)*min(U)+z*max(U)
        slope=0 if branch=='double' else S*p[2]
        a=(half-root)*(slope+c*(half-root))
        b=slope+2*c*(half-root)
    amps=[f(0)]*n
    if cor=='free':amps=x[-1-n:-1]
    if cor=='linear':amps=[x[-3]+x[-2]*(2*(z-theta[0])/(theta[-1]-theta[0])-1) for z in theta]
    L=g['ns']
    d=b*b-4*a*c
    k=mp.sqrt(abs(d))/2
    den=[];latent=[];pred=[];chi=f(0)
    for N in L:
        t=mp.log(f(N)/L[-1])/2
        if d>0:H,T=mp.cosh(t*k),mp.sinh(t*k)/k
        elif d<0:H,T=mp.cos(t*k),mp.sin(t*k)/k
        else:H,T=1,t
        factor=mp.power(f(L[0])/N,x[-1]/2) if cor!='zero' else 0
        for u,amp,th in zip(U,amps,theta):
            y=u-half
            W=H-T*(b/2+c*y)
            # This displacement formula equals u exactly at t=0.
            latent.append(u+T*(a+y*(b+c*y))/W)
            pred.append(latent[-1]+factor*amp)
            den.append(W)
            q,w=DATA[N,th]
            chi+=((pred[-1]-q)/w)**2
    errors=[]
    if min(latent)<=0 or max(latent)>=1:errors.append('latent')
    if min(pred)<=0 or max(pred)>=1:errors.append('pred')
    if min(den)<f('1e-5') or d<=-(4*mp.pi/mp.log(f(L[0])/L[-1]))**2: errors.append('pole_or_guard')
    if abs(a)>1 or abs(b)>6 or abs(c)>20: errors.append('abc_outside')
    return dict(group=g['group'],branch=branch,start=r['start'],old=r['reason'],new=errors,
                minimum=float(min(latent)),min_u=float(min(U)),upper_margin=float(1-max(latent)),chi=float(chi),old_chi=r['chi'],
                physical_edge='physical_edge' in r['edges'],stopped=r['terminated'],nu=r['nu'])
base=Path('../evolution')
DATA={(int(n),f(float(t))):(1-f(float(q)),f(float(w))) for n,t,q,w in [l.split(',') for l in (base/'input.csv').read_text().splitlines()[1:]]}
def run():
    groups={g['group']:g for g in json.loads((base/'results.json').read_bytes())}
    rows=[]
    for line in (base/'trials.jsonl').read_text().splitlines():
        r=json.loads(line)
        rows.append(reconstruct(groups[r['group']],r))
    altered=[x for x in rows if x['old']!=x['new']]
    admissible=[x for x in rows if not x['new']]
    errors=max(abs(x['old_chi']-x['chi'])/(1+x['chi']) for x in admissible)
    assert errors<1e-5
    impact=[]
    for g in groups:
        best=min(x['chi'] for x in admissible if x['group']==g)
        assert abs(best-groups[g]['fits']['general']['chi'])/(1+best)<1.e-8
        for b,old in groups[g]['fits'].items():
            rr=[x for x in admissible if x['group']==g and x['branch']==b]
            if not rr:assert not old
            else:
                new=min(rr,key=lambda x:x['chi'])
                if old is None or abs(old['chi']-new['chi'])>1.e-5*(1+abs(old['chi'])):
                    impact.append(dict(group=g,branch=b,delta=new['chi']-best,old_delta=None if old is None else old['delta'],p=gammaincc(new['nu']/2,new['chi']/2),**{k:new[k] for k in ['start','physical_edge','stopped']}))
    return dict(dps=mp.mp.dps,mpmath=mp.__version__,attempts=len(rows),n_valid=len(admissible),n_branches=len(set((x['group'],x['branch']) for x in admissible)),max_chi_scaled_error=errors,n_changed=len(altered),changed=altered,impact=impact,
                counts=Counter(str(x['new']) for x in rows))
if __name__=='__main__':
    res=run();print({k:v for k,v in res.items() if k!='changed'})

