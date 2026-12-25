"""Reproducibility check using two Monte Carlo arms separate from the fit. No reference spectrum."""
from pathlib import Path
import csv,json
import numpy as np
from scipy.optimize import least_squares

here=Path(__file__).resolve().parent
channels=['phi_perp','dJ','tensor_T','dT']
arms=['init_zeros','theta_deep']
t=np.arange(26)*.04
wins={'original':np.arange(7,19),'tail':np.arange(19,26),'joint':np.arange(7,26)}
models={'old':(False,wins['original']),'one_full':(False,np.arange(1,26)),
        'two_full':(True,np.arange(1,26)),'one_cut':(False,np.arange(1,19)),
        'two_cut':(True,np.arange(1,19))}
def slope(y,k):
    u=t[k]-t[k].mean()
    return -(y[...,k]@u)/(u@u)
def observable(y):
    left,right=np.split(wins['original'],2)
    return {'original':slope(y,wins['original']),'half_diff':slope(y,right)-slope(y,left),
            'tail':slope(y,wins['tail']),
            'tail_from_original':-(y[...,19:].mean(axis=-1)-y[...,7:19].mean(axis=-1))/(t[19:].mean()-t[7:19].mean())}

def fit(y,two,k):
    # Equal weight log least squares. A common positive normalization cancels.
    if not two:
        e=slope(y,k)
        return -t*e,e,0.,0.,bool(e>0)
    u=t[k]-t[k].mean()
    P=np.eye(len(k))-1./len(k)-np.outer(u,u)/(u@u)
    def shape(q):
        r,h=np.exp(q)
        b=r*np.exp(-h*t)
        return np.log1p(b),np.stack([b/(1+b),-h*t*b/(1+b)],axis=1)
    def res(q):return P@(shape(q)[0][k]-y[k])
    def jac(q):return P@shape(q)[1][k]
    fits=[least_squares(res,np.log(init),jac=jac,bounds=([-16.,-7.],[7.,7.]),
                         gtol=1e-13,xtol=1e-11,ftol=1e-11,max_nfev=160)
          for init in ((.02,1.),(.05,3.),(.10,8.))]
    f=min(fits,key=lambda x:x.cost)
    term=shape(f.x)[0]
    e=slope(y-term,k)
    ok=f.success and e>0 and not np.any(f.active_mask) and np.linalg.cond(jac(f.x))<=1e6
    return term-t*e,e,*np.exp(f.x),bool(ok)
def curves(row):
    assert np.allclose(t,row['t']) and row['bin_size']==8
    x=np.array(row['bins'])
    full=x.sum(axis=0)
    raw=np.vstack([full,full-x])
    assert raw.min()>0 and len(x)*8==row['n']
    return np.log(raw/raw[:,0,None])

def metric(row,ix):
    # Use the main chain-level scatter only. Adjacent log differences remove the intercept.
    x=np.sum(row['bins'],axis=0)[ix]
    n=row['n']
    cov=np.array(row['M2'])[np.ix_(ix,ix)]*n/(n-1)/np.outer(x,x)*(n/256)
    D=np.diff(np.eye(len(x)),axis=0)
    C=D@cov@D.T
    W=np.linalg.inv(.9*C+.1*np.diag(np.diag(C)))
    assert np.linalg.eigvalsh(W).min()>0
    return D.T@W@D/len(D)

def paired(pred,obs):
    # Order is central, main deletions, init_zeros deletions, theta_deep deletions.
    p=np.concatenate([pred,np.repeat(pred[:1],64,axis=0)])
    out={}
    for arm,ix in zip(arms,(65,97)):
        z=np.repeat(obs[arm][:1],129,axis=0)
        z[ix:ix+32]=obs[arm][1:]
        out[arm]=(p,z)
    return out
def stats(z):
    assert z.shape==(129,)
    return [z[0],np.sqrt(sum((len(v)-1)*v.var() for v in (z[1:65],z[65:97],z[97:])))]
def save(name,rows):
    with (here/name).open('w',newline='',encoding='utf-8') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def run():
    truth=-1.2*t+np.log1p(.04*np.exp(-3.5*t))
    for mode in ('two_cut','two_full'):
        test=fit(truth,*models[mode])
        assert test[-1] and np.max(abs(test[0]-truth))<1e-8
    rows=[json.loads(line) for line in (here.parent/'ensembles.jsonl').read_text(encoding='utf-8-sig').splitlines()]
    data={(r['ch'],r['arm']):r for r in rows if r['N']==12 and r['family']=='stage' and r['ch'] in channels}
    assert len(data)==12
    slopes,losses,checks=[],{},[]
    for key in channels:
        train=data[key,'main']
        y=curves(train)
        obs={a:curves(data[key,a]) for a in arms}
        assert all(x.shape==(33,26) for x in obs.values()) and y.shape==(65,26)
        weights={w:metric(train,ix) for w,ix in wins.items()}
        for model,(two,k) in models.items():
            fits=[fit(x,two,k) for x in y]
            params=np.array([r[1:4] for r in fits])
            bad=sum(not r[-1] for r in fits)
            checks.append(dict(ch=key,model=model,E=params[0,0],ratio=params[0,1],gap=params[0,2],invalid=bad,total=len(fits)))
            if bad:continue
            pred=np.stack([r[0] for r in fits])
            for a,(p,z) in paired(pred,obs).items():
                for label,px in observable(p).items():
                    zx=observable(z)[label]
                    slopes.append(dict(ch=key,model=model,arm=a,stat=label,prediction=px[0],train_SE=stats(px)[1],
                                       measured=zx[0],valid_SE=stats(zx)[1],residual=zx[0]-px[0],residual_SE=stats(zx-px)[1]))
                for w,ix in wins.items():
                    v=(z-p)[:,ix]
                    losses[key,a,model,w]=np.einsum('ij,jk,ik->i',v,weights[w],v)
    detail=[]
    for keys in [[x] for x in channels]+[channels]:
        for aa in [[x] for x in arms]+[arms]:
            for w in wins:
                def score(m):
                    return np.mean([losses[key,a,m,w] for key in keys for a in aa],axis=0)
                for m in models:
                    if any((key,a,m,w) not in losses for key in keys for a in aa):continue
                    s=score(m)
                    matched='one_'+m.split('_')[1] if m!='old' else 'old'
                    old=s-score('old')
                    diff=s-score(matched)
                    detail.append(dict(ch=keys[0] if len(keys)==1 else 'all',arm=aa[0] if len(aa)==1 else 'both',interval=w,
                                       model=m,loss=s[0],loss_SE=stats(s)[1],minus_old=old[0],paired_SE=stats(old)[1],
                                       minus_matched_single=diff[0],matched_SE=stats(diff)[1]))
    save('fits.csv',checks)
    save('shape_loss.csv',detail)
    save('slopes.csv',slopes)
    print('fits, losses, slope predictions:',len(checks),len(detail),len(slopes),'invalid fits:',[c for c in checks if c['invalid']])
    for r in detail:
        if r['model']=='two_full' and r['interval']=='joint':
            print(r['ch'],r['arm'],'loss,diff and SE',*[round(r[k],3) for k in ('loss','minus_old','paired_SE','minus_matched_single','matched_SE')])
if __name__=='__main__':run()
