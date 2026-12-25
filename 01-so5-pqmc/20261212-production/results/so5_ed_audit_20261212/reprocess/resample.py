"""Independent prediction and stratified nonparametric bootstrap. Weights are held fixed for this stress test."""
from fit import *
from heldout import validate as val
def sample_weights(rows):
    rng=np.random.default_rng(601212)
    return [rng.multinomial(len(r['bins']),np.full(len(r['bins']),1/len(r['bins'])),size=1000) for r in rows]
def analyze(rows,metrics):
    t=val.t
    X=replicas(rows)
    tr=rows[0]
    ch=tr['ch']
    arm='main' if len(rows)==1 else 'pooled'
    cov=sum(np.array(x['M2'])*x['n']/(x['n']-1) for x in rows)
    R=cov/np.outer(X[0],X[0])
    W=weights(t[1:],R[1:,1:])
    v,ok=solve(t[1:],np.log(X[0,1:]),W)
    assert ok
    if arm=='main':
        pred=[]
        for x in np.log(X):
            fit,ok=solve(t[1:],x[1:],W,initial=v[1:3])
            assert ok
            E,r,d,_=fit
            pred.append(-t*E+np.log1p(r*np.exp(-d*t)))
        old=-ols(t,X,.28,.72)[:,None]*t
        for model,sig in [('old',old),('GLS',np.asarray(pred))]:
            for a,(p,z) in val.paired(sig,{a:val.curves(dataset[ch,a]) for a in val.arms}).items():
                for w,ix in val.wins.items():
                    delta=(p-z)[:,ix]
                    metrics[model,ch,a,w]=np.einsum('ij,jk,ik->i',delta,val.metric(tr,ix),delta)
    counts=sample_weights(rows)
    randomX=sum(m@np.asarray(r['bins']) for m,r in zip(counts,rows))
    assert np.min(randomX)>0
    vals=[];bad=0;neg=0;alt=0
    for i,x in enumerate(np.log(randomX[:,1:])):
        x1,ok=solve(t[1:],x,W,v[1:3])
        # Probe a second starting point, keep the lowest objective regardless of validity.
        x2,ok2=solve(t[1:],x,W,[.05,8.])
        if abs(x1[-1]-x2[-1])>1e-6:alt+=1
        if x2[-1]<x1[-1]:x1,ok=x2,ok2
        if x1[0]<=0:neg+=1
        bad+=int(not ok)
        vals.append(x1)
    e=np.array(vals)[:,0]
    return dict(arm=arm,ch=ch,E=v[0],replicas=len(vals),failed_or_boundary=bad,negative=neg,distinct_minima=alt,
                **{'q%g'%q:p for q,p in zip([2.5,16,50,84,97.5],np.percentile(e,[2.5,16,50,84,97.5]))})
if __name__=='__main__':
    dataset={(r['ch'],r['arm']):r for rows in groups() if len(rows)==1 for r in rows if r['family']=='stage' and r['N']==12}
    metrics={};output=[];reports=[]
    for ch in val.channels:
        r=dataset[ch,'main']
        for rows in [[r],[r,dataset[ch,'init_zeros']]]:
            output.append(analyze(rows,metrics))
            print(output[-1],flush=True)
    for keys in [[k] for k in val.channels]+[val.channels]:
        for a in [[k] for k in val.arms]+[val.arms]:
            for w in val.wins:
                old,new=[np.mean([metrics[m,k,j,w] for k in keys for j in a],axis=0) for m in ['old','GLS']]
                diff,se=val.stats(new-old)
                reports.append(dict(ch=keys[0] if len(keys)==1 else 'all',arm=a[0] if len(a)==1 else 'both',
                                    interval=w,old=old[0],GLS=new[0],change=diff,paired_SE=se))
    write_csv('bootstrap.csv',output)
    write_csv('validation.csv',reports)
