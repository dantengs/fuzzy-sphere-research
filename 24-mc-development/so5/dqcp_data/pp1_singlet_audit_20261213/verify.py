"""Independent matrix, projection and empirical failure checks. No fitting code imported."""
import numpy as np
from pathlib import Path
import csv
base=Path(__file__).resolve().parent
def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-8,equal_nan=True)
def data(n,L):
    z=dict(np.load(base/f'blocks/n{n}_l{L}.npz'))
    def conn(ids):
        p=z['singlet_one'][ids].sum(1)
        w=z['weight'][ids].sum(1)
        t=z['singlet_two'][ids].sum((0,1))/w.sum()
        a,b=p[:,16:],p[:,16::-1]
        d=(a.sum(0)/w.sum())[:,:,None]*(b.sum(0)/w.sum())[:,None,:]
        # For each chain, pair its late insertion with the sum over all other early insertions.
        r=np.einsum('xti,xtj->tij',a,b.sum(0)-b)/(w@(w.sum()-w))
        return t-d,t-r
    return z,conn

def projected(pair,ix):
    tr,ho=[(x.real+x.real.swapaxes(1,2))[:,ix][:,:,ix]/2 for x in pair]
    try: L=np.linalg.cholesky(tr[0])
    except np.linalg.LinAlgError: return np.full(17,np.nan)
    inv=np.linalg.inv(L)
    val,v=np.linalg.eigh(inv@tr[1]@inv.T)
    assert val[-1]>0 and val[-1]-val[-2] > 1.e-7
    x=inv.T@v[:,-1]
    return x@ho@x

def slopes(y):
    vals=[]
    for j in range(1,13):
        a=y[:,j:j+5]
        ok=(a>0).all(1)
        s=np.full(len(y),np.nan)
        if ok.any():
            s[ok]=-np.linalg.lstsq(np.column_stack([np.ones(5),np.arange(j,j+5)*.08]),np.log(a[ok]).T,rcond=None)[0][-1]
        vals.append(s)
    return np.array(vals)
def read(path):
    with (base/path).open() as f: return list(csv.DictReader(f))
wins=read('results/windows.csv')
pr=read('projections/projection_windows.csv')
for n in [8,12]:
    for L in (192,384):
        z,conn=data(n,L)
        m=len(z['weight']); allrows=np.arange(m)
        corr=list(zip(*(conn(np.delete(allrows,i) if i>=0 else allrows) for i in range(-1,m))))
        stored=np.load(base/f'results/matrix{n}_{L}.npz')
        for name,u in zip(('c','cross'),corr): close(stored[name],u)
        print('Full matrices, center and all deletions',n,L,2*(m+1))
    boot=np.load(base/f'results/bootstrap{n}.npz')
    for b in (0,1,4096,8191):
        for label,mat in zip(('direct','cross'),conn(np.repeat(allrows,boot['counts'][b]))):
            close(boot[label][b],mat.diagonal(axis1=1,axis2=2).real)
    train,hold=z['train'],z['hold']
    tr,ho=conn(train),conn(hold)
    pairs=[(tr,ho)]+[(conn(np.delete(train,i)),ho) for i in range(128)]+[(tr,conn(np.delete(hold,i))) for i in range(256)]
    for a,label in enumerate(('direct','cross')):
        for i in range(n//2):
            x=slopes(boot[label][:,:,i])
            rows=[r for r in wins if (int(r['N']),int(r['k']),r['method'])==(n,2*i,label)]
            assert len(rows)==12
            for y,r in zip(x,rows):
                assert (y<=0).sum()==int(r['nonpositive_gap_boot']) and np.isnan(y).sum()==int(r['missing_boot'])
        for key,ix in [('all',list(range(n//2))),('positive_k',list(range(1,n//2))),('legacy_basis',list(range(1,min(n//2,5))))]:
            x=np.array([projected((u[a],v[a]),ix) for u,v in pairs])
            f=np.load(base/f'projections/n{n}_{label}_{key}.npz')
            close(x,f['curves'])
            rows=[r for r in pr if (int(r['N']),r['basis'],r['method'])==(n,key,label)]
            assert len(rows)==12
            for y,r in zip(slopes(x),rows):
                def var(d): return (1-1/len(d))*np.sum((d-d.mean())**2)
                close([y[0],np.sqrt(var(y[1:129])+var(y[129:]))],[float(r['mean']),float(r['se'])])
    print('Checked projections including training and held deletions',n,6*len(pairs))
print('OK',len(pr),'projected windows and',len(wins),'bootstrap window counts')
