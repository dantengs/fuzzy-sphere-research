"""Refit the reduced data without loading ED. Covariance for each fit fixed across delete-bin replicates."""
from pathlib import Path
import hashlib,csv,json
from model import *
base=Path(__file__).resolve().parent
def groups():
    rows=[json.loads(l) for l in (base/'ensembles.jsonl').read_text(encoding='utf-8-sig').splitlines()]
    assert len(rows)==34
    assert len({(r['family'],r['N'],r['arm'],r['ch']) for r in rows})==len(rows)
    for r in rows:
        pref='stage1_' if r['family']=='stage' else ''
        path=base.parent/'source'/(pref+'N%d_g1.0_%s.json'%(r['N'],r['arm']))
        assert hashlib.sha256(path.read_bytes()).hexdigest()==r['manifest']
        assert r['n']==len(r['bins'])*r['bin_size']
        yield [r]
    for r in rows:
        if (r['family'],r['N'],r['arm'])==('stage',12,'main'):
            z,=[k for k in rows if (k['family'],k['N'],k['arm'],k['ch'])==('stage',12,'init_zeros',r['ch'])]
            assert r['t']==z['t'] and r['theta']==z['theta'] and r['dt']==z['dt']
            yield [r,z]

def replicas(rows,key='bins'):
    g=[np.asarray(r[key]) for r in rows]
    total=sum(x.sum(axis=0) for x in g)
    return np.vstack([total]+[total+(x.sum(axis=0)-len(x)*x)/(len(x)-1) for x in g])

def examine(rows):
    r=rows[0]
    ns=[len(x['bins']) for x in rows]
    t=np.array(r['t'])
    X=replicas(rows)
    mid=replicas(rows,'mid')
    outer=2*X-mid
    # Variance of the stratified sum. Keep within-arm scatter and actual sample counts.
    cov=sum(np.array(x['M2'])*x['n']/(x['n']-1) for x in rows)
    R=cov/np.outer(X[0],X[0])
    assert np.min(X)>0 and np.min(np.linalg.eigvalsh(R))>0
    tag=dict(family=r['family'],N=r['N'],arm='pooled' if len(rows)>1 else r['arm'],ch=r['ch'],n=sum(x['n'] for x in rows))
    y0=ols(t,X,*r['base'])
    late=[.48,.8] if r['N']==8 else [.60,1.]
    out=[]
    def save(key,lo,hi,y,invalid=0,rho=None,dof=0):
        se,share=jk(y,ns)
        diff=y[:,0]-y0
        rr=dict(**tag,method=key,start=lo,end=hi,E=y[0,0],se=se[0],shift=diff[0],shift_se=jk(diff,ns)[0][0],
                peak_jk=share[0],n_invalid=int(invalid),n_estimates=len(y),shrink=rho)
        if y.shape[1]==4:
            rr.update(r=y[0,1],r_se=se[1],gap=y[0,2],gap_se=se[2],cost=y[0,3],dof=dof)
        rr['flag']='invalid' if invalid else ('weak' if y.shape[1]==4 and key!='single_GLS' and
            (y[0,2]<=2*se[2] or y[0,1]<=2*se[1]) else 'computed')
        out.append(rr)
    save('original',*r['base'],y0[:,None])
    save('late',*late,ols(t,X,*late)[:,None])
    m,o=[ols(t,A,*r['base']) for A in (mid,outer)]
    save('inner',*r['base'],m[:,None])
    save('outer',*r['base'],o[:,None])
    # The inner-minus-outer difference uses paired bins, including their correlations.
    out[-1]['inner_minus_outer']=float(m[0]-o[0])
    out[-1]['inner_minus_outer_se']=float(jk(m-o,ns)[0][0])
    for key,lo,hi,rho in [('double_GLS',.04,t[-1],.10),('single_GLS',.04,t[-1],.10),
                           ('trim',.12,t[-1],.10),('short',.04,r['base'][1],.10),
                           ('full_cov',.04,t[-1],0.),('shrink30',.04,t[-1],.30),('double_OLS',.04,t[-1],None)]:
        ix=np.where((t>=lo-1e-8)&(t<=hi+1e-8))[0]
        tt=t[ix]
        W=(np.eye(len(ix))-1./len(ix)) if rho is None else weights(tt,R[np.ix_(ix,ix)],rho)
        one=key=='single_GLS'
        vals=[];bad=0
        for i,x in enumerate(np.log(X[:,ix])):
            init=vals[0][1:3] if i and not one else None
            v,ok=solve(tt,x,W,init,one=one)
            if not ok and i:v,ok=solve(tt,x,W,one=one)
            bad+=int(not ok);vals.append(v)
        save(key,lo,hi,np.array(vals),bad,rho,len(ix)-(2 if one else 4))
    return out

def write_csv(dest,rows):
    with (base/dest).open('w',encoding='utf-8-sig',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        wr.writeheader();wr.writerows(rows)
if __name__=='__main__':
    all_rows=[]
    for rows in groups():
        out=examine(rows)
        all_rows.extend(out)
        x=out[4]
        print(x['N'],x['family'],x['arm'],x['ch'],*(round(x[k],5) for k in ('E','se','gap','gap_se','cost','dof')),x['flag'],flush=True)
    write_csv('fits.csv',all_rows)

