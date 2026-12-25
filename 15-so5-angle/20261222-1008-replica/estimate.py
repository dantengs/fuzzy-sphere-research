"""Common estimators for independent pairs of trajectories. No ED or simulated outputs here."""
import numpy as np
from scipy.stats import t as student
import moments as E
from paths import operators,require
se=E.raw._se
shifts=E.RULES['shifts']
wt=np.array(E.RULES['weights'],float); wt/=wt.sum()
dt=E.RULES['dt_pair']
ratios=[('B','A'),('AR','A'),('BR','A'),('BR','B'),('AR','AP'),('BR','BP')]

def basis(c):
    a=operators()
    return np.stack([(a[1]-c*a[0])[:8],np.eye(8)[1],np.eye(8)[2]])
def sym(a):
    return (a.real+a.real.swapaxes(-1,-2))/2
def transform(d,F):
    return dict(w=d['w'],log=d['log'],a=d['a']@F.T,b=d['b']@F.T,M=F@d['M']@F.T)
def outer(b,a):
    return b[...,None]*a[...,None,:]
def paired(x):
    return (x['M'][0]+x['M'][1]-outer(x['b'][0],x['a'][1])-outer(x['b'][1],x['a'][0]))*.5
def conditional(x,y):
    l=x['log'].sum(axis=0); m=y['log'].sum(axis=0)
    z=np.logaddexp(l,m)
    p=x['w'].prod(axis=0); pr=y['w'].prod(axis=0)
    a=p*np.exp(l-z); b=pr*np.exp(m-z)
    hx,hy=paired(x),paired(y)
    return dict(p=p,P=p[:,None,None,None]*hx,r=a+b,
                R=a[:,None,None,None]*hx+b[:,None,None,None]*hy,
                mix=np.exp(m-z))

def summary(x,y):
    w=x['w']
    return dict(w=w.sum(1),
        a=np.einsum('ct,ctij->cij',w,x['a']),
        b=np.einsum('ct,ctij->cij',w,x['b']),
        M=np.einsum('ct,ctijk->cijk',w,x['M']),
        **{k:t.sum(0) for k,t in y.items() if k!='mix'})
def stack(items):
    return {k:np.stack([d[k] for d in items]) for k in items[0]}
def pool(s,group=True):
    # Composite statistics are formed per chain before grouping into deletion units.
    w,a,b,M=[s[k] for k in ('w','a','b','M')]
    q=dict(w=w,w2=w*w,a=a,b=b,M=M,ab=outer(b,a),wM=w[...,None,None,None]*M)
    if not group:
        return {k:v.reshape((-1,)+v.shape[2:]) for k,v in q.items()}
    return {k:v.sum(1) for k,v in q.items()}|{k:s[k] for k in ('p','P','r','R')}
def totals(q):
    return {k:v.sum(0) for k,v in q.items()}
def omit(t,q,i):
    return {k:v-q[k][i] for k,v in t.items()}
def curves(t):
    w=t['w']; ba=outer(t['b'],t['a'])
    c={'':sym(t['M']/w-ba/w**2)}
    if 'P' in t:
        c['U']=sym((w*t['M']-t['wM']-ba+t['ab'])/(w*w-t['w2']))
        for k in ('P','R'):
            c[k]=sym(t[k]/t[k.lower()])
    require(all(np.isfinite(a).all() for a in c.values()),'nonfinite curve')
    return c
def series(q,offset=0):
    return np.stack([np.tensordot(wt,q[offset+i:offset+i+4],axes=1) for i in range(4)])
def mkcurve(c,anc):
    # Same moments and checks as E, with prechosen operator, including one-dimensional B.
    d=anc['direction']; reasons=['anchor_'+z for z in anc['reasons']]
    w={k:dict(shift=h,gap=None,reasons=[],direction=d) for k,h in shifts.items()}
    mats=series(c)
    out=dict(windows=w,anchor=anc,reasons=reasons,mc=None,relative_drift={},moments=mats.tolist(),
             origin=c[:2].tolist(),shape_target={},shape_residual={})
    if d is not None:
        v=np.array(d); a=v@mats@v
        out['projected_origin']=(v@c[:2]@v).tolist(); out['projected_main']=a.tolist()
        for k,h in shifts.items():
            w[k]['projected']=a[[0,h]].tolist()
            if not 0<a[h]<a[0]:
                reasons.append(k+'_invalid_moment_decay'); w[k]['reasons'].append('invalid_moment_decay')
            else: w[k]['gap']=float(-np.log(a[h]/a[0])/(dt*h))
        if w['main']['gap'] is not None:
            for k in E.SIDES:
                h=shifts[k]; target=a[0]*(a[2]/a[0])**(h/2)
                out['shape_target'][k]=float(target);out['shape_residual'][k]=float(a[h]-target)
    out['candidate_gap']=w['main']['gap']; E._drift(out,'gap')
    return out
def extract(c):
    # In E the leading row/column (historically V0) is always excluded.
    first=E._singlet(c[''])
    out={'A':first}
    for key,a in c.items():
        if key: out['A'+key]=mkcurve(a[:,1:,1:],first['anchor'])
        out['B'+key]=mkcurve(a[:,:1,:1],dict(direction=[1.],reasons=[]))
    return out
def project(c,d):
    v=d['A']['anchor']['direction']; v=None if v is None else np.asarray(v)
    out={}
    for k,a in c.items():
        if v is not None: out['A'+k]=v@a[:,1:,1:]@v
        out['B'+k]=a[:,0,0]
    return out
def fit(q):
    t=totals(q); c=curves(t); d=extract(c)
    loo=[curves(omit(t,q,i)) for i in range(len(q['w']))]
    ds=[extract(a) for a in loo]; main=project(c,d); fixed=[project(x,d) for x in loo]
    for k,v in d.items():
        reps=[r[k] for r in ds]
        E._finish_s(v,reps)
        v['deletion_gap']=[x['candidate_gap'] for x in reps]
        if k not in main: continue
        a=main[k]; er=se([x[k] for x in fixed])
        v['curve']=a.tolist();v['curve_se']=er.tolist()
        v['curve_snr']=[float(u/z) if z>0 else None for u,z in zip(a,er)]
        v['slow_window']={}
        for off in (0,3,6):
            def diagnostic(z):
                h0=wt@z[off:off+4]; h2=wt@z[off+2:off+6]
                return float(-np.log(h2/h0)/.16) if 0<h2<h0 else None
            gaps=[diagnostic(x[k]) for x in fixed]
            v['slow_window'][off]=[diagnostic(a),None if None in gaps else float(se(gaps))]
    return d,ds

def comparisons(q):
    total=totals(q); n=len(q['w']); op=extract(curves(total))
    def val(t):
        return {k:float(wt@z[2:6]) for k,z in project(curves(t),op).items()}
    def snr(vals,rows):
        result={}
        for k,v in vals.items():
            err=se([d[k] for d in rows])
            if err>0: result[k]=v/err
        return result
    first=[omit(total,q,i) for i in range(n)]
    singles=[val(t) for t in first]
    full=snr(val(total),singles)
    deleted=[snr(singles[i],[val(omit(t,q,j)) for j in range(n) if i!=j]) for i,t in enumerate(first)]
    crit=student.ppf(1-.05/(2*len(ratios)),n-1)
    out={}
    for a,b in ratios:
        def ratio(d):
            if d.get(a,0)<=0 or d.get(b,0)<=0:return None
            return float(d[a]/d[b])
        r=ratio(full); x=[ratio(d) for d in deleted]
        ci=None
        if r is not None and None not in x:
            ci=(r*np.exp(np.array([-1.,1.])*crit*se(np.log(x)))).tolist()
        out[a+'/'+b]=dict(ratio=r,simultaneous_ci=ci)
    return out

def chain_noise(x):
    # Fixed-operator M2 influence series. Genuine chains, not per-sweep jackknife.
    v=np.asarray(x,float); n,t=v.shape
    marginal=float(v.var(ddof=1)); centered=v-v.mean(); means=v.mean(1)
    factor=float(t*means.var(ddof=1)/marginal) if marginal>0 else None
    share=means-means.mean()
    return dict(units=n,rows=t,lag1=float(np.mean(centered[:,1:]*centered[:,:-1])/marginal) if marginal else None,
       chain_inflation=factor,ess=n*t/factor if factor else None,
       max_chain_share=float(np.max(share**2)/np.sum(share**2)) if np.sum(share**2)>0 else None)
