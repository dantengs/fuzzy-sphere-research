"""Aggregate complex numerators and modulus denominators, resampling whole populations."""
import csv,json,hashlib,sys,platform,math
from sample import PLANS
from kernels import OUT,KEYS,ROOT,TIMES,np
import scipy,scipy.stats as st,numba

def ratio(x,y):
    xx,yy=x.sum(),y.sum()
    loo=(xx-x)/(yy-y)
    return xx/yy,loo.std(ddof=0)*np.sqrt(len(x)-1)
def zscore(x,se):
    return x/se if se>0 else (0. if abs(x)<1.e-10 else math.copysign(np.inf,x))
def se(a):
    return a.std(ddof=1)/np.sqrt(len(a))
def comp(a,b):
    return zscore(a[0]-b[0],np.hypot(a[1],b[1]))
def store(name,rows):
    with (OUT/name).open('w',encoding='utf8',newline='') as fp:
        f=csv.DictWriter(fp,fieldnames=list(rows[0]))
        f.writeheader();f.writerows(rows)

def analysis(phase,n,dt,count,pop):
    exact=json.loads((OUT/'boundaries.json').read_text())[str(n)]
    if n==3:
        finite=np.array(json.loads((OUT/'finite.json').read_text())[str(dt)])
    data=[];diags=[]
    for i in range(count):
        with np.load(OUT/phase/f'n{n}_{i:03d}.npz') as f:
            assert list(f['spec'])==[n,dt,pop,i] and f['seed']==ROOT and tuple(f['keys'])==KEYS
            assert list(f['theta'])==list(TIMES)
            data.append(f['est']);diags.append(f['diag'])
    obs=np.stack(data); diag=np.stack(diags)
    assert np.isfinite(obs).all() and np.isfinite(diag).all()
    rows=[];gaps=[]
    for j,k in enumerate(KEYS[:3]):
        prev=None
        for i,t in enumerate(TIMES):
            x,xi,y,y2,ym,yn=obs[:,i,j,:].T
            v=obs[:,i,3,0]
            assert np.all(v>0) and np.all(y>0)
            mu,err=ratio(x,y)
            snr=zscore(abs(mu),err)
            num_snr=zscore(x.mean(),se(x))
            den_ess=y.sum()**2/(y@y)
            kish=pop*y.sum()**2/y2.sum()
            neg=yn.sum()/y.sum()
            assert abs(1.-2*neg-mu)<1.e-8
            denmax=y.max()/y.sum()
            flag='weak_weights' if den_ess<count/2 or denmax>.10 else 'ok'
            level=min(zscore(mu,err),num_snr)
            status=('resolved' if level>=5 else 'borderline' if level>=3 else 'unresolved')
            half=comp(*[ratio(x[q],y[q]) for q in (slice(0,count//2),slice(count//2,None))])
            # These predictions are diagnostics only. MC estimates do not use these energies.
            gap=exact[k]['E']-exact['vacuum']['E']
            pred=np.exp(-t*gap)
            benchmark=(finite[i,j]/finite[i,3] if n==3 else pred)
            e=x-v*benchmark
            mass,masse=ratio(y,v)
            pred_sign=benchmark/mass
            ratio_mc,ratio_se=ratio(x,v)
            rows.append(dict(phase=phase,n=n,g=1.,dt=dt,theta=t,sector=k,groups=count,pop=pop,
                sign=mu,se=err,snr=(snr if err>0 else ''),signed_numerator_snr=num_snr,status=status,weights=flag,
                neg_abs_fraction=neg,imag=xi.sum()/y.sum(),effective_groups=den_ess,max_group_fraction=denmax,
                particle_kish_not_independent=kish,mean_starting_ancestors=diag[:,i,1].mean(),
                max_J_residual=diag[:,i,2].max(),max_normalized_imag=diag[:,i,3].max(),
                split_z=half,abs_over_vac=mass,abs_over_vac_se=masse,signed_over_vac=ratio_mc,signed_over_vac_se=ratio_se,
                benchmark_z=zscore(e.mean(),se(e)),ed_gap=gap,continuum_ratio=pred,
                reference='finite-step' if n==3 else 'continuous-time',signed_ratio_reference=benchmark,
                reference_sign_not_MC=pred_sign,reference_sign_denominator_SE=pred_sign*masse/mass,
                iid_samples_for_10pct=(100*(1-mu**2)/mu**2 if level>=5 and 0<mu<1 else '')))
            if status=='resolved' and flag=='ok' and (x.sum()-x).min()>0 and np.min(v)>0:
                xx=np.log(np.r_[x.sum(),x.sum()-x]/np.r_[v.sum(),v.sum()-v])
                if prev is not None:
                    t0,yy=prev
                    de=-(xx-yy)/(t-t0)
                    gaps.append(dict(phase=phase,n=n,sector=k,t0=t0,t1=t,deltaE=de[0],
                                     se=de[1:].std()*np.sqrt(count-1),ED=gap))
                prev=t,xx
            else:prev=None
    return rows,gaps

def abs_chain():
    rows=[]
    for path in sorted(OUT.glob('abs_n*_l*.npz')):
        with np.load(path) as f:
            burn=int(f['burn']); a=f['history'][burn:];dt=float(f['dt']);n=int(f['n'])
            length=int(f['l'])
            assert np.isfinite(a).all()
            for j,key in enumerate(KEYS[:3]):
                y=a[:,j,:,0]; logw=a[:,j,:,2]; means=y.mean(axis=0)
                # Across-chain standard error, with autocorrelation within each chain retained.
                def split(v):
                    return comp(*[(p.mean(),se(p)) for p in (v[::2],v[1::2])])
                def rhat(z):
                    v=np.concatenate(np.split(z,2),axis=1)
                    L=v.shape[0]
                    return np.sqrt((L-1)/L+v.mean(0).var(ddof=1)/v.var(0,ddof=1).mean())
                mu=means.mean();err=se(means)
                rows.append(dict(n=n,theta=round(length*dt,6),sector=key,burn=burn,chains=y.shape[1],keep=y.shape[0],
                    sign=mu,se=err,snr=abs(mu)/err,acc=a[:,j,:,3].mean(),imag=a[:,j,:,1].mean(),
                    approx_ess=(1-mu**2)/err**2,rhat_sign=rhat(y),rhat_log=rhat(logw),
                    hot_cold_z=split(means),hot_cold_log_z=split(logw.mean(0))))
    return rows
if __name__=='__main__':
    totals=[];gaps=[]
    for phase in PLANS:
        for opts in PLANS[phase]:
            obs,de=analysis(phase,*opts);totals+=obs;gaps+=de
    ref={(r['n'],r['theta'],r['sector']):r for r in totals if r['phase']=='main'}
    compare=[]
    direct=abs_chain()
    for other,raw in [('half',[r for r in totals if r['phase']=='half']),('abs',direct)]:
        for r in raw:
            ident=(r['n'],r['theta'],r['sector'])
            q=ref[ident]
            compare.append(dict(check=other,n=ident[0],theta=ident[1],sector=ident[2],
                base=q['sign'],base_se=q['se'],other=r['sign'],other_se=r['se'],
                z=comp((r['sign'],r['se']),(q['sign'],q['se']))))
    m=len(compare)+len(totals)+2*len(direct)
    threshold=st.norm.isf(.01/(2*m))
    tests=[abs(q['z']) for q in compare]+[abs(q['split_z']) for q in totals]+[abs(q[k]) for q in direct for k in ['hot_cold_z','hot_cold_log_z']]
    print('comparisons, Bonferroni threshold, max absolute z',m,threshold,max(tests))
    print('max ED deviation z',max(abs(q['benchmark_z']) for q in totals))
    for typ in ('abs','half'):
        print(typ,max([abs(q['z']) for q in compare if q['check']==typ]))
    print('max split sign / log Rhat',max(r['rhat_sign'] for r in direct),max(r['rhat_log'] for r in direct))
    for n in (3,4,5):
        for t in TIMES:
            print(n,t,' '.join('%+.4f(%.4f) z=%.1f %s'%(r['sign'],r['se'],r['snr'] or np.nan,r['weights']) for (i,j,k),r in ref.items() if n==i and t==j))
    store('scan.csv',totals);store('direct_abs.csv',direct);store('comparisons.csv',compare);store('slopes.csv',gaps)
    files=list(OUT.glob('*.py'))+list(OUT.glob('*.npz'))+list(OUT.glob('*.csv'))+[OUT/'finite.json',OUT/'boundaries.json',OUT/'plan.md']
    files+=[f for phase in PLANS for f in (OUT/phase).glob('*.npz')]
    from kernels import REF
    files+=[OUT.parent/'sector_sign_20261213'/'audit.py']+[REF/'dqcp_v2'/name for name in ('ed.py','operators.py','propagator.py','model.py')]
    import os
    info=dict(versions=[platform.platform(),sys.version,np.__version__,numba.__version__,scipy.__version__],
       threshold=float(threshold),max_z=float(max(tests)),independent_tests=m,
       sha256={os.path.relpath(p,OUT):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})
    (OUT/'checks.json').write_text(json.dumps(info,indent=1),encoding='utf-8')
