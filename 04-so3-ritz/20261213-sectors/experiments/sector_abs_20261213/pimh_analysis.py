from pimh import PLAN,KEYS,OUT,DT,ROOT2,np
from analyse import se,comp,store,csv,st

def rhat(a):
    z=np.concatenate(np.split(a,2,axis=1),axis=0)
    m=z.shape[1]
    # B = m * var(chain means), so B/m is the variance of those means.
    return np.sqrt(1-1/m+z.mean(1).var(ddof=1)/z.var(1,ddof=1).mean())
def metrics():
    baseline={(int(r['n']),float(r['theta']),r['sector']):r for r in csv.DictReader((OUT/'scan.csv').open()) if r['phase']=='main'}
    out=[]
    for n,ls,chains,burn,keep,pop in PLAN:
        rec=[]
        for c in range(chains):
            with np.load(OUT/'pimh'/f'n{n}_{c:03d}.npz') as f:
                assert f['seed']==ROOT2 and f['idx']==c and tuple(f['layers'])==ls and tuple(f['keys'])==KEYS[:3]
                s=f['states']; p=f['proposals']
                assert np.max(abs(s[...,4]))<1.e-7
                assert np.array_equal(s[1:,:,:,:5],np.where(s[1:,:,:,5:]>0,p[1:],s[:-1,:,:,:5]))
                rec.append(s[burn:])
        history=np.stack(rec)
        for i,l in enumerate(ls):
            for j,key in enumerate(KEYS[:3]):
                data=history[:,:,i,j]
                phase=data[:,:,1]; logabs=data[:,:,2]; rb=data[:,:,3]
                c=phase.mean(axis=1); cond=rb.mean(axis=1)
                mu,err=c.mean(),se(c)
                cond_mu,cond_se=cond.mean(),se(cond)
                t=round(l*DT,6)
                b=baseline[(n,t,key)]
                base=(float(b['sign']),float(b['se']))
                def drift(x):
                    u,v=np.split(x,2,axis=1)
                    y=(u-v).mean(axis=1)
                    return y.mean()/se(y)
                out.append(dict(n=n,theta=t,sector=key,chains=chains,pop=pop,burn=burn,keep=keep,
                    sign=mu,se=err,snr=abs(mu)/err,conditional=cond_mu,conditional_se=cond_se,
                    acceptance=data[:,:,5].mean(),approx_ess=(1-mu**2)/err**2,split_Rhat=rhat(phase),
                    split_logabs_Rhat=rhat(logabs),split_RB_Rhat=rhat(rb),drift_z=drift(phase),logabs_drift_z=drift(logabs),
                    z_against_main=comp(base,(mu,err)),z_cond_against_main=comp(base,(cond_mu,cond_se))))
    store('pimh.csv',out)
    print('max absolute crosscheck z',max(abs(r[k]) for r in out for k in ('z_against_main','z_cond_against_main','drift_z','logabs_drift_z')))
    print('additional comparisons 1% Bonferroni',st.norm.isf(.01/(2*4*len(out))))
    for r in out:
        print(r['n'],r['theta'],r['sector'], ' '.join('%.4g'%r[k] for k in ('sign','se','conditional','conditional_se','acceptance','approx_ess','split_Rhat','split_logabs_Rhat','split_RB_Rhat','z_cond_against_main')))
if __name__=='__main__':metrics()
