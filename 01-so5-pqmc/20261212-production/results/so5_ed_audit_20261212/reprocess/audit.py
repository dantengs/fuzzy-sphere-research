"""Verify recomputation and only then append same-size ED comparators."""
from fit import *
import math
def table(name):
    with (base/name).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_bytes())
def close(x,y,tol=5e-10):np.testing.assert_allclose(x,y,atol=tol,rtol=0)
def check_model():
    t=np.arange(1,26)*.04
    c=.72*np.exp(-1.3*t)*(1.+.047*np.exp(-3.4*t))
    R=np.exp(-np.abs(t[:,None]-t[None,:])/.17)*1e-4
    for rho in (0,.1,.3):
        W=weights(t,R,rho)
        for scale in (.01,1.,4.e5):
            v,ok=solve(t,np.log(scale*c),W)
            assert ok
            close(v[:3],[1.3,.047,3.4],2e-8)
        close(solve(t,-1.5*t,W,one=True)[0][0],1.5)
    # Explicit covariance leave-one formula and direct three-parameter GLS.
    rng=np.random.default_rng(591)
    x=rng.normal(size=(21,9))
    n=len(x)
    u=x-x.mean(axis=0)
    for i in range(n):
        V=(u.T@u-np.outer(u[i],u[i])*n/(n-1))*n/(n-2)
        close(V,n*np.cov(np.delete(x,i,axis=0).T))
    for rows in groups():
        r=rows[0]
        if r['N']!=12 or r['family']!='stage' or r['ch'] not in ('phi_perp','dJ','tensor_T','dT'):continue
        totals=replicas(rows)[0,1:]
        S=sum(np.array(g['M2'])[1:,1:]*g['n']/(g['n']-1) for g in rows)
        W=weights(t,S/np.outer(totals,totals))
        y=np.log(totals)
        v,ok=solve(t,y,W)
        # E and both positive shape parameters floated together, no analytic projection of E.
        f=lambda q:W@(y+q[0]*t-np.log1p(np.exp(q[1]-np.exp(q[2])*t)))
        opt=least_squares(f,[.99*v[0],np.log(v[1])+0.1,np.log(v[2])-.06],jac="cs",max_nfev=200,ftol=1e-12,gtol=1e-11,xtol=1e-12)
        assert abs(opt.cost*2-v[3])<1.e-7 and abs(opt.x[0]-v[0])<1.e-4
check_model()
s={(int(k['N']),k['arm'],k['quantity']):k for k in table('../stage1_vs_ed.csv')}
c={(int(k['N']),k['arm']):k for k in table('../current_vs_ed.csv')}
fits=table('fits.csv')
assert len(fits)==41*11
all_fit={(r['family'],int(r['N']),r['arm'],r['ch'],r['method']):r for r in fits}
for (fam,n,arm,k,m),r in all_fit.items():
    if m!='original' or arm=='pooled':continue
    close(float(r['E']),float(s[n,arm,k]['PQMC'] if fam=='stage' else c[n,arm]['J']))
chains=list(map(json.loads,(base/'chain_jk.jsonl').read_text(encoding='utf-8-sig').splitlines()))
assert len(chains)==5
for r in chains:
    n=r['N'];arm=r['arm']
    arms=['main','init_zeros'] if arm=='pooled' else [arm]
    assert r['hashes']==[digest(base.parent/'source'/('stage1_N%d_g1.0_%s.json'%(n,a))) for a in arms]
    for q,d in r['result'].items():
        x=d['values']
        for method,what in [('original','original'),('late','late'),('double_GLS','gls')]:
            close(x[what]['estimate'],float(all_fit['stage',n,arm,q,method]['E']),2e-7)
        if arm!='pooled':
            z=s[n,arm,q]
            for key,a,b in [('original','PQMC','chain_SE'),('late','late_diagnostic','late_SE')]:
                close([x[key]['estimate'],x[key]['se']],[float(z[a]),float(z[b])])
        for k,V in r['cov'].items():
            i=r['keys'].index(q)
            close(V[i][i],x[k]['se']**2,2e-8)
print('Baseline 34/34, stratified fits 20/20, jackknife and synthetic checks OK.')
f=load(base.parent/'ed.json')
ed=f['values']
for src in f['source']:assert digest(Path(src['path']))==src['sha256']
for r in fits:
    target=ed[r['N']][r['ch']]
    r.update(ED=target,delta=float(r['E'])-target)
write_csv('all_vs_ed.csv',fits)
comparison=[];diagnostics={}
for r in chains:
    n=r['N'];arm=r['arm']
    result=r['result']
    summary={}
    for method in ('original','delayed','late','gls','gls_minus_old','raw_drift','corrected_drift','inner_minus_outer'):
        V=np.array(r['cov'][method])
        x=np.array([result[k]['values'][method]['estimate'] for k in r['keys']])
        if method in ('original','delayed','late','gls'):x-=np.array([ed[str(n)][k] for k in r['keys']])
        summary[method]=dict(quadratic=float(x@np.linalg.solve(V,x)),max_abs_z=float(np.max(abs(x)/np.sqrt(V.diagonal()))))
    for k,v in result.items():
        target=ed[str(n)][k];y=v['values']
        z=dict(N=n,arm=arm,n=sum(r['ns']),ch=k,ED=target)
        weak=any(y[j]['estimate']<2*y[j]['se'] for j in ('ratio','gap'))
        z.update(invalid=v['invalid'],weak=weak)
        for m,p in y.items():
            z[m]=p['estimate'];z[m+'_se']=p['se']
            if m in ('original','delayed','late','gls'):
                z[m+'_diff']=p['estimate']-target
                z[m+'_z']=z[m+'_diff']/p['se']
        z['abs_error_ratio']=abs(z['gls_diff']/z['original_diff'])
        z['se_ratio']=z['gls_se']/z['original_se']
        z['paired_z']=z['gls_minus_old']/z['gls_minus_old_se']
        z['peak_share']=y['gls']['largest_share']
        comparison.append(z)
    if n==12:
        rr=result['phi_perp']['values']['ratio']
        summary['phi_fitted_other_weight']=[rr['estimate']/(1+rr['estimate']),rr['se']/(1+rr['estimate'])**2]
    diagnostics[str(n)+'_'+arm]=summary
    print(n,arm,'quadratic forms',*[round(v['quadratic'],3) for v in summary.values() if isinstance(v,dict)])
write_csv('comparison.csv',comparison)
sf=Path(next(s['path'] for s in f['source'] if s['N']==12 and 'fig3_m2' in s['path']))
p,=[v for v in table(sf) if float(v['g'])==1 and int(v['N'])==12 and v['status']=='ok']
diagnostics['ed_phi_other_weight']=1-float(p['A_phi'])**2/float(p['m2_component'])
(base/'diagnostics.json').write_text(json.dumps(diagnostics,indent=2),encoding='utf-8')
print('ED records checked:',len(f['source']),'phi residue',diagnostics['ed_phi_other_weight'])

