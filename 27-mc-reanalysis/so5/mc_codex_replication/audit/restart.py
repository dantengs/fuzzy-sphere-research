"""Post-submission diagnosis, separate from the sealed fits.

For each of the eight flagged discrepancies, polish both stored vectors on
both sets of observations, fixing the model and using the same feasible set.
Report, but do not optimize through, an invalid trigonometric branch.
"""
from rescore import *
from new_check import names
from scipy.optimize import least_squares

def bounds(key,arr):
    a,block,p,n,m=key
    if a=='B':
        assert m=='cfp_fs_10p'
        return np.array([[.15,.008,.05,-.35,-1.5,-2.5,1,-.5,-1.5,-2],
                         [.65,.4,25,.35,.5,2.5,4,.5,1.5,2]])
    if block=='global':
        assert m=='ODE_CFP_FS(12p)'
        q,w=arr[:,PANELS.index(p),-1]
        ctr=np.linalg.lstsq(chebvander(NORM(THETA),4)/w[:,None],(1-q)/w,rcond=None)[0]
        h=np.array([.15,.2,.15,.1,.1])
        return np.array([np.r_[.10,.03,.05,1,-.4,-1.5,-2,ctr-h],np.r_[.85,.60,25,4,.4,1.5,2,ctr+h]])
    assert m in ['Joint_CFP_noFS','Joint_CFP_FS']
    b=np.array([[-2.5,-8,-8,.05,1],[2.5,2,8,15,4]])
    return b[:,:4] if 'noFS' in m else b

def check():
    ref=prior()
    cand={newkey(a,r):r for a in 'AB' for r in records(ROOT/a/'fits.csv')}
    logs=[]
    chosen=[d for d in records(HERE/'ordered_differences.csv') if abs(float(d['residual_delta']))>.1]
    assert len(chosen)==8
    for d in chosen:
        a=d['route']
        key=(a,d['block'],d['panel'],int(d['Nmin']),d['model'])
        b=cand[key]
        p=json.loads(b['params'])
        new=np.array([p[s] for s in names(key,p)])
        old=ref[key][1]
        for obs,arr in [('Gemini',data(a)),('Codex',data(a,ROOT/a/'points.csv'))]:
            R=correlation(a,arr)[0]
            lo,hi=bounds(key,arr)
            k=int(b['k'])
            def compute(x):
                return score(key,x,arr,R,k,return_residual=True)
            def fun(x):
                y,info=compute(x)
                if info['guard'] or not np.all(np.isfinite(y)):
                    return np.full_like(y,1.e7)
                return y
            for source,x in [('Gemini',old),('Codex',new)]:
                assert np.all(x>=lo-1.e-10) and np.all(x<=hi+1.e-10)
                _,start=compute(x)
                row=dict(zip(('route','block','panel','Nmin','model'),key))
                row.update(input=obs,start_from=source,initial_chi2=start['chi2'] if not start['guard'] else '',
                           start_guard=start['guard'],status='invalid_branch',nfev='',optimality='',chi2='',final='',bound='',
                           Codex_near_count=b.get('nrepeat',b.get('near_1e_3')),Codex_best_start=b['start'])
                if not start['guard']:
                    fit=least_squares(fun,np.clip(x,lo,hi),jac='3-point',bounds=(lo,hi),method='trf',x_scale='jac',
                                      ftol=1.e-12,xtol=1.e-12,gtol=1.e-12,max_nfev=3000)
                    _,end=compute(fit.x)
                    assert not end['guard']
                    row.update(status=fit.status,nfev=fit.nfev,optimality=fit.optimality,chi2=end['chi2'],
                               final=json.dumps(fit.x.tolist()),bound=json.dumps(fit.active_mask.tolist()))
                logs.append(row)
        print(key,[(r['input'][0],r['start_from'][0],r['status'],round(r['chi2'],5) if r['chi2']!='' else '-') for r in logs[-4:]])
    save('restart_results.csv',logs)
    matches=[]
    results=records(HERE/'fit_comparison.csv')
    for panel in PANELS:
        for nmin in ('25','49'):
            sub={r['model']:r for r in results if r['route']=='B' and r['panel']==panel and r['Nmin']==nmin}
            real,slow=sub['boot_fs_any'],sub['cfp_fs_10p']
            old_delta=float(real['Gemini_AIC'])-float(slow['Gemini_AIC'])
            new_delta=float(real['Codex_AIC'])-float(slow['Codex_AIC'])
            matches.append(dict(panel=panel,Nmin=nmin,old_real=real['Gemini'],new_real=real['Codex'],
                                old_cfp=slow['Gemini'],new_cfp=slow['Codex'],old_delta_AIC=old_delta,
                                new_delta_AIC=new_delta,changed_sign=int(old_delta*new_delta<0)))
    save('local_full_pairs.csv',matches)
    print('10p changes',[(r['panel'],r['Nmin'],round(r['old_delta_AIC'],3),round(r['new_delta_AIC'],3)) for r in matches if r['Nmin']=='49'])

if __name__=='__main__':check()

