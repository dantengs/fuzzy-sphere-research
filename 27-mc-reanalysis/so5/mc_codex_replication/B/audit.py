"""Read-only numerical audit of fits and per-start files. No re-selection."""
from run import OUT, savecsv, jsonstr
from models import Fit, PANEL, TASK, Y, QS, data, correlations
from starts import PARENTS
import numpy as np
from pathlib import Path
import csv, json, hashlib

PAIRS={
    'local': [('plain','boot_nofs','cfp_nofs_6p'), ('eight','boot_fs_any','cfp_fs_8p'),
              ('flex','boot_fs_any','cfp_fs_10p'), ('branch','boot_fs_in','boot_fs_out')],
    'global':[('plain','ode_nofs_boot4','ode_nofs_cfp4'), ('cubic','ode_fs_cub_boot','ode_fs_cub_cfp'),
              ('flex','ode_fs_qrt_boot_any','ode_fs_qrt_cfp'), ('branch','ode_fs_qrt_boot_in','ode_fs_qrt_boot_out')],
    'joint':[('plain','j_boot_nofs','j_cfp_nofs'),('flex','j_boot_fs_any','j_cfp_fs_strict'),
             ('branch','j_boot_fs_in','j_boot_fs_out')]
}


def main():
    for fname in ['freeze.json',OUT/'version.json']:
        for p,h in json.loads(Path(fname).read_text())['sha256'].items():
            assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
    assert Path('fits.csv').read_bytes()==(OUT/'fits.csv').read_bytes()
    rows=list(csv.DictReader(open('fits.csv')))
    Q,E=data()
    R,S,lam,Z=correlations(Q,E)
    # Independent trend check: weighted power basis and explicit loops.
    from models import TH
    raw=[]
    for i in range(2,8):
        diffs=[]
        for m in range(1,5):
            e=E[i,:,m]
            c=np.polyfit(TH,Q[i,:,m],4,w=1./e)
            diffs.append((Q[i,:,m]-np.polyval(c,TH))/e)
        raw.extend(np.array(diffs).T)
    raw=np.array(raw)
    W=(raw-raw.mean(0))/raw.std(0)
    S2=np.corrcoef(raw.T)
    sh=sum(np.linalg.norm(np.outer(z,z)-S2)**2 for z in W)/(96*66*np.linalg.norm(S2-np.eye(4))**2)
    R2=S2+np.clip(sh,.05,1)*(np.eye(4)-S2)
    assert np.max(abs(R-R2))<1.e-10
    groups={}
    prediction=[]
    checks=[]
    failed=[]
    ntrial=0
    guards=0
    for record in rows:
        block,panel,model=(record[key] for key in ['block','panel','model'])
        nmin=int(record['Nmin'])
        group_id=(block,panel,nmin)
        groups.setdefault(group_id,{})[model]=record
        f=Fit(block,panel,nmin,model,Q,E,R)
        p=json.loads(record['params'])
        w=np.array([p[name] for name in f.names])
        key=dict(block=block,panel=panel,Nmin=nmin,model=model)
        path,=OUT.glob('*_'+block+'_'+panel+'_'+str(nmin)+'/'+model+'.json')
        log=json.loads(path.read_text())
        trials=log['trials']
        assert f.seed==log['seed'] and log['fields']==f.names and log['bounds']==f.bounds
        assert len(trials)==int(record['n_trials'])==(16 if f.global_fit else 32 if f.joint else 24)+1+len(PARENTS.get(model,[]))
        assert all((np.array(t['x0'])>=f.lo).all() and (np.array(t['x0'])<=f.hi).all() for t in trials)
        ntrial+=len(trials)
        guards+=sum(t['guard_rejections'] for t in trials)
        for t in trials:
            if not t['success']:
                failed.append(dict(**key,start=t['start'],status=t['status'],chi2=t['chi2']))
        best=min([t for t in trials if t['valid']],key=lambda t:t['chi2'])
        assert np.array_equal(w,np.array(best['x']))
        assert np.all(w>=f.lo) and np.all(w<=f.hi)
        result=f.full(w,24) if f.global_fit else f.near(w)
        pred,J,z,fs,den=result
        residual=(pred-f.target)/f.sigma
        if f.joint:
            chi_check=sum(v@np.linalg.solve(R2,v) for v in residual.reshape(-1,4))
        else:
            chi_check=np.sum(residual**2)
        assert abs(chi_check-float(record['chi2']))<1.e-7
        assert int(record['n'])==f.target.size and int(record['k'])==len(p)==f.k
        assert abs(chi_check+2*len(p)-float(record['AIC']))<1.e-7
        assert all(float(record['chi2'])<=float(groups[group_id][pr]['chi2'])+1.e-6 for pr in PARENTS.get(model,[]))
        jac=f.jac(w)
        h=1.e-6
        # Second-order one-sided checks near a bound, e.g. Nordic kappa = 0.
        def difference(i,e):
            side=1 if w[i]-h<f.lo[i] else -1 if w[i]+h>f.hi[i] else 0
            if not side:
                return (f.fun(w+h*e)-f.fun(w-h*e))/(2*h)
            return side*(-3*f.fun(w)+4*f.fun(w+side*h*e)-f.fun(w+2*side*h*e))/(2*h)
        fd=np.array([difference(i,e) for i,e in enumerate(np.eye(f.k))]).T
        assert np.isfinite(fd).all() and np.isfinite(jac).all()
        rel=np.max(abs(jac-fd)/(1+abs(jac)))
        check=dict(**key,chi_check=chi_check,max_jac_scaled=rel)
        if f.global_fit:
            check['U_decreasing_intervals']=int(np.sum(np.diff(w[:16])<0))
        if f.joint:
            for j in range(4):
                slope=-p.get('a'+str(j),1)+2*p['d'+str(j)]*z
                check['Qz_min_'+str(j)]=slope.min()
                check['Qz_max_'+str(j)]=slope.max()
        checks.append(check)
        for a in np.ndindex(residual.shape):
            i,j=a[:2]
            m=a[2] if f.joint else None
            # All exported predictions are expressed as Q. Whitened residuals stay in fits.csv.
            observed=f.target[a] if f.joint else 1-f.target[a]
            fit=pred[a] if f.joint else 1-pred[a]
            corr=fs[a] if f.joint else -fs[a]
            prediction.append(dict(**key,N=f.N[i],j=17-f.na+j,observable=PANEL[m+1] if f.joint else f.panel,
                              Q=observed,sigma=f.sigma[a],Q_fit=fit,FS_in_Q=corr,flow=z[i,j],
                              unwhitened_residual=(fit-observed)/f.sigma[a]))
    assert len(groups)==24 and len(rows)==198
    comparisons=[]
    for (b,p,n),d in groups.items():
        assert set(d)==set(TASK[b])
        for kind,m1,m2 in PAIRS['joint' if b.startswith('joint') else b]:
            a,c=d[m1],d[m2]
            comparisons.append(dict(block=b,panel=p,Nmin=n,pair=kind,left=m1,right=m2,
                chi2_left=a['chi2'],nu_left=a['nu'],p_left=a['p'],omega_left=a['omega'],
                chi2_right=c['chi2'],nu_right=c['nu'],p_right=c['p'],omega_right=c['omega'],
                dchi_right_minus_left=float(c['chi2'])-float(a['chi2']),
                dAIC_right_minus_left=float(c['AIC'])-float(a['AIC'])))
    savecsv('contrasts.csv',comparisons)
    savecsv('predictions.csv',prediction)
    savecsv('checks.csv',checks)
    savecsv('nonconverged_starts.csv',failed)
    summary=dict(nfit=len(rows),ntrials=ntrial,failed_or_maxeval=len(failed),
                 invalid_trial_steps=guards,max_dR=abs(R-R2).max(),max_jac_scaled=max(c['max_jac_scaled'] for c in checks),
                 max_abs_dchi=max(abs(float(a['chi2'])-b['chi_check']) for a,b in zip(rows,checks)),
                 predictions=len(prediction),max_dop853_sigma=max(float(r['dop853_max_sigma']) for r in rows),
                 max_dop853_dchi=max(abs(float(r['dchi_dop'])) for r in rows),
                 max_rk192_sigma=max(float(r['rk192_max_sigma'] or 0) for r in rows),
                 max_rk192_dchi=max(abs(float(r['dchi192'] or 0)) for r in rows),
                 selected_converged=sum(r['converged']=='True' for r in rows))
    Path('audit.json').write_text(jsonstr(summary))
    print(jsonstr(summary))


if __name__=='__main__':
    main()
