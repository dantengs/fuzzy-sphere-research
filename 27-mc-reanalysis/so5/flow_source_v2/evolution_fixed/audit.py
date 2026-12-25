"""Read-only re-evaluation of the frozen solutions with direct ODE integration."""
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
import json, hashlib, collections, csv
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.stats import chi2
for path in ['RUN.lock.json','RESULTS.lock.json']:
    for f,h in json.loads(Path(path).read_text())['hashes'].items():
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
results=json.loads(Path('results.json').read_text())
attempts=[json.loads(line) for line in Path('trials.jsonl').read_text().splitlines()]
data=np.loadtxt('input.csv',delimiter=',',skiprows=1)
assert len(results)==36 and len(attempts)==900
checks=[]
rows=[]
window=[]
for g in results:
    key=g['group']
    theta=np.array(g['theta'])
    raw=data[np.isin(data[:,0],g['ns']) & np.isin(data[:,1],theta)].reshape(-1,len(theta),4)
    L=np.sqrt(raw[:,0,0])
    t=np.log(L/L[-1])
    q=1-raw[:,:,2]
    sigma=raw[:,:,3]
    base=g['fits'][g['best']]
    assert g['best']=='general'
    short=dict(group=key,chi=base['chi'],nu=base['nu'],p=base['p'],p2=base['p_double'],D=base['D'],omega=base['omega'],
               boundary=' '.join(base['edges']),reach=' '.join(str(z['r']) for z in base['roots'] if z['reachable']))
    for name,f in g['fits'].items():
        candidates=[r for r in attempts if r['group']==key and r['branch']==name]
        assert len(candidates)==(4 if name=='general' else 3)
        row=dict(group=key,branch=name,attempts=len(candidates),valid_count=sum(r['valid'] for r in candidates))
        rows.append(row)
        short['delta_'+name]=None if not f else f['delta']
        if not f:
            assert row['valid_count']==0
            continue
        assert min(rec['chi'] for rec in candidates if rec['valid'])==f['chi']
        xx=dict(zip(f['names'],f['x']))
        u=np.array([xx[f'u{i+1}'] for i in range(len(theta))])
        a,b,c=f['abc']
        def ode(t,z): return a+(z-.5)*(b+c*(z-.5))
        sol=solve_ivp(ode,(0,t[0]),u,method='DOP853',t_eval=t[::-1],atol=1e-13,rtol=1e-13)
        assert sol.success
        y=sol.y.T[::-1]
        if g['corr']=='linear':
            amp=xx['A1']+xx['A2']*(theta-theta[[0,-1]].mean())*2/np.ptp(theta)
        elif g['corr']=='free':
            amp=np.array([xx[f'A{i+1}'] for i in range(len(theta))])
        else: amp=np.zeros_like(theta)
        pred=y+amp*(L[0]/L[:,None])**(f['omega'] or 0.)
        stat=np.sum(((q-pred)/sigma)**2)
        err=np.max(abs(pred-f['pred']))
        rel=abs(stat-f['chi'])/max(1,stat)
        assert err<1e-7 and rel<1e-7 and np.all((0<y)&(y<1))
        assert abs(chi2.sf(stat,q.size-len(xx))-f['p'])<1e-7
        for z in f["roots"]:
            assert abs(ode(0,z["r"]))<1e-7
            assert abs(z["s"]-(b+2*c*(z["r"]-.5)))<1e-7
            assert z["reachable"]==(u.min()<z["r"]<u.max())
        if name.startswith("global"): assert f['D']<0
        if name.startswith("physical"): assert not any(z['physical'] for z in f['roots'])
        checks.append((float(err),float(rel),float(f['matrix_check'])))
        row.update({k:f[k] for k in ['status','nfev','optimality','rank','chi','nu','p','p_double','delta','competitive',
            'competitive_double','omega','omega_se','D','D_se','max_standard_residual','max_correction','max_size_correction',
            'max_raw_size_change','first_future_ratio']})
        row.update(a=a,b=b,c=c,roots=json.dumps(f["roots"]),boundary=' '.join(f['edges']),
                   max_prediction_error=err,relative_chi_error=rel)
    window.append(short)

for name,rr in [('windows.csv',window),('branches.csv',rows)]:
    with open(name,'w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=rr[0].keys())
        writer.writeheader()
        writer.writerows(rr)
def groups(crit):
    return [g['group'] for g in results if any(f and crit(f) for f in g['fits'].values())]
summary=dict(attempts=len(attempts),valid=sum(r['valid'] for r in attempts),status=collections.Counter(t.get('status') for t in attempts),
     failures=collections.Counter(str(t.get('reason')) for t in attempts if not t['valid']),
     checked=len(checks),unavailable=len(rows)-len(checks),worst_ode_prediction=max(a for a,b,c in checks),
     worst_ode_relative_chi=max(b for a,b,c in checks),worst_matrix_check=max(c for a,b,c in checks),
     not_converged=[r['group']+' '+r['branch'] for r in rows if r.get("status")==0])
for tag in ['competitive','competitive_double']:
    summary[tag]=dict(any=groups(lambda f:f[tag]),no_real=groups(lambda f:f[tag] and f['kind']=='complex'),
                      reachable=groups(lambda f:f[tag] and any(z['reachable'] for z in f['roots'])))
Path('audit.json').write_text(json.dumps(summary,indent=2))
print(json.dumps({k:v for k,v in summary.items() if not k.startswith('competitive')}))

