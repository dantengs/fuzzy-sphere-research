"""Independent audit of the archived comparisons. Read-only outside this directory."""
import csv
import hashlib
import json
import os
import sys
from datetime import datetime, timezone, timedelta
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
D = BASE/'var_scale_20261212'
M = BASE/(D.name+'_methods')
DIAG = BASE/(D.name+'_diagnosis')
ED = BASE.parent/'results/so5_ed_audit_20261212/ed.json'

def read(f):
    return json.loads(f.read_text(encoding='utf8'))

def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()

def save_csv(name, rows):
    with (OUT/name).open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def split_test(data, n, fold):
    # Projection and energy estimated without reference to ED or method outputs.
    use = data['id'] % 3 == fold
    curves = data['dJ'].real.sum(axis=1)
    X = curves[use]
    Y = curves[~use]
    idx = np.arange(6,16) if n == 8 else np.arange(7,19)
    t = .04 * idx
    h = np.linalg.pinv(np.column_stack((np.ones_like(t), -t)))[1]
    def choose(x):
        A = x.sum(axis=0)
        A = (A + A.transpose(0,2,1))/2
        vals, vecs = np.linalg.eig(np.linalg.solve(A[2], A[6]))
        assert np.max(np.abs(vals.imag)) < 1e-11 and vals.max() > 0
        v = vecs[:,vals.real.argmax()].real
        q = v[1]/v[0]
        z = x[:,idx]
        first, middle, last = z[:,:,0,0], z[:,:,0,1]+z[:,:,1,0], z[:,:,1,1]
        def sigma(s):
            a = s*q
            obs = first + a*middle + a*a*last
            total = obs.sum(axis=0)
            assert np.all(total > 0)
            # Time-independent normalization drops out of the slope.
            scores = obs @ (h/total)
            return np.std(scores, ddof=1)*np.sqrt(len(x))
        ref = sigma(0)
        grid = np.linspace(0, 1, 41)
        ratios = np.array([sigma(s)/ref for s in grid])
        def root(budget):
            cross = np.flatnonzero(ratios > budget)
            if len(cross) == 0:
                return 1.
            k = cross[0]
            return brentq(lambda s: sigma(s)/ref-budget,grid[k-1],grid[k],xtol=1e-13)
        return q*np.array([0,root(1.25),root(1.50),root(2.00),1]), ratios[::2]
    q, grid_ratios = choose(X)
    train_q = np.array([choose(np.delete(X,i,0))[0] for i in range(len(X))])
    def slopes(u,a):
        z = u[...,idx,:,:]
        a = a[...,None]
        y = z[...,0,0]+a*(z[...,1,0]+z[...,0,1])+a*a*z[...,1,1]
        assert np.all(y>0)
        return np.log(y) @ h
    val = Y.sum(axis=0)
    center = slopes(val,q)
    tr = slopes(val,train_q)
    va = slopes((val-Y)[:,None],q)
    err = np.sqrt((len(X)-1)*tr.var(0)+(len(Y)-1)*va.var(0))
    return [dict(N=n, training_remainder=fold, method=m, s=float(a/q[-1]),
                 E0=float(e), SE=float(se), variance_vs_raw=float((se/err[0])**2),
                 gevp_variance_over_method=float((err[-1]/se)**2))
            for m,a,e,se in zip(('raw','cap1.25','cap1.50','cap2.00','gevp'),q,center,err)],grid_ratios

def jk(x):
    return np.std(x)*np.sqrt(len(x)-1)

def uncertainty(seq):
    assert len(seq)==65
    return np.hypot(jk(seq[1:33]),jk(seq[33:]))

def check_table(ref):
    stress=read(M/'stress.json')
    mat=read(M/'matrix_results.json')['results']
    lag=read(M/'lag_results.json')
    with (M/'all_methods.csv').open(encoding='utf-8-sig', newline='') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len({tuple(r[k] for k in ('N','channel','method','window')) for r in rows})==176
    extended=[]
    for line, r in enumerate(rows,2):
        n,k,m,win=(r[key] for key in ('N','channel','method','window'))
        assert float(r['ED'])==ref[n][k]
        if r['SE']:
            np.testing.assert_allclose(float(r['z_vs_ED']),(float(r['E0'])-ref[n][k])/float(r['SE']))
        extra=dict(matrix_window_flags='',validation_jk_warnings_32='',validation_jk_solver_failures_32='',
                   refit_warnings_32='',forecast_warnings_33='',energy_status='',drift_from_004_to_012='',
                   drift_SE_fixed_weights='',drift_SE_joint='',drift_over_2SE_fixed='',drift_over_2SE_joint='',
                   lag_training_roots='',lag_SE_over_raw='',audit_note='')
        notes=[]
        if m in ('matrix2','matrix3'):
            count=m[-1]
            w={'from 0.04':'1','from 0.12':'3'}[win]
            pair=next(x for x in mat if x['size']==int(n) and x['channel']==k and x['K']==int(count))
            obs=pair['main' if w=='1' else 'late']
            series=stress[n][k]
            out=series[w][count]
            assert out['validation_flags']==obs['full']['flags']
            np.testing.assert_allclose(uncertainty(out['replicas']),out['energy']['se'],atol=1e-12,rtol=0)
            assert float(r['E0'])==out['energy']['value']
            assert bool(r['SE'])==out['convergence']
            if r['SE']:
                assert float(r['SE'])==out['energy']['se']
            a,b=series['1'][count],series['3'][count]
            delta=np.subtract(b['replicas'],a['replicas'])
            valid=all(x['convergence'] and 'solver' not in x['validation_flags'] for x in (a,b))
            ok=out['convergence'] and 'solver' not in out['validation_flags']
            fixed=pair['paired_delta_jk_raw']
            joint=uncertainty(delta)
            np.testing.assert_allclose([delta[0],joint],[pair['delta'],b['drift']['se']],atol=1e-11,rtol=0)
            fixed_ok=not pair['main']['jk_failed'] and not pair['late']['jk_failed']
            extra.update(matrix_window_flags=','.join(obs['full']['flags']) or 'none',
                         validation_jk_warnings_32=obs['jk_flagged'],validation_jk_solver_failures_32=obs['jk_failed'],
                         refit_warnings_32=len(out['train_refit_warnings']),forecast_warnings_33=out['forecast_warnings'],
                         energy_status='solver_complete' if ok else 'diagnostic_only_solver_failure',
                         drift_from_004_to_012=delta[0],drift_SE_fixed_weights=fixed if fixed_ok else '',
                         drift_SE_joint=joint if valid else '',drift_over_2SE_fixed=abs(delta[0])>2*fixed if fixed_ok else '',
                         drift_over_2SE_joint=abs(delta[0])>2*joint if valid else '')
            if not ok:
                notes.append('删组求解失败，中心值仅供诊断')
            other=set(pair['flags'])-set(obs['full']['flags'])-{'window'}
            if other:
                notes.append('仅另一窗触发 '+','.join(sorted(other)))
            if valid and (abs(delta[0])>2*fixed)!=(abs(delta[0])>2*joint):
                notes.append('窗口预警随误差口径改变')
            if not valid:
                notes.append('双窗至少一窗未收敛，不判漂移显著性')
            if out['forecast_warnings']:
                notes.append('预测预警见独立计数列')
        if m.startswith('lag_'):
            v=lag[m[4:]][n+'_'+k]
            roots=v['training'].get('eigenvalues')
            extra['lag_training_roots']=json.dumps(roots)
            if roots and (min(roots)<=0 or max(roots)>=1):
                notes.append('中心训练根超出双衰减范围')
            if r['SE']:
                extra['lag_SE_over_raw']=float(r['SE'])/v['main']['base']['se']
                notes.append('OK 仅表示数值可算')
        extra['audit_note']='。'.join(notes)
        extended.append(dict(original_line=line,**r,**extra))
    save_csv('audited_methods.csv',extended)
    return dict(rows=len(rows), matrix_rows=sum(bool(r['energy_status']) for r in extended),
                matrix_energy_solver_failure_lines=[r['original_line'] for r in extended if 'failure' in r['energy_status']],
                matrix_forecast_warning_lines=[r['original_line'] for r in extended if r['forecast_warnings_33']],
                matrix_changed_window_flag_lines=[r['original_line'] for r in extended if '窗口预警随' in r['audit_note']])

def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    hashes={BASE/k:v for k,v in read(M/'fits.sha256.json').items()}
    entries={D/k:v for v,k in (l.split(None,1) for l in (D/'SHA256SUMS').read_text().splitlines() if l.strip())}
    for p,expected in [*hashes.items(),*entries.items()]:
        assert sha(p)==expected,p
    comparison=[]
    ratios={}
    for n in (8,12):
        with np.load(D/f'new{n}.npz',allow_pickle=False) as z:
            for fold in range(3):
                block,grid=split_test(z,n,fold)
                comparison.extend(block)
                if fold==0:
                    ratios[str(n)]=grid
    prior=read(DIAG/'numbers.json')
    project=read(M/'project.json')
    rotations=read(M/'rotation.json')
    ref=read(ED)['values']
    grid_rows=[]
    nearest={}
    for n in ('8','12'):
        assert sha(D/f'new{n}.npz')==prior['sources'][f'new{n}.npz']
        scans=prior['dJ'+n]['sensitivity']
        assert len(scans)==len(ratios[n])==21
        gaps=[abs(t['value']-ref[n]['dJ']) for t in scans]
        for t,dist,factor in zip(scans,gaps,ratios[n]):
            grid_rows.append(dict(N=n,**t,SE_over_raw=t['se']/scans[0]['se'],training_budget_at_fixed_s=factor,
                                  ED=ref[n]['dJ'],abs_error=dist,rank_abs_error=sorted(gaps).index(dist)+1))
        nearest[n]=grid_rows[-len(scans)+int(np.argmin(gaps))]
    for row in comparison:
        n=str(row['N'])
        m=row['method']
        if row['training_remainder']==0:
            base=project[n]['dJ'][m]['primary']
            np.testing.assert_allclose([row['E0'],row['SE']],[base['value'],base['se']],atol=1e-10,rtol=0)
        rot=rotations[n]['dJ']['full']
        if m in rot['names']:
            np.testing.assert_allclose(row['E0'],rot['split_values'][row['training_remainder']][rot['names'].index(m)],atol=1e-10,rtol=0)
        row['ED']=ref[n]['dJ']
        row['abs_error']=abs(row['E0']-row['ED'])
    save_csv('dJ_splits.csv',comparison)
    save_csv('pre_design_scan.csv',grid_rows)
    matrix=read(M/'stress.json')['12']['tensor_T']
    checks=[t for t in read(M/'robust.json') if t['n']==12 and t['key']=='tensor_T']
    assert len({(t['fold'],t['shrink']) for t in checks})==len(checks)==9
    changes={}
    for index,series in matrix.items():
        a,b=[np.array(series[k]['losses']) for k in ('2','3')]
        changes[index]=dict(two=a[0],three=b[0],relative_drop=1-b[0]/a[0],delta=b[0]-a[0],SE=uncertainty(b-a))
        np.testing.assert_allclose([b[0]-a[0],uncertainty(b-a)],[series['change']['value'],series['change']['se']],atol=1e-12,rtol=0)
    js=rotations['12']['dJ']['summary']
    tracked=[D/'diagnostics.md',DIAG/'diagnose.py',DIAG/'numbers.json',M/'design.md',M/'project.py',M/'project.json',
             M/'stress.py',M/'rotation.py',M/'compare.py',M/'fits.sha256.json',M/'all_methods.csv',M/'REPORT.md',ED]
    timeline={p.relative_to(BASE.parent).as_posix():dict(sha256=sha(p),local_mtime=datetime.fromtimestamp(p.stat().st_mtime,timezone(timedelta(hours=8))).isoformat()) for p in tracked}
    results=dict(frozen_files_verified=len(hashes),data_files_verified=len(entries),source_files=timeline,
                 dJ_prior_nearest=nearest,dJ12_rotated_variance_ratio=(js['gevp']['se']/js['cap1.50']['se'])**2,
                 T12_prediction=changes,T12_nine_deltas=[t['change'] for t in checks],table=check_table(ref))
    (OUT/'checks.json').write_text(json.dumps(results,indent=2,allow_nan=False),encoding='utf8')
    print(results['table'],nearest,results['dJ12_rotated_variance_ratio'])

if __name__=='__main__':
    main()
