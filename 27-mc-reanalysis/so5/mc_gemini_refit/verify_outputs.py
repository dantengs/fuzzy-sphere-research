"""Validate the unmodified Gemini source, readouts, solver selections and reported tables."""
from pathlib import Path
import os,json,csv,re,importlib.util,hashlib
import numpy as np
from scipy.stats import chi2
from verify_receipts import check
root=Path(__file__).resolve().parent
def load(i):
    src=root/i/'fit_v2.py'
    raw=json.loads((root/'receipts'/f'{i}1_response.json').read_text(encoding='utf8'))['result']['response']
    code=re.search(r'\x60\x60\x60python\s*\n([\s\S]*?)\n\x60\x60\x60',raw)[1]
    assert src.read_text(encoding='utf8').strip()==code.strip()
    spec=importlib.util.spec_from_file_location('analyst'+i,src)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def save(name,rows):
    with (root/name).open('w',encoding='utf8',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def compare():
    a,b=load('A'),load('B')
    orig=Path.cwd()
    try:
        os.chdir(root/'A')
        da=a.load_all_data()
        with np.load('extracted.npz') as chk:
            for k in da:
                for col in ('Q','S'):np.testing.assert_array_equal(da[k][col],chk[k+'_'+col])
    finally:os.chdir(orig)
    db=b.parse_b2(root/'B/B2.txt')
    np.testing.assert_allclose(a.THETAS,b.THETAS)
    np.testing.assert_array_equal(a.NORBS,b.NORBS)
    rows=[]
    for key1,key2 in zip([t[1] for t in a.PANELS_SPEC],['fig2_a_Q_7/8_3/8']+b.S1_LABELS):
        assert tuple(da[key1]['gpair'])==b.PANEL_SPECS[key2]
        for idx,n in enumerate(a.NORBS):
            for j in range(16):
                q1,s1=(da[key1][k][idx,j] for k in ['Q','S'])
                q2,s2=(db[key2][k][idx,j] for k in ['Q','S'])
                rows.append(dict(panel=key1,N=int(n),angle_1_based=j+1,Q_A=q1,Q_B=q2,sigma_A=s1,sigma_B=s2,abs_dQ=abs(q1-q2),abs_dsigma=abs(s1-s2)))
    assert len(rows)==640
    save('matched_data.csv',rows)
    print('640 points, max absolute differences Q, sigma:',max(t['abs_dQ'] for t in rows),max(t['abs_dsigma'] for t in rows))
def fits(i):
    path=root/i
    jobs=json.loads((path/'solver_status.json').read_text(encoding='utf8'))
    assert [r['idx'] for r in jobs]==list(range(len(jobs)))
    seq=iter(jobs)
    rows=[]
    for line in (path/(i+'_refit.txt')).read_text(encoding='utf-8-sig').splitlines():
        if not line.startswith(('LOC_W8 ','GLB_ODE ','GLOB_ODE ','JOINT_S1_W8 ','J_S1 ')):continue
        desc,payload=line.split(': ',1)
        results=json.loads(payload)
        nmin=int(desc.split('N>=')[-1])
        typ=desc.split()[0]
        local=typ.startswith('LOC')
        joint=typ.startswith('J')
        panel='all_S1' if joint else desc.split()[1].split('_Q_')[0]
        angles=9 if local or joint else 16
        if 'W6_' in desc:angles=6
        pts=(6 if nmin==25 else 5)*angles*(4 if joint else 1)
        if i=='A':
            job=next(seq)
            assert job['output']==results and job['mode']==nmin
        for model,t in results.items():
            if i=='B':
                job=next(seq)
                assert job['output']==t and job['mode']==model
            pick=job['picked'][model] if i=='A' else job['picked']
            assert pick and pick['status']>0
            k=pts-t['dof']
            if i=='A':assert k==t['k']
            c2=t['chi2'] if i=='A' else t['c2']
            assert abs(pick['chi2']-c2)<=0.00501 and abs(t['aic']-c2-2*k)<.001
            p=chi2.sf(pick['chi2'],t['dof'])
            if i=='B':assert abs(p-t['p'])<0.0051*p+1e-280
            par=t.get('par',t)
            rows.append(dict(analyst=i,block=typ,panel=panel,angles=angles,N_min=nmin,model=model,n=pts,k=k,chi2=c2,dof=t['dof'],red_chi2=t.get('rchi2',t.get('rc2')),AIC=t['aic'],nominal_p=p,omega=par.get('om'),job=job['idx'],status=pick['status'],active_parameter_indices=str(pick['active'])))
    assert next(seq,None) is None and len(rows)==(100 if i=='A' else 198)
    assert 'All tasks complete, order and RNG checked.' in (path/(i+'_run1.log')).read_text(encoding='utf-8-sig')
    print(i,len(rows),'rows, selected optimizer statuses >0. Budget hits / solver calls',sum(j['all_status'].count(0) for j in jobs),sum(len(j['all_status']) for j in jobs))
    for r in rows:
        if r['N_min']==49 and ((r['angles']==9 and r['panel']=='all_S1' and r['model'] in ('Joint_MC_FS','Joint_CFP_FS','Joint_DQCP079_FS','j_boot_fs_any','j_cfp_fs_strict')) or (r['panel']=='fig2_a' and 'DQCP' in r['model'])):print(i,r['model'],r['chi2'],r['dof'],round(r['nominal_p'],5),r['AIC'])
    return rows
if __name__=='__main__':
    check()
    compare()
    save('model_results.csv',fits('A')+fits('B'))

