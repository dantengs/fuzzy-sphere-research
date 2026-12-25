"""Post-review numerical checks, for the inputs frozen before the review."""
from pathlib import Path
import math,importlib.util,io,contextlib,os,sys,csv,re,json
import numpy as np
from scipy.stats import chi2
root=Path(__file__).resolve().parent
out=root/'checks'
out.mkdir(exist_ok=True)
def load(name,folder,script):
    spec=importlib.util.spec_from_file_location(name,folder/script)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def save(file,rows):
    with (out/file).open('w',encoding='utf8',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
pa=root/'inputs'/'B'/'peer'
pb=root/'inputs'/'A'/'peer'
a=load('a',pa,'fit.py')
b=load('b',pb,'fit.py')
e=load('e',pa,'extract_v2.py')
assert (pa/'fig2.pdf').read_bytes()==(pb/'fig2.pdf').read_bytes()
assert (pa/'figs1.pdf').read_bytes()==(pb/'figs1.pdf').read_bytes()
aa=a.parse_a3(pa/'A3.txt')
bb=b.parse_b2(pb/'B2.txt')
before=os.getcwd()
try:
    os.chdir(pa)
    orig=e.color_dist
    e.color_dist=lambda x,y:0.0 if orig(x,y)<1e-7 else 1.0
    with contextlib.redirect_stdout(io.StringIO()) as buf:e.main()
finally:os.chdir(before)
(out/'A_strict_color.txt').write_text(buf.getvalue(),encoding='utf8')
cc=a.parse_a3(out/'A_strict_color.txt')
pairs,tests=[],[]
for (label,(name,t,t0)),labelB in zip(a.PANEL_META.items(),['fig2_a_Q_7/8_3/8']+b.S1_LABELS):
    assert b.PANEL_SPECS[labelB]==(t,t0)
    g_unit=1.-math.sin(math.pi*t0/2)/math.sin(math.pi*t/2)
    for j,n in enumerate(a.NORBS):
        for k in range(16):
            qa,sa=aa[label]['Q'][n][k],aa[label]['dQ'][n][k]
            qb,sb=bb[labelB]['Q'][j,k],bb[labelB]['S'][j,k]
            sc=cc[label]['dQ'][n][k]
            pairs.append(dict(panel=label,N=n,angle_1_based=k+1,Q_A=qa,Q_B=qb,sigma_A=sa,sigma_B=sb,sigma_A_strict_color=sc,abs_diff=abs(qa-qb)))
            assert abs(sc-sb)<6.1e-6 and abs(qa-qb)<6.1e-6
    for n in [25,49]:
        for data,case in [(aa,'submitted'),(cc,'strict_color')]:
            wb=a.compute_window_betas(data[label]['Q'],data[label]['dQ'],n)
            c1,c2,c3,D,se,red,info=a.fit_beta_curve_models(wb,g_unit)['cubic']
            # Independent least-squares check of original cubic, treating x as fixed.
            x=np.array([r['g_av'] for r in wb])
            y=np.array([r['beta'] for r in wb])
            sig=np.array([r['se'] for r in wb])
            mat=np.stack([x,x*x,x**3],axis=1)/sig[:,None]
            coeff,_,_,_=np.linalg.lstsq(mat,y/sig,rcond=None)
            grad=np.array([-4*coeff[2],2*coeff[1],-4*coeff[0]])
            np.testing.assert_allclose(coeff,[c1,c2,c3],rtol=1e-7)
            np.testing.assert_allclose(np.linalg.norm(grad@np.linalg.pinv(mat)),se,rtol=1e-7)
            scale=math.sqrt(max(1,red))
            tests.append(dict(panel=label,n_min=n,input=case,D=D,sigma=se,z=D/se,chi2_dof=red,dof=13,nominal_fit_p=chi2.sf(13*red,13),birge_factor=scale,z_scaled=D/se/scale,g_max=max(x),roots=info))
save('AB_data.csv',pairs)
save('A_cubic.csv',tests)
print('centers',len(pairs),'max diff',max(t['abs_diff'] for t in pairs))
print('changes',[(t['panel'],t['N'],t['angle_1_based']) for t in pairs if t['sigma_A']!=t['sigma_A_strict_color']])
for r in tests:
    if r['input']=='submitted':print(r['panel'],r['n_min'],*(round(r[col],4) for col in ['D','chi2_dof','z','z_scaled']),r['roots'])
checks=[]
for l in (pb/'B3.txt').read_text(encoding='utf8').splitlines():
    if l.startswith(('JOINT_S1 ','LOCAL_W8 ','GLOBAL_ODE ')):
        win,rs=l.split(': ',1)
        for key,m in json.loads(rs).items():
            checks.append(dict(window=win,model=key,k=m['k'],n=m['n'],chi2=m['chi2'],red_chi2=m['red_chi2'],p=m['p'],omega=m['params'].get('omega'),beta0=m['params'].get('beta0'),gi=m['params'].get('gi'),kappa=m['params'].get('kappa'),u_max_theta=m['params'].get('u_max_theta'),chi2_diag=m.get('chi2_diag')))
save('B_submitted.csv',checks)

