"""Conditional design sensitivity, using paired noiseless reference trajectories.
All proposed measurements are artificial. No Monte Carlo chain is generated.
"""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[name]='1'
import sys,csv,json,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parent
src=root/'inputs'
sys.path.insert(0,str(src))
import models as M
for name,h in json.loads((src/'checks.json').read_text()).items():
    assert hashlib.sha256((src/name[2:]).read_bytes()).hexdigest()==h
cwd=Path.cwd()
os.chdir(src)
Q,E=M.data()
os.chdir(cwd)
R=M.correlations(Q,E)[0]
with (src/'fits.csv').open() as f:
    raw=list(csv.DictReader(f))
# The same ratio from the main figure and the supplement is not stacked.
groups=[
('local','fig2_a','boot_fs_any','cfp_fs_10p'),
('joint9','all_S1','j_boot_fs_any','j_cfp_fs_strict'),
('global','fig2_a','ode_fs_qrt_boot_any','ode_fs_qrt_cfp'),
('local','figs1_r3','boot_fs_any','cfp_fs_10p'),
('joint6','all_S1','j_boot_fs_any','j_cfp_fs_strict'),
]
future=[273,385,545,769,1089,1537]
angles={'edge':[13,14,15,16],'sparse':[8,11,13,14,16],'wide':list(range(8,17)),'end':[16]}
schedule={'base':[], 'repeat':[97,137,193], 'single':[385], 'bridge':[193,273,385],
    'two':[385,769],'ladder':[193,385,769], 'long':[193,385,769,1537]}
def fileout(name,rows):
    with (root/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def build(group,side):
    block,panel,*pair=groups[group]
    name=pair[side]
    row,=[r for r in raw if r['block']==block and r['panel']==panel and r['model']==name and r['Nmin']=='49']
    f=M.Fit(block,panel,49,name,Q,E,R)
    par=json.loads(row['params'])
    w=np.array([par[n] for n in f.names])
    assert abs(np.sum(f.fun(w)**2)-float(row['chi2']))<1.e-6
    return f,w
def extend(f,ns):
    f.N=np.asarray(ns)
    f.t=np.log(np.asarray(ns)/193.)*.5
    f.T=f.t[:,None]
    # The legacy RK routine starts at time[0]=0 and returns rows in reverse order.
    assert ns[-1]==193
    f.times=f.t[::-1].copy()
    f.last=None
def pred(f,w):
    if f.global_fit:
        return f.full(w,24)
    if f.real:
        u=f.design@w[:3]
        if np.min(1.-w[f.ind['h']]*np.expm1(M.Y*f.T)*u/M.Y)<=1.e-8:return None
    else:
        b=w[f.ind['b']]
        k=w[f.ind['kappa']]
        ph=np.arctan((f.design@w[:3])*np.sqrt(k/b))-np.sqrt(b*k)*f.T
        if np.max(abs(ph))>=np.pi/2-1.e-8:return None
    return f.near(w)

def independent(f,w):
    d=dict(zip(f.names,w))
    t=f.t
    if f.global_fit:
        u=w[:16]
        if f.real:
            def rhs(t,z):
                return z*(z-f.r)*(M.Y/f.r+d['b1']*(z-f.r)+d['b2']*(z-f.r)**2)
        else:
            def rhs(t,z):
                g0=d['g0']
                return -d['k0']*z*((z-g0)**2+d['gi']**2)*(1+d['s']*(z-g0)/max(g0,.9-g0))
    else:
        u=d['p0']+d['p1']*f.x+d['p2']*f.x**2
        if f.real:
            def rhs(t,z):return M.Y*z+d['h']*z*z
        else:
            def rhs(t,z):return -d['b']-d['kappa']*z*z
    z=np.stack([solve_ivp(rhs,[0,h],u,rtol=2e-12,atol=1.e-14,method='DOP853').y[:,-1] if h else u for h in t])
    fs=np.exp(-d['omega']*t[:,None])
    if f.global_fit:
        return z+fs*(d['c0']+d['c1']*u+d['c2']*u**2)
    if f.joint:
        return np.stack([(M.QS[m+1] if f.real else d[f'q{m}'])-d.get(f'a{m}',1.)*z+d[f'd{m}']*z*z+
                           fs*(d[f'C{m}']+d[f'D{m}']*f.x) for m in range(4)],axis=2)
    return (f.r if f.real else d['g0'])+z+fs*(d['c0']+d['c1']*f.x+d['c2']*u)
def trajectories():
    out=[]
    for gi,(block,panel,*_) in enumerate(groups):
        values=[]
        ns=[49,69,97,137]+future+[193]
        for side in [0,1]:
            f,w=build(gi,side)
            extend(f,ns)
            sol=pred(f,w)
            assert sol is not None,(gi,side)
            p=sol[0]
            err=np.max(abs(p-independent(f,w)))
            print(gi,side,'integration max diff',err,'range',p.min(),p.max())
            assert err<1.e-6
            values.append(p if f.joint else (1-p)[:,:,None])
        for i,n in enumerate(ns):
            for k,j in enumerate(range(17-f.na,17)):
                for m in range(values[0].shape[2]):
                    ra,sl=(v[i,k,m] for v in values)
                    out.append(dict(group=gi,block=block,panel='figs1_r'+str(m) if f.joint else panel,
                             N=n,j=j,theta_pi=M.TH[j-1]/np.pi,Q_real=ra,Q_slow=sl,delta_Q=ra-sl,
                             both_in_range=int(0<ra<1 and 0<sl<1)))
    fileout('conditional_predictions.csv',out)
if __name__=='__main__' and 'predict' in sys.argv:trajectories()

