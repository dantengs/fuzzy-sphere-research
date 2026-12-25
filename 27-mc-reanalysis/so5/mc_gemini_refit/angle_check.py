"""Post-refit diagnostic, not part of either Gemini response. Compare the two
8-parameter local angular bases using B data and the same flow, correction,
tolerances and shared-parameter bounds. Keep every start in the output."""
from pathlib import Path
import os,sys,csv
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from scipy.optimize import least_squares
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'B'))
import fit_v2 as b
def main():
    ds=b.parse_b2(root/'B'/'B2.txt')
    x=b.THETAS[7:]-b.THETAS[-1]
    draws=np.random.default_rng(20261220).random((24,8))
    rows=[]
    for panel in ['fig2_a_Q_7/8_3/8','figs1_r3_Q_7/8_3/8']:
        for n in [25,49]:
            mask=b.NORBS>=n
            t=b.T_ALL[mask]
            Q=ds[panel]['Q'][mask,7:]
            S=ds[panel]['S'][mask,7:]
            for family,basis,ulim,urand in [('A',np.ones_like(x),0.35,0.10),('B',x*x,2.5,0.40)]:
                # [g0,b0,kappa,linear,extra basis,omega,c0,c1]
                lb=np.array([0.15,0.008,0.05,-1.5,-ulim,1.,-0.5,-1.5])
                ub=np.array([0.65,0.40,20.,0.5,ulim,4.,0.5,1.5])
                lower=np.array([.2,.01,.1,-.6,-urand,1.,-.05,-.2])
                upper=np.array([.6,.1,6.,-.05,urand,2.8,.1,.2])
                start=np.vstack(([.50,.03,1.5,-.25,0.,1.5,.02,0.],lower+draws*(upper-lower)))
                def fun(p,inspect=False):
                    u=p[3]*x+p[4]*basis
                    y,pen=b.riccati_cfp_y(u,t,p[1],p[2])
                    fs=np.exp(-p[5]*t)[:,None]*(p[6]+p[7]*x)[None,:]
                    raw=(1.-(p[0]+y+fs)-Q)/S
                    if inspect:return np.max(np.abs(pen)),np.max(np.abs(np.sqrt(p[1]*p[2])*t))
                    return (raw+pen).ravel()
                group=[]
                for k,p0 in enumerate(start):
                    r=least_squares(fun,p0,bounds=(lb,ub),method='trf',ftol=1.e-11,xtol=1.e-11,gtol=1.e-11,max_nfev=2500)
                    pen,phase=fun(r.x,True)
                    group.append(dict(panel=panel,n_min=n,angular_basis=family,start=k,chi2=2*r.cost,dof=Q.size-8,status=r.status,penalty=pen,phase=phase,boundary=list(np.flatnonzero(r.active_mask)),parameters=list(map(float,r.x))))
                best=min(group,key=lambda v:v['chi2'])
                print(panel,n,family,round(best['chi2'],3),best['status'],best['penalty'],round(best['phase'],4),sum(v['status']>0 for v in group))
                for v in group:v['best']=int(v is best)
                rows.extend(group)
    with (root/'angle_check.csv').open('w',encoding='utf8',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':main()

