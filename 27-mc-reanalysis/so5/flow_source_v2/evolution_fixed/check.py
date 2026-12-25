"""Checks with constructed coefficients only."""
from flow import *
from scipy.integrate import solve_ivp
from scipy.optimize._numdiff import approx_derivative
from scipy.optimize import least_squares
import json
from pathlib import Path

ns=np.array([7,13,25,49,69,97,137,193])
theta=np.arange(1,7)/16
q=.4+theta[None,:]/3+.02*np.log(ns[:,None]/25)
err=np.zeros_like(q)+.01
tests=[]
for corr in ['zero','linear','free']:
    for br in BRANCHES:
        model=Model(ns,theta,q,err,corr,br)
        x=model.start(1)
        a=model.evaluate(x)
        c0,c1,c2=a['abc']
        other=solve_ivp(lambda t,z:c0+c1*(z-.5)+c2*(z-.5)**2,(0,model.t[0,0]),x[:6],method='DOP853',
                        t_eval=model.t[::-1,0],atol=1e-13,rtol=1e-13).y.T[::-1]
        jac=model.jacobian(x)
        numeric=approx_derivative(model.residual,x,method="3-point",abs_step=2e-6)
        de=float(np.max(abs(other-a["latent"])))
        dj=float(np.max(abs(numeric-jac)/np.maximum(1,abs(numeric))))
        tests.append(dict(branch=br,corr=corr,D=float(a["D"]),err=de,jacerr=dj))
        assert de<1e-8 and dj<1e-5,(br,corr,de,dj)
# A synthetic exact trajectory with no roots, nonzero correction.
model=Model(ns,theta,q,err,'linear','general')
x=model.start(1)
x[6:9]=[.015,.01,.4]
model.obs=model.evaluate(x)['pred'].copy()
model.cache=None
trial=least_squares(model.residual,model.start(0),jac=model.jacobian,bounds=(model.lb,model.ub),x_scale='jac',
                    ftol=1e-9,gtol=1e-9,xtol=1e-9,max_nfev=600)
maxerr=float(np.max(abs(trial.x-x)))
assert maxerr<1e-5 and trial.success,(maxerr,trial.status)
Path('checks.json').write_text(json.dumps(dict(constructed=tests,recovery_parameter_error=maxerr),indent=2))
print(len(tests),max(t['err'] for t in tests),max(t['jacerr'] for t in tests),maxerr)

