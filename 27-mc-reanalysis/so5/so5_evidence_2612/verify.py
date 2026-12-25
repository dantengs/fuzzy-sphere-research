"""Recreate the report's direct numerical checks from local data. No fit priors in Fig. 2 checks."""
from pathlib import Path
import csv, json, hashlib
import numpy as np
from scipy.stats import chi2
from scipy.linalg import expm
p=Path(__file__).resolve().parent/'reproduction'
get=lambda s:json.loads((p/s).read_bytes())
def read(s):
    with (p/s).open(encoding='utf8') as f: return list(csv.DictReader(f))
def save(s,rows):
    with (p/s).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,list(rows[0])); w.writeheader();w.writerows(rows)
for n,meta in get('sources.json').items():
    assert hashlib.sha256((p/n).read_bytes()).hexdigest()==meta['sha256']
raw=np.loadtxt(p/'input.csv',delimiter=',',skiprows=1).reshape(8,16,4)
N=raw[:,0,0].astype(int); u=raw[0,:,1]
q=1-raw[...,2]; se=raw[...,3]
assert len(np.unique(raw[:,:,:2].reshape(-1,2),axis=0))==128
L=N**.5
# Fitted square reconstruction. Weight the log observations by propagated marginal variances.
a=np.log(L[2:]); xx=np.c_[np.ones(len(a)),a]
qm=(q[2]+q[-1])/2
sq=read('panel_fit.csv')
out=[]
for j in range(16):
    e=se[2:,j]/q[2:,j]
    obs=np.log(q[2:,j])
    p0=np.linalg.lstsq(xx,obs,rcond=None)[0]
    p1=np.linalg.lstsq(xx/e[:,None],obs/e,rcond=None)[0]
    sw=qm[j]*np.sqrt(np.linalg.inv((xx/e[:,None]).T@(xx/e[:,None]))[1,1])
    row=min(sq,key=lambda row:abs(float(row['q_av'])-qm[j]))
    out.append(dict(angle=j+1,theta_over_pi=u[j],m=qm[j],fig_m=float(row['q_av']),fig_beta=float(row['beta']),
        fig_hw=float(row['halfwidth']),weighted=p1[1]*qm[j],unweighted=p0[1]*qm[j],hw_fixed_m=sw,
        dq25_193=q[-1,j]-q[2,j],error=np.hypot(se[2,j],se[-1,j])))
assert len(set(v['fig_m'] for v in out))==16
save('eq6.csv',out)
print('eq6 max error and rms')
for d,b in [('fig_m','m'),('fig_beta','weighted'),('fig_beta','unweighted'),('fig_hw','hw_fixed_m')]:
    err=np.array([v[d]-v[b] for v in out]);print(d,b,np.max(abs(err)),np.mean(err**2)**.5)
b=read('panel_b.csv')
f=[]
for row in b:
    i,j=[list(N).index(int(row[k])) for k in ['N1','N2']]
    k=np.argmin(abs(u-float(row['theta_over_pi'])))
    h=np.log(L[j]/L[i])
    m=(q[i,k]+q[j,k])/2
    val=(q[j,k]-q[i,k])/h; err=np.hypot(se[i,k],se[j,k])/h
    f.append(dict(n1=N[i],n2=N[j],idx=k+1,h=h,m=m,beta=val,err=err,delta_m=m-float(row['q_av']),
                  delta_beta=val-float(row['beta']),delta_err=err-float(row['halfwidth'])))
assert len(f)==len({(v['n1'],v['n2'],v['idx']) for v in f})==96
print('fd', [max(abs(v[q]) for v in f) for q in ['delta_m','delta_beta','delta_err']])
save('eq5.csv',f)
for i in sorted(set(v['n1'] for v in f)):
    a=[v for v in f if v['n1']==i]
    print(i,sum(v['beta']>=0 for v in a),max(v['beta'] for v in a),sum(v['beta']+v['err']>=0 for v in a))
print('max angle',[(v['m'],v['beta'],v['err']) for v in f if v['idx']==16])
print('endpoint signs',sum(q[-1]<q[2]),'of 16',sum(np.diff(q,axis=0).ravel()>=0),'reversals')
print('fit last',out[-1])
r=1-(np.sin(3*np.pi/16)/np.sin(7*np.pi/16))**1.228
y=.742
assert abs(r-.5023927997297877)<2e-15
fits=get('fits.json');fits.update(get('restart.json'));fits.update(get('extra.json'))
rows=[]
for key,z in fits.items():
    if key.split('_')[3] not in ('R','C','B'): continue
    model=key.split('_')[3]
    if model=='C':a,b,c,v=-z['d'],0.,-z['curv'],z['v']
    else:a,b,c,v=0.,y,z['c'],r
    nn=np.array(z['N'])
    us=np.array(z['latent'][-1])
    x=np.stack([expm(.5*np.log(i/nn[-1])*np.array([[b/2,a],[-c,-b/2]]))@np.array([us-v,np.ones_like(us)]) for i in nn])
    lat=v+x[:,0]/x[:,1]
    pred=lat+np.array(z['amp'])*(nn[0]/nn[:,None])**(.5*z['omega'])
    assert np.max(abs(pred-np.array(z['pred'])))<1e-8
    score=np.sum(((pred-z['obs'])/z['sigma'])**2)
    assert abs(z['chi']-score)<1e-6 and abs(chi2.sf(score,z['df'])-z['p'])<1e-7
    rows.append(dict(case=key,chi2=score,df=z['df'],nominal_p=z['p'],omega=z['omega'],AIC=z['AIC'],edge=z['edge'],
      u_min=min(us),u_max=max(us),inversions=sum(np.diff(us)<-1e-6),hold193=z['holdchi']))
save('continuous_used.csv',rows)
T=fits['25_9_free_R_0']['chi']-fits['25_9_free_C_0']['chi']
for key in ['R','C']:
    vals=np.array([float(v['T']) for v in read('calibration.csv') if v['gen']==key])
    count=np.sum(vals>=T if key=='R' else vals<=T)
    assert count==get('calibration.json')[key]['extreme']
    print(key,len(vals),count,(1+count)/(1+len(vals)))
print('models checked',len(rows))
print('blind',len(read('models.csv')))

