"""Apply Stocker et al. Eq. (6) to both fitted models and audit out-of-sample scores."""
from pathlib import Path
import numpy as np, csv, json
p=Path(__file__).resolve().parent/'reproduction'
models=json.loads((p/'extra.json').read_bytes())
data=np.genfromtxt(p/'eq6.csv',delimiter=',',names=True)[8:]
r=1-(np.sin(3*np.pi/16)/np.sin(7*np.pi/16))**1.228
out=[dict(idx=j+9,m_obs=row['fig_m'],b_obs=row['fig_beta'],hw=row['fig_hw']) for j,row in enumerate(data)]
for tag in ['R','C']:
    f=models['25_9_free_'+tag+'_0']
    n,y,s,P,X=map(lambda k: np.array(f[k]),['N','obs','sigma','pred','latent'])
    V=np.c_[np.ones(len(n)),.5*np.log(n)]
    for h,values in enumerate([y,P,P]):
        weights=(P if h==2 else y)/s
        m=values[[0,-1]].mean(0)
        b=m*np.array([np.linalg.lstsq(V*w[:,None],np.log(a)*w,rcond=None)[0][1] for a,w in zip(values.T,weights.T)])
        assert np.all(b<0)
        if h==0: assert np.max(abs(b-data['fig_beta']))<2e-7
        else:
            for j,row in enumerate(out):
                if h==1: row['m_'+tag]=m[j];row['b_'+tag]=b[j]
                else: row['reweighted_'+tag]=b[j]
            print(tag,h,b.min(),b.max(),abs(m-data['fig_m']).max(),abs((b-data['fig_beta'])/data['fig_hw']).max())
    hold=models['25_9_free_'+tag+'_1']
    z=(np.array(hold['forecast']).ravel()-y[-1])/s[-1]
    assert np.isclose(z@z,hold['holdchi'])
    for j,row in enumerate(out): row['z_'+tag]=z[j]
    print('hold',tag,z,z@z)
    print(tag,'observed delta | latent | corr | total',y[-1,-1]-y[0,-1],X[-1,-1]-X[0,-1],(P-X)[-1,-1]-(P-X)[0,-1],P[-1,-1]-P[0,-1])
    if tag=='R':
        delta=X[-1,-1]-r
        vel=.742*delta+f['c']*delta**2
        dc=-f['omega']*(P-X)[-1,-1]
        print('velocities',vel,dc,vel+dc,'x',X[-1,-1], 'omega',f['omega'])
with (p/'projection.csv').open('w',newline='',encoding='utf8') as o:
    writer=csv.DictWriter(o,list(out[0]));writer.writeheader();writer.writerows(out)
for row in out: print(row['idx'],*[round(row[k],6) for k in ['b_obs','hw','b_R','b_C']],round(row['z_R']**2-row['z_C']**2,3))

