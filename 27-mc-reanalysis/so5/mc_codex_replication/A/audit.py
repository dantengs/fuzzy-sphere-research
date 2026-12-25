"""Alternate calculation of all fitted curves from CSV, using DOP853 and direct GLS."""
from common import *
from scipy.integrate import solve_ivp
from scipy.stats import chi2
from scipy.linalg import solve
from ode import make_global,initial,tasks
def check():
    pts=list(csv.DictReader(open('points.csv')))
    rows=list(csv.DictReader(open('fits.csv')))
    starts=list(csv.DictReader(open('starts.csv')))
    der=list(csv.DictReader(open('derivatives.csv')))
    assert len(rows)==len(der)==100 and len(starts)==1640 and len(pts)==640
    assert len(set((z['block'],z['panel'],z['Nmin'],z['model']) for z in rows))==100
    R=np.loadtxt("R.csv",delimiter=",")
    assert np.linalg.eigvalsh(R).min()>=.05-1e-10
    info=[];predictions=[]
    for i,z in enumerate(rows):
        assert z['valid']=='True' and float(z['guard'])==0 and int(z['task'])==i
        best=json.loads(z['params'])
        m=z['model']
        idx=np.where(N==int(z['Nmin']))[0][0]
        fs='noFS' not in m
        full=z['block']=='global'
        linked=z['block']=='joint9'
        j0=0 if full else 7
        pp=range(1,5) if linked else [labels.index(z['panel'])]
        p=max(pp)
        x=theta[j0:]-theta[-1]
        if full:
            X=(2*theta-theta[0]-theta[-1])/(theta[-1]-theta[0])
            state=np.polynomial.chebyshev.chebval(X,[best['u'+str(k)] for k in range(5)])
            if 'MC' in m:
                def flow(_,G):return G*(G-r[p])*(y/r[p]+best['b1']*(G-r[p])+best['b2']*(G-r[p])**2)
            else:
                def flow(_,G):return -best['k0']*G*((G-best['g0'])**2+best['gi']**2)
            arg=state
        else:
            state=best['p0']+best['p1']*x+best.get('p2',0.)*x*x
            if 'CFP' in m:
                def flow(_,v):return -best.get('b',1.)-best['kappa']*v*v
            else:
                def flow(_,v):return best.get('y',y)*v+best.get('h',0.)*v*v
            arg=x
        sol=solve_ivp(flow,(0,t[idx]),state,t_eval=t[idx:][::-1],method='DOP853',rtol=3e-13,atol=3e-15)
        assert sol.success
        Z=sol.y.T[::-1]
        factor=np.exp(-t[idx:,None]*best.get('omega',0.))
        est=[]
        for l in pp:
            if linked:
                rate=best.get('q'+str(l-1),1-(rd[l] if 'DQCP' in m else r[l]))
                q=rate-best.get('a'+str(l-1),1.)*Z+best['d'+str(l-1)]*Z*Z
                if fs:q+=factor*(best['C'+str(l-1)]+best['D'+str(l-1)]*x)
            else:
                q=1-Z
                if not full:q-=best.get('r',best.get('g0',r[l]))
                if fs:q-=factor*(best['c0']+best['c1']*arg+best.get('c2',0.)*arg**2)
            est.append(q)
            for h,w in enumerate(q):
                for j,val in enumerate(w):
                    predictions.append(dict(task=i,panel=labels[l],N=N[idx+h],j=j0+j+1,Q_DOP853=val))
        e=((np.array(est)-Q[pp,idx:,j0:])/sigma[pp,idx:,j0:]).reshape(len(pp),-1)
        statistic=np.sum(e*solve(R,e)) if linked else np.sum(e**2)
        orig=float(z['chi2'])
        assert int(z['n'])==e.size and int(z['nu'])==e.size-len(best)
        assert np.isclose(chi2.sf(orig,e.size-len(best)),float(z['p']))
        assert np.isclose(orig+2*len(best),float(z['aic']))
        item=dict(task=i,delta_chi=statistic-orig,chi2_ref=statistic)
        if full:
            task=tasks[i]
            names=initial(task)[0]
            a=np.array([best[n] for n in names])
            for n in (16,64):
                res,_,pen,_,_=make_global(task,names,n)(a)
                assert not np.any(pen)
                item['max_dev_sigma_'+str(n)]=np.max(abs(res+e.ravel()))
                item['delta_RK'+str(n)]=statistic-res@res
        else:
            assert abs(statistic-orig)<1.e-5*max(1.,statistic)
        info.append(item)
    csvfile('audit.csv',info)
    csvfile('curves.csv',predictions)
    print('Validated',len(rows),'tasks.')
    print('max cov-normalized Jacobian relative discrepancy',max(float(r['max_rel']) for r in der))
    for k in ('delta_chi','max_dev_sigma_16','max_dev_sigma_64','delta_RK64'):
        print(k,max(abs(r[k]) for r in info if k in r))
if __name__=='__main__':
    check()
