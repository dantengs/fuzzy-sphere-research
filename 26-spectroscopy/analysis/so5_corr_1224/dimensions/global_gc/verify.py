"""Independent checks of input energy ratios and profiling. No simulation or job submission."""
from scan import *
import scipy,platform
def signs():
    base=raw.parents[3]
    audit=base/'DQCP_vstmixing/fuzzy_methods_revision_20261027/revision_data/fixed_coupling_diagnostics_full.csv'
    hist=base/'fuzzy sphere计算事务/stfig5_results_20261026/stfig5_wide.csv'
    data={(int(a['N']),float(a['g'])):a for a in table(hist)}
    aux={(int(a['N']),float(a['g']),a['panel']):float(a['value']) for a in table(audit)}
    err=[];test=[];records=[]
    for i,(n,g0) in enumerate(zip(N,g)):
        a=data[n,g0]
        y=lambda k:2*(float(a['E_'+k])-float(a['E_E0']))/(float(a['E_J'])-float(a['E_E0']))
        dst=[y('S'),y('phi'),y('T'),y('stress')-3,y('dphi')-y('phi')-1,y('curlJ')-3,y('ddphi')-2*y('dphi')+y('phi')]
        err.append(max(abs(np.array(dst)-Y[i,:7])))
        if (n,g0,'b') in aux and (n,g0,'c') in aux:
            test.append(abs(aux[n,g0,'c']-2*aux[n,g0,'b']-dst[-1]))
        if not .7<=g0<1.5:continue
        assert N[i+1]==n and abs(g[i+1]-g0-.1)<1e-12
        X=Y[i:i+2,1]/(1+Y[i:i+2,4])
        Z=Y[i:i+2,6]/(1+Y[i:i+2,4])
        slope=(Z[1]-Z[0])/(X[1]-X[0])
        records.append(dict(N=n,g0=g0,g1=g[i+1],X0=X[0],X1=X[1],Z0=Z[0],Z1=Z[1],slope=slope))
    save('slope_test',records)
    slopes=[a['slope'] for a in records]
    assert len(records)==64 and max(slopes)<0 and max(test+err)<1e-10
    return dict(rows=len(err),energy_max=max(err),overlap=len(test),gap_max=max(test),
        slopes=len(slopes),min_slope=min(slopes),max_slope=max(slopes)),[audit,hist]
def check_static(ref):
    # Solve with all 15/16 coefficients explicit, from a new initial condition.
    u=(N>=7)&(g>=.6)&(g<=1.4)
    x=N[u]/10
    def direct(v):
        h,q,dp=v[:3];p=v[15] if len(v)==16 else 1.
        z=(g[u]-h)*x**q
        F=np.column_stack([np.ones(len(x)),z,z*z,z**3,x**(-p),x**(-p)*z])
        a=F@v[3:9]-Y[u,7]
        b=F@v[9:15]-dp*np.log(x)-Y[u,8]
        return np.r_[a,b]
    rows=[]
    for k in ['stat_p1','stat_free']:
        guess=np.r_[1.,.45,.54,.63,-.1,.1,0,.02,.03,1.43,-.13,.1,-.03,.04,.03]
        if k=='stat_free':guess=np.r_[guess,1.1]
        opt=least_squares(direct,guess,method='lm',gtol=1e-12,ftol=1e-13,xtol=1e-12,max_nfev=1500)
        assert opt.success and abs(float(ref[k]['train'])-rms(opt.fun))<1e-10
        diff=abs(opt.x[0]-float(ref[k]['gc']))
        assert diff<1e-4
        rows.append(dict(label=k,direct_gc=opt.x[0],direct_p=opt.x[-1] if k.endswith('free') else 1.,
                         rms=rms(opt.fun),difference_gc=diff))
    save('direct_check',rows)
    return rows
def check_joint():
    # Reconstruct a single block design for every independent CPT amplitude.
    s,_,aux=fit(**cases['all_p1'])
    u=aux['use'];x=N[u]/10;v=(g[u]-s['gc'])*x**s['q']
    y=Y[u].copy();y[:,0]-=s['ds'];y[:,1]-=s['phi'];y[:,2]-=s['t'];y[:,8]+=s['phi']*np.log(x)
    C=s['ds']*(s['ds']-3);dp=s['phi']
    B=np.zeros((9,7));B[[0,2,3,7,8],np.arange(5)]=1.
    B[[1,4,6],5]=[1,C/(6*dp),C*(C-10)/(60*dp*(dp+1))]
    B[[1,4,5],6]=[-dp/2,-.5,C/4-.5]
    F=np.column_stack([v**2,v**3,1/x,v/x])
    M=np.column_stack([np.kron(F,np.eye(9)),np.kron(v[:,None],B),np.kron(np.ones((len(x),1)),np.eye(9)[:,7:])])
    c,_,rank,_=np.linalg.lstsq(M,y.ravel(),rcond=None)
    err=(M@c-y.ravel()).reshape(y.shape)
    mx=np.max(abs(err-aux['err'][u]))
    assert mx<1e-10 and rank==M.shape[1]
    changed=Y.copy();changed[N==12]*=2;changed[np.isin(g,(.8,1,1.2))]*=2.3
    a=fit(group='stat',order=3,a=.6,b=1.4,hi=11,holdg=(.8,1,1.2))[0]
    b=fit(group='stat',order=3,a=.6,b=1.4,hi=11,holdg=(.8,1,1.2),Yobs=changed)[0]
    assert abs(a['gc']-b['gc'])<1e-10
    return dict(design_max=mx,rank=int(rank),heldout_delta=abs(a['gc']-b['gc']))
if __name__=='__main__':
    inp,extra=signs()
    refs={r['label']:r for r in table(D/'fits.csv')}
    attempts=table(D/'attempts.csv')
    assert len(refs)==len(cases) and len(attempts)==len(cases)*3
    d=dict(input=inp,joint=check_joint(),direct=check_static(refs),fits=len(refs),initializations=len(attempts),
        failed=sum(a['ok']=='False' for a in attempts),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
    print(d)
    (D/'checks.json').write_text(json.dumps(d,indent=2),encoding='utf8')
    h={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [raw,ground,D.parent/'analyze.py']+extra}
    (D/'sources.json').write_text(json.dumps(h,indent=2,ensure_ascii=False),encoding='utf8')

