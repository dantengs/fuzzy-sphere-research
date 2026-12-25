"""Independent audit of evolution. Use an uncentred projective flow and Frechet derivatives."""
import os,collections,math,json
from pathlib import Path
for var in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[var]='1'
import numpy as np
from scipy.linalg import expm,expm_frechet
from scipy.optimize import least_squares
from scipy.special import gammaincc

E=Path('../evolution')
def mabs(x):return float(np.max(abs(x)))
DEN=2*math.log(math.sin(3*math.pi/16)/math.sin(7*math.pi/16))
BRANCHES=['general','global+','global-','physical+','physical-','root+','root-','double']

def coefficients(x,n,branch):
    u=x[:n]
    p=x[n:]
    S=-1 if branch.endswith('-') else 1
    if branch=='general':return p[:3]
    # derive uncentered coefficients independently and translate to x-1/2
    if branch.startswith('global'):
        d,h,v=p[:3]
        A,B,C=S*(d+h*v*v),-2*S*h*v,S*h
    elif branch.startswith('physical'):
        f,g,w=p[:3]
        A,B,C=S*(1e-7+f*f),S*(w-2*f*(f+g)),S*((f+g)**2-w)
    else:
        z,c=p[:2]
        s=0 if branch=='double' else S*p[2]
        r=min(u)+z*np.ptp(u)
        A,B,C=-s*r+c*r*r,s-2*c*r,c
    return np.array([A+B*.5+C*.25,B+C,C])
def propagate(u,abc,t,deriv=False):
    a,b,c=abc
    # q' = A+B*q+C*q^2 with q(0)=u. M here is not trace-free.
    A,B,C=a-b/2+c/4,b-c,c
    M=np.array([[B,A],[-C,0.]])
    tm=t[:,None,None]*M
    P=expm(tm)
    X=np.array([u,np.ones_like(u)])
    num,den=(P@X).transpose(1,0,2)
    f=num/den
    if not deriv:
        return f,den*np.exp(-B*t[:,None]/2)
    U=np.linalg.det(P)[:,None]/den**2
    grad=[np.diag(v) for v in U]
    J=np.zeros((len(t),len(u),len(u)+3))
    J[:,:,:len(u)]=np.stack(grad)
    for col,V in enumerate([[[0.,1],[0,0]],[[1,-.5],[0,0]],[[-1,.25],[-1,0]]]):
        dP=np.stack([expm_frechet(ti*M,ti*np.asarray(V),compute_expm=False) for ti in t])
        dnum,dden=(dP@X).transpose(1,0,2)
        J[:,:,len(u)+col]=(dnum-f*dden)/den
    return f,J
def evaluate():
    raw=np.loadtxt(E/'input.csv',delimiter=',',skiprows=1)
    R=json.loads((E/'results.json').read_bytes())
    trials=[json.loads(line) for line in (E/'trials.jsonl').read_bytes().splitlines()]
    errs=collections.defaultdict(float);counts=collections.Counter()
    kept={};limit=[];missing=[];exceptions=[];refit={};evidence={}
    def chk(tag,x,y,tol=1e-8):
        e=mabs((np.asarray(x)-np.asarray(y))/(1+np.abs(y)))
        errs[tag]=max(errs[tag],e)
        assert e<tol,(g,tag,e)
    assert len(R)==36 and len(trials)==900
    assert {r['group'] for r in R}=={f'N{N}_{w}_{c}' for N in [7,25,49] for w in ['all','low','mid','high'] for c in ['zero','linear','free']}
    for group in R:
        g=group['group']
        s,window,corr=g.split('_')
        sizes=np.unique(raw[:,0]);sizes=sizes[sizes>=int(s[1:])]
        theta=np.unique(raw[:,1])[dict(all=slice(None),low=slice(8),mid=slice(4,12),high=slice(8,16))[window]]
        n=len(theta)
        assert group['ns']==sizes.tolist() and group['theta']==theta.tolist()
        t=np.log(np.sqrt(sizes/sizes[-1]))
        sub=raw[np.isin(raw[:,0],sizes)&np.isin(raw[:,1],theta)].reshape(-1,n,4)
        obs=1-sub[:,:,2];sigma=sub[:,:,3]
        proj={'zero':np.empty((n,0)), 'linear':np.column_stack((np.ones(n),2*(theta-theta.mean())/np.ptp(theta))), 'free':np.eye(n)}[corr]
        if corr=='linear': proj[:,1]=2*(theta-(theta[0]+theta[-1])/2)/np.ptp(theta)
        def correction(x):
            if corr=='zero': return np.zeros_like(obs)
            amp=proj@x[-1-proj.shape[1]:-1]
            return (np.sqrt(sizes[0]/sizes)**x[-1])[:,None]*amp
        def residual(x,jac=False):
            u=x[:n];abc=x[n:n+3]
            pred,J=propagate(u,abc,t,jac)
            if not jac:return ((pred+correction(x)-obs)/sigma).ravel()
            if corr!='zero':
                dA=(np.sqrt(sizes[0]/sizes)**x[-1])[:,None,None]*proj
                dw=correction(x)*(t[0]-t[:,None])
                J=np.concatenate((J,dA,dw[:,:,None]),axis=2)
            return (J/sigma[:,:,None]).reshape(obs.size,len(x))
        attempts=[a for a in trials if a['group']==g]
        assert len(attempts)==25
        for rec in attempts:
            br=rec['branch']
            x=np.asarray(rec['x'])
            abc=coefficients(x,n,br)
            chk('abc',abc,rec['abc'])
            a,b,c=abc
            d=b*b-4*a*c
            chk('D',d,rec['D'])
            assert len(x)==n+(2 if br=='double' else 3)+proj.shape[1]+(corr!='zero')
            if corr!='zero':
                assert .1<=x[-1]<=6 and rec['omega']==x[-1]
                if rec['start']!='best_constrained':assert rec['initial'][-1]==[.3,1.5,4][rec['start']]
            assert rec['nfev']<=600
            counts['attempts']+=1
            counts['limit']+=int(not rec['terminated'])
            latent,denom=propagate(x[:n],abc,t)
            y=latent+correction(x)
            expected=[]
            if latent.min()<=0 or latent.max()>=1:expected.append('latent')
            if y.min()<=0 or y.max()>=1:expected.append('pred')
            if denom.min()<1e-5 or d<=-(2*np.pi/t[0])**2: expected.append('pole_or_guard')
            if np.any(np.abs(abc)>[1.,6.,20.]):expected.append('abc_outside')
            if expected!=rec['reason']:
                exceptions.append([g,br,rec['start'],expected,rec['reason'],float(latent.min()),float(latent.max())])
            assert bool(rec['reason'])!=rec['valid']
            if rec['valid']:
                counts['feasible']+=1
                chk('candidate_loss',np.sum(((y-obs)/sigma)**2),rec['chi'],1e-5)
                assert rec['nu']==obs.size-len(x)
                chk('p',gammaincc(rec['nu']/2,rec['chi']/2),rec['p'])
                chk('p2',gammaincc(rec['nu']/2,rec['chi']/8),rec['p_double'])
            else:counts['rejected_'+'_'.join(rec['reason'])]+=1
        opt=min(r['chi'] for r in attempts if r['valid'])
        constrained=min((r for r in attempts if r['valid'] and r['branch']!='general'),key=lambda x:x['chi'])
        back=next(r for r in attempts if r['start']=='best_constrained')
        nx=2 if constrained['branch']=='double' else 3
        chk('refeed',back['initial'],constrained['x'][:n]+constrained['abc']+constrained['x'][n+nx:])
        assert group['best']=='general'
        kept[g]={}
        for br in BRANCHES:
            v=group['fits'][br]
            recs=[a for a in attempts if a['branch']==br]
            assert len(recs)==(4 if br=='general' else 3)
            usable=[a for a in recs if a['valid']]
            if not usable:
                assert v is None
                missing.append([g,br]);continue
            assert v['chi']==min(a['chi'] for a in usable)
            chk('delta',v['chi']-opt,v['delta'])
            if not v['terminated']:limit.append([g,br,v['delta'],v['competitive'],v['competitive_double']])
            counts['retained']+=1
            counts['edge']+=int(bool(v['edges']))
            counts['rank_deficient']+=int(v['rank']<len(v['x']))
            counts['soft_penalty']+=int(v['penalty']>0)
            x=np.asarray(v['x']);u=x[:n]
            abc=np.asarray(v['abc']);a,b,c=abc
            d=b*b-4*a*c
            y,_=propagate(u,abc,t)
            chk('prediction',y+correction(x),v['pred'])
            for mult,tag in [(1,'competitive'),(2,'competitive_double')]:
                assert v[tag]==(v['delta']<=4*mult**2 and gammaincc(v['nu']/2,v['chi']/(2*mult**2))>=.01)
            if br.startswith('global'): assert d<0
            if br.startswith('physical'):assert not any(z['physical'] for z in v['roots'])
            # Check the root equation, multiplicity, signs, support and brackets independently.
            if v['kind']=='double':
                assert abs(d)<4e-14*max(abs(4*a*c),b*b,1e-20) and len(v['roots'])==1
            elif v['kind']=='complex':assert d<0 and not v['roots']
            elif v['kind']=='real': assert d>0 and len(v['roots'])==2
            else: assert c==0
            for z in v['roots']:
                r=z['r'];k=r-.5
                chk('root_residual',a+b*k+c*k*k,0.)
                chk('slope',b+2*c*k,z['s'])
                assert z['reachable']==(min(u)<r<max(u) and 0<r<1)
                brackets=[[ti,tj] for ti,tj,i,j in zip(theta[:-1],theta[1:],u[:-1],u[1:]) if (i-r)*(j-r)<=0]
                assert brackets==z['theta_brackets']
                if z['physical']:chk('dimensions',[math.log(1-r)/DEN,3-z['s']],[z['delta_phi'],z['delta_s']])
            if br=='general':
                J=residual(x,True)
                _,sv,V=np.linalg.svd(J,full_matrices=False)
                chk('jacobian_singular_values',sv,v['sv'])
                assert int(np.sum(sv>1e-10*sv[0]))==v['rank']
                if v['rank']==len(x):
                    def scale(grad):return np.linalg.norm((V@grad)/sv)
                    I=np.eye(len(x))
                    aa,bb,cc=I[n:n+3]
                    if corr!='zero':chk('omega_se',scale(I[-1]),v['omega_se'])
                    chk('disc_se',scale(2*b*bb-4*a*cc-4*c*aa),v['D_se'])
                    for z in v['roots']:
                        if z['local_se'] is not None:
                            k=z['r']-.5
                            dr=-(aa+k*bb+k*k*cc)/z['s']
                            ds=bb+2*k*cc+2*c*dr
                            se=z['local_se']
                            chk('root_se',[scale(dr),scale(ds)],[se['r'],se['s']])
                            if z['physical']:chk('delta_s_se',scale(ds),se['delta_s'])
                            if z['physical']:chk('phi_se',scale(dr)/abs((1-z['r'])*DEN),se['delta_phi'])
                if 'all_' in g or g in ['N25_high_free','N49_high_zero','N49_high_free','N25_mid_free']:
                    if 'all_' in g:
                        decomp=dict(observed=obs[-1]-obs[0],latent=y[-1]-y[0],
                                    correction=correction(x)[-1]-correction(x)[0])
                    else:decomp=None
                    evidence[g]=dict(chi=v['chi'],nu=v['nu'],p=v['p'],p2=v['p_double'],omega=v['omega'],omega_se=v['omega_se'],
                                     D=d,D_se=v['D_se'],roots=v['roots'],u_range=[u.min(),u.max()],decomp=decomp,edges=v['edges'],
                                     branch_cost={k:None if not z else z['delta'] for k,z in group['fits'].items()})
                    if not v['edges']:
                        # Check local stationarity of the published solution only. No alternative starts.
                        step=least_squares(residual,x,jac=lambda x:residual(x,True),method='lm',
                                           max_nfev=60,ftol=1e-12,xtol=1e-12,gtol=1e-12)
                        new=step.cost*2
                        refit[g]=dict(old=v['chi'],new=new,scaled_change=abs(new-v['chi'])/(1+v['chi']),
                                      nfev=step.nfev,max_dx=mabs(step.x-x))
                        chk('local_loss',new,v['chi'],1e-5)
            kept[g][br]=v
    comp={}
    for mult,tag in [(1,'competitive'),(2,'competitive_double')]:
        for type_ in ('all','terminated','interior_full_rank'):
            comp[f'{mult}_{type_}']={}
            for metric,fn in [('any',lambda v:True),('no_real',lambda v:v['kind']=='complex'),
                              ('reachable',lambda v:any(z['reachable'] for z in v['roots'])),
                              ('double',lambda v:v['kind']=='double' and any(z['reachable'] for z in v['roots']))]:
                groups=[g for g,rows in kept.items() if any(v[tag] and fn(v) and
                        (type_=='all' or v['terminated']) and
                        (type_!='interior_full_rank' or (not v['edges'] and v['rank']==len(v['x']))) for v in rows.values())]
                comp[f'{mult}_{type_}'][metric]=groups
    return dict(counts=counts,max_scaled_diff=errs,missing=missing,nonterminated=limit,domain_disagreements=exceptions,
                competition=comp,selected=evidence,refit=refit)
if __name__=='__main__':
    r=evaluate()
    print(r['counts'],r['max_scaled_diff'],r['domain_disagreements'],r['refit'])

