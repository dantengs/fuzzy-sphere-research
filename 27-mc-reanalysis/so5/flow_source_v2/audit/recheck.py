"""Independent audit. Only reads the sealed source, direct and evolution directories."""
from pathlib import Path
import os, csv, json, hashlib, tarfile, math, collections, sys
for var in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS']:
    os.environ[var]='1'
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.stats import chi2
from scipy.special import gammaincc
A=Path('.')
D=Path('../direct')
E=Path('../evolution')
def read(f): return json.loads(f.read_bytes())
def digest(f): return hashlib.sha256(f.read_bytes()).hexdigest()
def mabs(a):return float(np.max(np.abs(a)))
def verify():
    stamps={}
    locks=[(D,['PLAN.lock.json','CODE.lock.json','raw.lock.json','LOCK.json']),
           (E,['PLAN.lock.json','RUN.lock.json','RESULTS.lock.json','LOCK.json'])]
    for folder,files in locks:
        stamps[folder.name]={}
        for f in files:
            v=read(folder/f)
            tm=v.get('utc',v.get('UTC'))
            hl=v.get('files',v.get('hashes',v.get('sha256')))
            if hl is None:hl={'PLAN.md':v['plan'],'paper.pdf':v['pdf']}
            if isinstance(hl,list):hl={item['Path'].split('\\')[-1]:item['Hash'] for item in hl}
            for path,sha in hl.items():
                assert Path(path).name==path and digest(folder/path)==sha.lower()
            stamps[folder.name][f]=dict(utc=tm,checked=len(hl),digest=digest(folder/f))
        assert set(hl)|{'LOCK.json'}=={f.name for f in folder.iterdir() if f.is_file()}
        times=[r['utc'] for r in stamps[folder.name].values()]
        assert times==sorted(times)
    with tarfile.open(E/'source.tar') as t:
        for f in ['fig2.pdf','figs2.pdf']:
            assert t.extractfile(f).read()==(E/f).read_bytes()
    assert digest(A/'PHASE_I.lock.json')=='d0c109a85c2225bd9f05e3979e633cd7952b4c6e6b8598985229d2cfe1fa9cc8'
    for x in read(A/'PHASE_I.lock.json')['files']:assert digest(A/x['relpath'])==x['sha256'].lower()
    assert digest(A/'2612.27410v1.pdf')==digest(D/'paper.pdf')
    return stamps
def array(f):
    return np.loadtxt(f,delimiter=',',skiprows=1,usecols=(0,1,2,3))
rawD,rawE,rawA=[array(f) for f in [D/'input.csv',E/'input.csv',A/'panel_a.csv']]
def compare():
    out={}
    axes=read(A/'calibration.json')['axes']
    sy=abs(axes['ay']['points_per_unit'])
    for title,x,y in [('direct-audit',rawD,rawA),('evolution-audit',rawE,rawA),('direct-evolution',rawD,rawE)]:
        assert x.shape==y.shape==(128,4) and np.array_equal(x[:,:2],y[:,:2])
        assert len(set(map(tuple,x[:,:2])))==128
        dif=abs(x[:,2:]-y[:,2:])
        rel=dif/y[:,3:4]
        flags=np.count_nonzero((dif*sy>.10)|(rel>.05))
        out[title]=dict(max_Q_halfwidth=dif.max(0),max_pdf_pt=dif.max(0)*sy,max_fraction_of_halfwidth=rel.max(0),
                        flags=flags)
        assert not flags
    def btable(path,names):
        with path.open() as f: rows=list(csv.DictReader(f))
        tab={(int(r['N1']),int(r['N2']),float(r['theta_over_pi'])):[float(r[k]) for k in names] for r in rows}
        assert len(rows)==len(tab)==96
        return tab
    a=btable(A/'panel_b.csv',['q_av','beta','halfwidth'])
    d=btable(D/'fig2b_check.csv',['xPDF','dPDF','halfPDF'])
    dif=np.abs([np.subtract(a[k],d[k]) for k in a])
    pt=dif*np.abs([axes[t]['points_per_unit'] for t in ['bx','by','by']])
    frac=dif[:,1:]/np.array(list(a.values()))[:,2:3]
    out['panel_b']=dict(max_abs_q_beta_width=dif.max(0),max_pt=pt.max(0),max_relative=frac.max(0))
    assert pt.max()<.1 and frac.max()<.05
    return out
PHI_DEN=2*math.log(math.sin(3*math.pi/16)/math.sin(7*math.pi/16))
H=.5*math.log(2)
def to_y(g,h=H):
    return np.log((1+h*g/2)/(1-h*g/2))/h
def to_g(y,h=H):
    return 2*np.expm1(y*h)/((1+np.exp(y*h))*h)
for h in [.5*math.log(13/7),H]:
    for y in [-2,-.1,0,.2,2]:
        q1=.15;q2=.2+(q1-.2)*math.exp(y*h)
        g=(q2-q1)/h/((q1+q2)/2-.2)
        assert abs(to_y(g,h)-y)<1.e-13
def direct():
    F,U=read(D/'fits.json'),read(D/'resamples.json')
    N,angle,Q,w=rawD.T
    # Replay the registered perturbations exactly. No additional draws.
    qs=1-Q+np.random.Generator(np.random.PCG64(267431)).standard_normal((256,len(w)))*w
    pairs=[(7,13),(13,25),(25,49),(49,97),(69,137),(97,193)]
    grid=np.exp(np.linspace(np.log(.05),np.log(10.),81))
    assert set(F)=={f'{n}_{k}_{p}' for n in (7,13,25,49) for k in ['1-16','1-12','5-16','1-8','5-12','9-16'] for p in ['2_1','2_0','2_2','3_1']}|{'step','base','rho','double'}
    assert set(U)=={k for k in F if k.endswith('_2_1') or k.startswith('25_1-16_')}
    counts=collections.Counter()
    errs=collections.defaultdict(float)
    def check(label,actual,reference,tol=1e-8):
        e=mabs((np.asarray(actual)-np.asarray(reference))/(1+np.abs(reference)))
        errs[label]=max(errs[label],e)
        assert e<tol,(key,label,e)
    selected={}
    for key,r in F.items():
        if '_' in key:
            ns,angles,g,a=key.split('_')
            ns,g,a=int(ns),int(g),int(a)
            left,right=map(int,angles.split('-'))
        else:ns,left,right,g,a=25,1,16,2,(-1 if key=='base' else 1)
        om=grid if a>=0 else np.array([0.])
        check('grid',om,r['grid'])
        ids=[(np.where(N==lo)[0][left-1:right],np.where(N==hi)[0][left-1:right]) for lo,hi in pairs if lo>=ns]
        i,j=np.hstack(ids)
        h=np.log(np.sqrt(N[j]/N[i]))
        ell=(N[j]*N[i])**.25
        factor=(np.exp(np.log(ell).mean())/ell)**om[:,None]
        q=1-Q
        x=(q[i]+q[j])/2
        d=(q[j]-q[i])/h
        support=np.array([max(min(x[N[i]==lo]) for lo in set(N[i])),min(max(x[N[i]==lo]) for lo in set(N[i]))])
        s0=(max(x)+min(x))/2
        sz=np.ptp(x)/2
        check('domain',[r['lo'],r['hi'],r['shift'],r['scale']],[*support,s0,sz])
        z=(x-s0)/sz
        if key=='step':
            P=np.poly1d(F['25_1-16_2_1']['coeff'][2::-1])
            slopes=P.deriv()(z)/sz
            adj=P(z)*(to_g(to_y(slopes),h)/slopes-1)
            check('step_correction',adj,r['offset'])
            d-=adj
        nu=len(d)-(g+1)-(a+1)-int(a>=0)
        assert nu==r['dof']
        def design(z):
            shape=z.shape[:-1]+factor.shape+(g+a+2,)
            B=np.empty(shape)
            for m in range(g+1):B[...,m]=z[...,None,:]**m
            for m in range(a+1):B[...,g+1+m]=factor*z[...,None,:]**m
            return B
        def solve(B,d):
            X=W@B
            Y=(d@W.T)[...,None,:,None]
            O,R=np.linalg.qr(X)
            b=np.linalg.solve(R,O.swapaxes(-1,-2)@Y)
            loss=np.sum((X@b-Y)**2,axis=(-1,-2))
            return loss,b[...,0],R
        B=design(z)
        idx=-1
        der=0*x
        for it in range(24):
            J=np.zeros((len(i),len(N)))
            J[np.arange(len(i)),i]=(-1/h-der/2)*w[i]
            J[np.arange(len(i)),j]=(1/h-der/2)*w[j]
            Cov=J@J.T
            if key=='rho':Cov=(Cov+J@(angle[:,None]==angle)@J.T)/2
            if key=='double':Cov*=4
            # Independent symmetric whitening instead of triangular Cholesky.
            ev,V=np.linalg.eigh(Cov)
            assert ev[0]>0
            W=V.T/np.sqrt(ev[:,None])
            loss,C,R=solve(B,d)
            last=idx;idx=int(np.argmin(loss))
            c=C[idx]
            deriv=np.polyval(np.polyder(c[g::-1]),z)/sz
            if a>=1:deriv+=factor[idx]*np.polyval(np.polyder(c[:g:-1]),z)/sz
            if last==idx and mabs(deriv-der)<1e-7:break
            der=deriv
        assert last==idx==r['i'] and r['success'] and len(r['history'])==it+1
        check('grid_loss',loss,r['loss'],1e-5)
        check('grid_coeff',C,r['C'])
        check('p',gammaincc(nu/2,loss[idx]/2),r['pval'])
        near=om[loss<=loss[idx]+3.84]
        check('omega_range',near[[0,-1]],r['omegaRange'])
        assert r['touch']==(a>=0 and (om[0] in near or om[-1] in near))
        counts['central_nodes']+=len(om)
        env=r['profile']
        if support[0]<support[1]:
            budget=chi2.ppf(.95,len(d)-nu)
            xx=np.zeros((201,C.shape[1]))
            xx[:,:g+1]=np.vander((np.linspace(*support,201)-s0)/sz,g+1,increasing=True)
            ok=loss<=loss[idx]+budget
            mean=C[ok]@xx.T
            rad=np.sqrt(budget-(loss[ok]-loss[idx]))[:,None]*np.linalg.norm(xx@np.linalg.inv(R[ok]),axis=2)
            low=(mean-rad).min(axis=0)
            high=(mean+rad).max(axis=0)
            check('envelope',np.stack((low,high)),[env['lower'],env['upper']])
            assert bool(low.max()>0 and high.min()<0)==env['opposite']
            l=env['neg']['i']
            u=C[l].copy();u[0]+=env['neg']['shift']
            p=np.poly1d(u[g::-1])
            reduced=(support-s0)/sz
            extrema=[v.real for v in p.deriv().r if abs(v.imag)<1e-9 and reduced[0]<v.real<reduced[1]]
            assert max(p(np.r_[reduced,extrema]))<0
            cost=np.linalg.norm(W@(B[l]@u-d))**2-loss[idx]
            check('negative_cost',cost,env['neg']['delta'],1e-5)
            if '_' in key and cost<=budget:counts['negative_feasible']+=1
        def verify_roots(item):
            P=np.poly1d(item['coeff'][g::-1])
            rr=P.r*sz+s0
            valid=[]
            assert len(rr)==len(item['roots'])
            for root in rr:
                ex=min(item['roots'],key=lambda r:abs(complex(r['q'],r['im'])-root))
                check('algebraic_root',root,complex(ex['q'],ex['im']))
                if abs(root.imag)>1e-8:continue
                x=root.real
                m=P.deriv()((x-s0)/sz)/sz
                check('g',m,ex['g'])
                if abs(m*H)>=2:continue
                y=to_y(m)
                check('slope',y,ex['y'])
                if support[0]<x<support[1]:
                    phi=math.log(1-x)/PHI_DEN
                    check('dimensions',[3-y,phi],[ex['s'],ex['phi']])
                    valid.append(np.sign(m))
            assert (len(valid),valid.count(-1),valid.count(1))==(item['count'],item['count_neg'],item['count_pos'])
            return valid
        vv=verify_roots(r)
        if '_' in key:
            counts['centers']+=1
            counts['accepted_p']+=int(r['pval']>=.01)
            counts['accepted_p_and_root']+=int(r['pval']>=.01 and bool(vv))
            counts['accepted_p_and_interior']+=int(r['pval']>=.01 and not r['touch'])
            counts['has_root']+=int(bool(vv))
            counts['opposite']+=int(env['opposite'])
        if key in U:
            assert len(U[key])==256
            for lo in range(0,256,8):
                sample=qs[lo:lo+8]
                z1=((sample[:,i]+sample[:,j])/2-s0)/sz
                L1,C1,R1=solve(design(z1),(sample[:,j]-sample[:,i])/h)
                for k,opt in enumerate(np.argmin(L1,axis=1)):
                    rr=U[key][lo+k]
                    assert rr['success'] and opt==rr['i']
                    check('draw_coeff',C1[k,opt],rr['coeff'])
                    check('draw_loss',L1[k,opt],rr['chi2'],1e-5)
                    sig=verify_roots(rr)
                    counts['draws']+=1
                    counts['draw_nodes']+=len(om)
                    counts['draw_without_valid']+=int(not sig)
                    counts['draw_neg']+=int(-1 in sig)
                    counts['draw_pos']+=int(1 in sig)
                    counts['draw_edge']+=int(opt in (0,80))
            for side in ('neg','pos'):
                s=[t for t in U[key] if t['count_'+side]==1]
                assert r['boot'][side]['one']==len(s)
                assert r['boot'][side]['oneFree']==sum(not t['edge'] for t in s)
        if '_' not in key or key.startswith('25_1-16_') or vv:
            selected[key]={k:r[k] for k in ['chi2','dof','pval','omega','omegaRange','lo','hi','roots']}
    return dict(counts=counts,max_scaled_diff=errs,selected=selected)
if __name__=='__main__':
    result=dict(versions=[sys.version,np.__version__,scipy.__version__],locks=verify(),input=compare(),direct=direct())
    print(json.dumps({k:result[k] for k in ('input','direct')},default=lambda x:x.tolist())[:1700])

    import continuous,boundary
    result['evolution']=continuous.evaluate()
    result['boundary']=boundary.run()
    assert len(result['evolution']['domain_disagreements'])==result['boundary']['n_changed']
    Path('RECHECK.json').write_text(json.dumps(result,indent=2,default=lambda x:x.tolist(),allow_nan=False)+'\n',encoding='utf8')
    print(result['direct']['max_scaled_diff'])
