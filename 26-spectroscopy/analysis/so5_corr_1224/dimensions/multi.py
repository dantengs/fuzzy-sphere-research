"""SO(5) spectrum and OPE reanalysis. Local tables only. No solvers for states."""
from shared import NS, ROOT, OUT, G, read, load, write, HASH, R1, SRC, GRID
import json
import numpy as np
from scipy.optimize import least_squares

RUN = ROOT/'fuzzy sphere计算事务/Tcc_manuscript_validation_20261106/astra/v055_N5_N12/run'
DEST = OUT/'multi'
TAGS = ('T0003','T0006','T0010')
EXT = ('T0002','T0041','T0085')
NAMES = ('s','phi','t','stress','ds','dphi','dt','J1','J2','T2','T3','Zphi')
FIELDS = ('s','sp','Tprime','C4')
ELL = (0,0,2,4)
PIVOT = .95
GS = (.9,1.)


def unpack():
    grid,spec,matched,inputs,_ = load()
    tracks = {r['track_id']:r for r in read(RUN/'primary_tracks.csv')}
    curves = {(r['X_track'],r['Z_track']):r for r in read(RUN/'ope_curves.csv')
              if r['X_track'] in EXT and r['Z_track'] in TAGS}
    rows = read(RUN/'ope_rows_integer_exact.csv')
    levels = read(RUN/'raw_levels_classified.csv')
    flags = {(int(r['N']),r['primary_track']):r for r in read(R1/'T7_levels_revised.csv')
             if r['primary_track'] in TAGS}
    hs = np.array([float(tracks[t]['fit_intercept']) for t in TAGS])
    o = np.full((8,4,3),np.nan)
    samples, audit, alternate = [], [], []
    for i,n in enumerate(NS):
        a, m = inputs[i], matched[i]
        o[i,0] = [a['f_s'],a['f_phi'],a['f_t']]
        signed = {(r['X_track'],r['Z_track'],r['insertion']):float(r['lambda_iso_signed'])
                  for r in rows if int(r['N'])==n and r['lambda_iso_signed']
                  and r['publishable']=='True' and r['sector']=='s0_s0'}
        # Alternate external insertions give magnitudes only. Match their
        # relative phase and align the s state with positive f_phi in this test.
        alt=np.array([signed[t,'T0002',ins]/signed[t,'T0001',ins]
                      for t,ins in zip(EXT[1:],('gamma2','tensorG'))])
        assert alt[0]*alt[1]>0 and np.all(o[i,0,1:]>0)
        alternate.append(dict(N=n,phi_base=o[i,0,1],phi_alt=abs(alt[0]),
                              t_base=o[i,0,2],t_alt=abs(alt[1])))
        for j,tag in enumerate(TAGS,1):
            track=tracks[tag]
            if not track['Delta_N'+str(n)]:
                assert tag==TAGS[-1] and n==12
                continue
            vals=[]
            for t,ins,dim in zip(EXT,('singlet','gamma2','tensorG'),(1,5,14)):
                z=signed[t,tag,ins]/signed[t,'T0001',ins]
                magnitude=float(curves[t,tag]['lambda_iso_N'+str(n)])/np.sqrt(dim)
                assert abs(abs(z)-magnitude)<1e-9
                vals.append(z)
            o[i,j]=np.sign(vals[0])*np.array(vals)
            assert np.min(o[i,j])>0
            audit.append(dict(N=n,field=FIELDS[j],track=tag,ell=track['L'],
                              dimension=track['Delta_N'+str(n)],reference_h=hs[j-1],
                              nearest_level_class=flags[n,tag]['revised_class'],
                              nearest_primary_weight=flags[n,tag]['w_primary'],
                              stable=track['all_kappa_stable'],phase=np.sign(vals[0]),
                              f_s=o[i,j,0],f_phi=o[i,j,1],f_t=o[i,j,2]))
        def level(parent,L=1):
            r,=[r for r in levels if int(r['N'])==n and r['parent_track']==parent
                and int(r['L'])==L and r['parent_level']==str(float(L))]
            assert r['cls']=='descendant'
            return float(r['Delta'])
        for g in (*[b/10 for b in range(7,16)],None):
            tuned=g is None
            r=m if tuned else grid[n,g]
            y=np.full(len(NAMES),np.nan)
            y[:4]=[float(r[k]) for k in ('S','phi','t','stress')]
            if tuned:
                y[4:7]=[level(t) for t in EXT]-y[:3]-1
                y[7:9]=[float(m[k])-3 for k in ('J1','J2')]
                y[9:11]=[float(m[k])-y[3]-1 for k in ('T2','T3')]
                y[11]=level(EXT[1],2)-2*level(EXT[1])+y[1]
            else:
                y[7]=float(r['curlJ'])-3
                if r['dphi']:
                    y[5]=float(r['dphi'])-y[1]-1
                    y[11]=float(r['ddphi'])-2*float(r['dphi'])+y[1]
                if r['dJ']:
                    if np.isfinite(y[5]):
                        assert abs(y[5]-float(r['dphi_gap'])+1)<1e-9
                        assert abs(y[11]-float(r['ddphi_gap'])+2*float(r['dphi_gap']))<1e-9
                    y[5:7]=[float(r[k])-1 for k in ('dphi_gap','dt_gap')]
                    y[8]=float(r['dJ'])-3
                    y[11]=float(r['ddphi_gap'])-2*float(r['dphi_gap'])
            samples.append((n,float(r['g']),tuned,y))
    return samples,inputs,o,hs,audit,alternate


SAMPLES,INPUTS,OPE,HS,OPE_AUDIT,ALTERNATE = unpack()
NN,GG,TUNED = [np.array(a) for a in list(zip(*SAMPLES))[:3]]
OBS = np.stack([r[-1] for r in SAMPLES])
FJ = np.array([r['f_J_HF'] for r in INPUTS])[NN-5]
FT = np.array([r['f_stress'] for r in INPUTS])[NN-5]


def recenter(ref):
    """Transport the same microscopic insertion, NOT a new normalization of the state s."""
    raw=read(SRC/'fixed.csv')
    out=[]
    for n,a in zip(NS,INPUTS):
        r=sorted([r for r in raw if int(r['N'])==n and .5<=float(r['g'])<=2],key=lambda r:float(r['g']))
        val=np.array([[float(b[k]) for k in ['S','phi','t','stress']] for b in r])
        gap=np.array([float(b['EJ'])-float(b['E0']) for b in r])
        y=np.column_stack([val/2,np.ones(len(r))])*gap[:,None]
        u=a['g_star'] if ref is None else ref
        near=np.sort(np.argsort(abs(GRID-u))[:8])
        coef=np.polynomial.polynomial.polyfit(GRID[near]-u,y[near],7)
        f=(a['beta1']*coef[0]-(u*a['beta1']+a['beta2'])*coef[1])/((4*np.pi)**1.5*(2*n-1)*a['Z'])
        out.append(f)
    return np.array(out)


TRANSPORT={'star':recenter(None),'atQMC':recenter(G),'at095':recenter(.95),'at100':recenter(1.)}
np.testing.assert_allclose(TRANSPORT['star'][:,:3],OPE[:,0],rtol=0,atol=1e-5)


def design(d,ops=(1,2,3),hs=HS,angles=None,mode="byN",shift=0,curv=False,gc=None,
           relax=False):
    """Linear map of response products for given limiting dimensions.

    For each unmeasured spinning structure, leave a splitting free while
    fixing the trace on the whole first level by the quadratic Casimir.
    """
    x=(NN-shift)/(12-shift)
    z=(GG-PIVOT)/.1
    coeff=OPE.copy()
    coeff[-1,3]=OPE[-2,3]  # prediction sensitivity only, never used in training
    if mode=='N11': coeff[:,1:]=OPE[-2,1:]
    if mode=='N10': coeff[:,1:]=OPE[-3,1:]
    if mode=='extrap4': coeff[-1,3]=2*OPE[-2,3]-OPE[-3,3]
    if mode=='N12s': coeff[:,0]=OPE[-1,0]
    if mode=='alternate': coeff[:,0,1:]=[[r['phi_alt'],r['t_alt']] for r in ALTERNATE]
    if mode in TRANSPORT: coeff[:,0]=TRANSPORT[mode][:,:3]
    cols={}
    for idx,q in enumerate((0,)+tuple(ops)):
        name=FIELDS[q]
        h=d[0] if q==0 else hs[q-1]
        l=ELL[q]
        ll=l*(l+1)
        C=h*(h-3)+ll
        v=coeff[NN-5,q]
        a=np.zeros_like(OBS)
        a[:,:3]=v
        a[:,4:7]=C*v/(6*d)
        a[:,11]=v[:,1]*(C*(C-10)+2*ll*(h-1)*(h-2))/(60*d[1]*(1+d[1]))
        j=np.zeros_like(a)
        j[:,:3]=-d/2
        j[:,3]=-1.5
        j[:,4:11]=-.5
        tau=np.zeros_like(a)
        tau[:,3]=1
        if l==0:
            j[:,7:9]+=C/np.array([4.,20.])
            tau[:,9:11]=C/np.array([6.,42.])
        else:
            j[:,7:9]+=C/12
            tau[:,9:11]=C/18
            if l==2 and not relax:
                tau[:,9:11]=[(C-12)/6,(C+24)/42]
        power=x**((3-h)/2)
        if not q:
            fj,ft=(FJ,FT) if mode!='N12s' else (FJ[-1],FT[-1])
            if mode in TRANSPORT: fj,ft=TRANSPORT[mode][NN-5,4],TRANSPORT[mode][NN-5,3]
            red=(a+j*np.asarray(fj).reshape(-1,1)+tau*np.asarray(ft).reshape(-1,1))*power[:,None]
            if gc is None:
                cols['s0']=red
                cols['slope']=red*z[:,None]
            else:
                cols['slope']=red*((GG-gc)/.1)[:,None]
            if curv: cols['curv']=red/x[:,None]
            continue
        if angles is not None:
            angle=angles[idx-1]
            power=power*(np.cos(angle)+z*np.sin(angle))
        cols[name]=a*power[:,None]
        cols[name+'_J']=j*power[:,None]
        cols[name+'_T']=tau*power[:,None]
        if l:
            u,w=np.zeros_like(a),np.zeros_like(a)
            u[:,7:9]=[5/6,-1/6]
            w[:,9:11]=[7/9,-2/9]
            cols[name+'_splitJ']=u*power[:,None]
            if l==4 or relax: cols[name+'_splitT']=w*power[:,None]
    return list(cols),np.stack(list(cols.values()),axis=-1)


def select(lo,hi,gs,mask):
    assert all(np.sum((GG==g)&~TUNED)==len(NS) for g in gs)
    keep=(NN>=lo)&(NN<=hi)
    keep=keep[:,None]&(TUNED|np.isin(GG,gs))[:,None]&np.isfinite(OBS)
    if mask in ('extra','extraZ'): keep[TUNED]=keep[TUNED]&np.isin(np.arange(len(NAMES)),[4,9,10])
    if mask=='fixed': keep[TUNED]=False
    if mask=='tuned': keep[~TUNED]=False
    if mask=='scalars': keep[:,3:]=False
    if mask=='primary': keep[:,4:]=False
    if mask=='noT': keep[:,9:11]=False
    if mask in ('withZ','extraZ'): return keep
    keep[:,11]=False
    return keep


def solve(ops=(1,2,3),lo=7,hi=11,gs=GS,mask='extra',vary=False,seed=None,
          hs=HS,mode='byN',shift=0,curv=False,gc=None,relax=False):
    sel=select(lo,hi,gs,mask)
    assert hi<=11 or 3 not in ops
    def model(z):
        d=z[:3]
        labels,A=design(d,ops,hs,z[3:] if vary else None,mode,shift,curv,gc,relax)
        base=np.zeros_like(OBS)
        base[:,:4]=np.r_[d,3.]
        B=A[sel]
        co,_,rank,sval=np.linalg.lstsq(B,(OBS-base)[sel],rcond=1e-11)
        return base+A@co,dict(zip(labels,co)),A*co,rank,sval
    def loss(z):return (model(z)[0]-OBS)[sel]
    init=[2.60,.55,1.35]+([0.]*len(ops) if vary else [])
    if seed is not None: init=seed
    lower=[.5,.5,.5]+([-np.inf]*len(ops) if vary else [])
    upper=[3.,3.,3.]+([np.inf]*len(ops) if vary else [])
    res=least_squares(loss,init,bounds=(lower,upper),ftol=2e-10,xtol=1e-10,gtol=2e-10)
    y,b,parts,rank,sval=model(res.x)
    err=y-OBS
    root=gc if gc is not None else PIVOT-.1*b['s0']/b['slope']
    def rms(arr): return np.sqrt(np.mean(arr**2)) if len(arr) else np.nan
    test=select(hi+1,hi+1,gs,mask)
    def rms_grp(m,k):return rms(err[:,k][m[:,k]])
    out=dict(ops='+'.join(FIELDS[i] for i in (0,)+tuple(ops)),Nmin=lo,Nmax=hi,relax=relax,
             gs=str(gs),mask=mask,mode=mode,vary=vary,shift=shift,curvature=curv,
             gc_fixed=gc is not None,gc=root,inside=min(gs)<=root<=max(gs),
             s=res.x[0],phi=res.x[1],t=res.x[2],kappa=10*b['slope'],
             rms=rms(err[sel]),primary=rms_grp(sel,slice(3)),stress=rms_grp(sel,[3]),
             Jdesc=rms_grp(sel,[7,8]),Tdesc=rms_grp(sel,[9,10]),
             Zphi=rms(err[select(lo,hi,gs,'withZ')[:,11]&~TUNED,11]),
             test_rms=rms(err[test]),test_primary=rms_grp(test,slice(3)),
             test_J=rms_grp(test,[7,8]),test_T=rms_grp(test,[9,10]),
             max_component=np.max(abs(parts[sel])),nobs=sel.sum(),npar=len(res.x)+len(b),
             rank=rank,cond=sval[0]/sval[-1] if sval[-1]>0 else np.inf,success=res.success,
             hs=json.dumps(list(hs)),angles=json.dumps(res.x[3:].tolist()),coeff=json.dumps(b))
    return out,y,sel,res.x


def training_h(hi):
    def intercept(tag):
        p=[r for r in OPE_AUDIT if r['track']==tag and 6<=r['N']<=hi]
        return np.polyfit([1/r['N'] for r in p],[float(r['dimension']) for r in p],1)[1]
    return np.array([intercept(t) for t in TAGS])


def run():
    DEST.mkdir(exist_ok=True)
    def dump(name,rows):write("multi/"+name+".csv",rows)
    dump('ope',OPE_AUDIT)
    dump('routes',ALTERNATE)
    dump('transport',[dict(N=n,ref=key,**dict(zip(('s','phi','t','T','J'),f)))
                       for key,mat in TRANSPORT.items() for n,f in zip(NS,mat)])
    wide=tuple(i/10 for i in range(7,16))
    mid=(.8,.9,1.,1.1)
    bracket=(.8,.9,1.,1.1,1.2,1.3)
    configs=dict(single=dict(ops=(),vary=False),scalar=dict(ops=(1,)),
                 spin2=dict(ops=(1,2)),spin4=dict(ops=(1,3)),combined={},
                 constant=dict(vary=False),lo5=dict(lo=5),lo6=dict(lo=6),lo8=dict(lo=8),
                 predict11=dict(hi=10),no_tuned_gaps=dict(mask='fixed'),
                 fit_all_at_tuned=dict(mask='all'),include_Z=dict(mask='extraZ'),
                 relaxed=dict(relax=True),fit_exponents=dict(hs=HS),refN11=dict(mode='N11'),
                 refN10=dict(mode='N10'),C4alternative=dict(mode='extrap4'),
                 shift=dict(shift=1),curv=dict(curv=True),center095=dict(mode='at095'),
                 center100=dict(mode='at100'),centerQMC=dict(mode='atQMC'),
                 mid=dict(gs=mid),broad=dict(gs=wide),bracket=dict(gs=bracket),
                 mid_Z=dict(gs=mid,mask='extraZ'),broad_Z=dict(gs=wide,mask='extraZ'),
                 broad_curv=dict(gs=wide,curv=True),broad_Z_curv=dict(gs=wide,curv=True,mask='extraZ'),
                 broad_relax_Z=dict(gs=wide,mask='extraZ',relax=True),
                 broad_Z_center=dict(gs=wide,mask='extraZ',mode='atQMC'),
                 broad_curv_fixed=dict(gs=wide,curv=True,gc=G),
                 broad_Z_fixed=dict(gs=wide,gc=G,mask='extraZ'),
                 broad_Z_curv_fixed=dict(gs=wide,curv=True,gc=G,mask='extraZ'),
                 broad_Z_lo8=dict(gs=wide,lo=8,mask='extraZ'),broad_lo8=dict(gs=wide,lo=8),
                 broad_Z_lo6=dict(gs=wide,lo=6,mask='extraZ'),broad_lo6=dict(gs=wide,lo=6),
                 predict11_scalar=dict(hi=10,ops=(1,)),predict11_spin2=dict(hi=10,ops=(1,2)),
                 predict11_spin4=dict(hi=10,ops=(1,3)),
                 broad_Z_constant=dict(gs=wide,mask='extraZ',vary=False),
                 alt_local=dict(mode='alternate'),alt_wide=dict(gs=wide,mode='alternate'),
                 alt_wide_Z=dict(gs=wide,mode='alternate',mask='extraZ'),
                 alt_wide_Z_curv=dict(gs=wide,mode='alternate',mask='extraZ',curv=True),
                 broad_center=dict(gs=wide,mode='atQMC'),bracket_Z=dict(gs=bracket,mask='extraZ'),
                 light_spin4=dict(hs=np.array([5.89,4.87,5.02])),
                 fixedQMC=dict(gc=G),fixedQMC_curv=dict(gc=G,curv=True),
                 fixedQMC_Z=dict(gc=G,mask='extraZ'),fixedQMC_center=dict(gc=G,mode='atQMC'),
                 fixedQMC_broad=dict(gc=G,gs=wide),fixedQMC_const=dict(gc=G,vary=False))
    for p in (.8,.85,.9,.95,1.,1.05,1.1,1.2,1.3,1.4):
        configs["profile_"+str(p)]=dict(gc=p)
    starts=[[0.,0.,0.],[.4,-.25,.2],[-.6,.78,-.5],[1,-1.2,.9],[0,.4,.3],[-.7,-.7,-.7]]
    results,tests,attempts,ctr=[],[],[],[]
    for key,kw in configs.items():
        opts=dict(vary=True,hs=training_h(kw.get('hi',11)))
        opts.update(kw)
        ops=opts.get('ops',(1,2,3))
        seeds=starts if opts['vary'] else starts[:1]
        runs=[]
        for idx,s in enumerate(seeds):
            seed=[2.60,.55,1.35]+([s[q-1] for q in ops] if opts['vary'] else [])
            result=solve(**opts,seed=seed)
            attempts.append(dict(case=key,initial=idx,**result[0]))
            if result[0]['success']: runs.append(result)
        r,y,mask,theta=min(runs,key=lambda result: result[0]['rms'])
        results.append(dict(case=key,**r))
        if key in ('single','scalar','spin2','spin4','combined','curv','broad','fixedQMC',
                   'include_Z','broad_Z','predict11','C4alternative','fixedQMC_curv',
                   'broad_curv','broad_Z_curv','fixedQMC_broad','broad_Z_fixed',
                   'broad_curv_fixed','broad_Z_curv_fixed'):
            print(key,*(round(float(r[k]),5) for k in
                  ('gc','s','phi','t','rms','Jdesc','Tdesc','test_rms','test_J','test_T','Zphi','max_component')))
            tests.extend(dict(case=key,N=n,g=g,tuned=tuned,field=field,used=mask[idx,j],
                              data=OBS[idx,j],fit=y[idx,j],error=y[idx,j]-OBS[idx,j])
                         for idx,(n,g,tuned,_) in enumerate(SAMPLES) if n>=r['Nmin'] and
                         (tuned or g in opts.get('gs',GS)) for j,field in enumerate(NAMES)
                         if np.isfinite(OBS[idx,j]))
        if key in ('combined','fixedQMC','curv','fixedQMC_curv','broad'):
            b=json.loads(r['coeff'])
            labels,A=design(theta[:3],ops,opts['hs'],theta[3:],curv=opts.get('curv',False),gc=opts.get('gc'))
            term=A*np.array([b[k] for k in labels])
            np.testing.assert_allclose(term.sum(2)+np.r_[theta[:3],3.,np.zeros(8)],y,atol=1e-9)
            # Independent trace identity and predicted finite-size zero of the s field.
            for i in np.where(TUNED&(NN>=r['Nmin']))[0]:
                n=NN[i]
                w=lambda v:4*v[9]+14*v[10]-1.5*(2*v[7]+10*v[8])
                ff={k:sum(term[i,3,j] for j,l in enumerate(labels)
                          if l.split('_')[0]==k or (k=='s' and l in ('s0','slope','curv'))) for k in FIELDS}
                h=np.r_[theta[0],opts['hs']]
                C=h*(h-3)+np.array([0,0,6,20])
                np.testing.assert_allclose(C@list(ff.values()),w(y[i]),atol=1e-10)
                ctr.append(dict(case=key,N=n,g_star=GG[i],W_data=w(OBS[i]),W_model=w(y[i]),
                                F_data=OBS[i,3]-3,F_model=y[i,3]-3,
                                g_zero=r["gc"]-b.get("curv",0)*12/n/r["kappa"],**ff))
    dump('fits',results)
    dump('attempts',attempts)
    dump('comparison',tests)
    dump('trace',ctr)
    (DEST/'sources.json').write_text(json.dumps(HASH,ensure_ascii=False,indent=2),encoding='utf-8')


if __name__=="__main__":
    run()
