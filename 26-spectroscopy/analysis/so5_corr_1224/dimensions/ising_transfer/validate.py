"""Direct spectral ratios. Check raw records, interpolation, CPT and reserved sets."""
from batch import *
from scipy.interpolate import PchipInterpolator
import scipy,platform
from importlib.metadata import version
def cross():
    ref=D.parents[2]/'ising_cpt_public'
    sys.path.insert(0,str(ref))
    import cpt
    assert Path(cpt.__file__).resolve()==ref/'cpt.py'
    mx=0.
    for d in ([.518148806,1.41262528],[.6618,2.4745],[.55222,2.55403]):
        v,m,h=cpt.matrices(d,fs=np.ones((5,2)),six=True)
        for j,tag in enumerate('se'):
            q=factors(d[j],h,np.array([0,0,4,2,6]))
            sel=[cpt.TAGS.index(tag+t) for t in ('','1','20','22','31','33')]
            mx=max(mx,abs(q-m[sel]).max())
    assert mx<1e-10
    err={}
    for label in ('all','slopes','six_qmc'):
        s,a,p=solve(label,**cases[label])
        assert not p['fit'][:,8:].any()
        assert np.all(NN[p['tr']]<12)
        raw=Y.copy()
        raw[:,8:]*=-9.5
        raw[NN==12]*=2.
        raw*=np.linspace(.31,2.1,len(NN))[:,None]
        t,b,q=solve(label,**cases[label],Y0=raw)
        err[label]=max(abs(s[k]-t[k]) for k in ('s','phi','t','gc','train'))
        assert err[label]<2e-5
    return mx,err
def direct():
    records=read(SRC/'fixed.csv')
    out=[];diagnostics=[]
    for i in np.flatnonzero(TUNED):
        n=NN[i]
        r=sorted([a for a in records if int(a['N'])==n and .5<=float(a['g'])<=2],key=lambda a:float(a['g']))
        def interp(k):
            a=[(float(b['g']),float(b[k])) for b in r if b[k]]
            x,y=np.array(a).T
            return float(PchipInterpolator(x,y)(G))
        keys=('S','phi','t','dphi_gap','dt_gap')
        q=np.array([interp(k) for k in keys])
        def gaps(i):return np.r_[Y[i,:3],Y[i,3]-Y[i,1],Y[i,7]-Y[i,2]]
        j,=np.flatnonzero((NN==n)&(GG==.9))
        lo,hi=gaps(j),gaps(j+1)
        lin=lo+((G-.9)/.1)*(hi-lo)
        for k,g,a in [('old',GG[i],gaps(i)),('g09',.9,lo),('g10',1.,hi),('qmc',G,q),('linear',G,lin)]:
            gap=np.mean(a[3:])
            v=dict(N=n,path=k,g=g,Pphi_gap=a[3],Pt_gap=a[4],gap_mean=gap)
            for name,z in zip(names[:3],a[:3]):
                v[name+'_J']=z;v[name]=z/gap;v[name+'_Pphi']=z/a[3];v[name+'_Pt']=z/a[4]
            out.append(v)
        d=OBS[i]
        test=lambda e:(e[2]-7*e[3])/3-(e[0]-5*e[1])/2
        null=test(d[7:11])
        alpha=3/d[3]
        assert abs(test(alpha*(1+d[7:11])-1)-alpha*null)<1e-12
        rr=read(AUDIT/f'N{n:02}/unified/levels_dedup.csv')
        def lowest(c,l,p):return min(float(u['energy']) for u in rr if float(u['C2'])==c and float(u['L'])==l and float(u['P'])==p)
        e=np.array([lowest(*z) for z in [(3,1,1),(3,1,-1),(3,2,1),(0,2,1),(0,2,-1),(0,3,1)]])
        eg=lowest(0,0,1)
        raw=2*(e[[1,2,4,5]]-e[[0,0,3,3]])/(e[0]-eg)-1
        assert abs(test(raw)-null)<1e-10
        diagnostics.append(dict(N=n,g=GG[i],Dnull_J=null,Dnull_T=test(alpha*(1+d[7:11])-1),Dnull_raw=test(raw),split2=Y[i,5]-Y[i,4],split3=Y[i,8]-Y[i,9],ratio=(Y[i,8]-Y[i,9])/(Y[i,5]-Y[i,4])))
    save('paths',out);save('diagnostics',diagnostics)
    hf=[]
    for row in read(SRC/'responses.csv'):
        if row['method'].startswith('DMRG'):
            val,t,ds,dt=[float(row[k]) for k in ('S','stress','dS','dT')]
            hf.append(dict(**row,ratio=3*val/t,derivative=3/t*(ds-val*dt/t)))
    save('DMRG_checks',hf)
    return out,diagnostics
def main():
    fits=read(D/'fits.csv');attempts=read(D/'attempts.csv')
    assert len(fits)==len(cases) and len(attempts)==3*len(fits)
    assert all(int(r['rank'])==int(r['p'])-3 for r in fits)
    h=json.loads((D/'sources.json').read_text(encoding='utf8'))
    for f,v in h.items():assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==v
    mx,err=cross()
    data,diagnostics=direct()
    by={(r['N'],r['path']):r for r in data}
    for key in ('qmc','old','g09','g10','linear'):
        print(key,[round(by[12,key][op],6) for op in ('s','phi','t')],[round(by[12,key][op]-by[8,key][op],6) for op in ('s','phi','t')])
    print('N12',by[12,'qmc'])
    checks=dict(models=len(fits),attempts=len(attempts),success=sum(a['success']=='True' for a in attempts),
                input_files=len(h),max_error_Ising=mx,invariance=err,checked_levels=len(log),
                max_error_raw=max(abs(r['Delta']-r['raw_delta']) for r in log),
                max_error_Dnull=max(abs(r['Dnull_raw']-r['Dnull_J']) for r in diagnostics),
                python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                PyPDF2=version('PyPDF2'),matplotlib=version('matplotlib'))
    print(checks)
    (D/'checks.json').write_text(json.dumps(checks,indent=2),encoding='utf8')
if __name__=='__main__':main()

