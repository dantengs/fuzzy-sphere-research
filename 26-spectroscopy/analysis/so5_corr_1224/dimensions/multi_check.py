"""Reapply each fitted correction to the observed stress ratios on the ED grid."""
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from multi import design, FIELDS, OBS, TUNED, NN, GG, DEST, read, write, NAMES, SRC


def run():
    fits=read(DEST/'fits.csv')
    corrected=[]
    towers=[]
    decomp=[]
    slopes=[]
    hf,=[q for q in read(SRC/'responses.csv') if q['N']=='12' and q['method']=='DMRG HF wider']
    for r in fits:
        key=r['case']
        if key not in ['combined','broad','broad_Z','broad_curv','broad_Z_curv',
                       'fixedQMC_broad','broad_curv_fixed','broad_Z_fixed','broad_Z_curv_fixed']:
            continue
        b=json.loads(r['coeff'])
        d=np.array([float(r[k]) for k in ('s','phi','t')])
        ginf=float(r['gc'])
        labels,A=design(d,hs=json.loads(r['hs']),angles=json.loads(r['angles']),
                        curv=r['curvature']=='True',gc=ginf if r['gc_fixed']=='True' else None)
        terms=A*np.array([b[l] for l in labels])
        irr=np.array([l.split('_')[0] in FIELDS[1:] for l in labels])
        fi=terms[:,3,irr].sum(-1)
        F=OBS[:,3]-3
        Fmodel=terms[:,3].sum(-1)
        part={op:terms[:,:,[i for i,l in enumerate(labels) if l.split('_')[0]==op
                          or (op=='s' and l in ('s0','slope','curv'))]].sum(-1) for op in FIELDS}
        base=np.r_[d,3.,np.zeros(8)]
        pred=base+terms.sum(-1)
        np.testing.assert_allclose(base+sum(part.values()),pred,atol=1e-10)
        for i in np.flatnonzero((NN>=7)&(TUNED|np.isin(GG,[.9,1.]))):
            for j,field in enumerate(NAMES):
                decomp.append(dict(case=key,N=NN[i],g=GG[i],field=field,base=base[j],
                                   **{op:part[op][i,j] for op in FIELDS},fit=pred[i,j],ED=OBS[i,j]))
        # OPE values frozen at fixed N imply a constant g derivative for this ansatz.
        sl=(NN==12)&np.isin(GG,[.9,1.])
        for idx,label in [(0,'dS'),(3,'dT')]:
            slopes.append(dict(case=key,field=label,model=np.diff(pred[sl,idx]).item()/.1,
                               ED_secant_09_to_10=np.diff(OBS[sl,idx]).item()/.1,
                               DMRG_g=hf['g0'],DMRG_HF=hf[label]))
        if key=='combined':continue
        for n in range(7,13):
            k=(NN==n)&~TUNED
            at=np.flatnonzero((NN==n)&TUNED).item()
            gs=GG[k]
            f=PchipInterpolator(gs,F[k]-fi[k],extrapolate=False)
            zeros=f.roots(extrapolate=False)
            linear=gs[:-1]-(F[k]-fi[k])[:-1]*np.diff(gs)/np.diff(F[k]-fi[k])
            lin=linear[(linear>=gs[:-1])&(linear<=gs[1:])]
            g0=ginf-b.get('curv',0)*12/n/float(r['kappa'])
            assert np.allclose(np.interp(g0,gs,Fmodel[k]-fi[k]),0,atol=1e-9) or not gs[0]<=g0<=gs[-1]
            # Comparing the correction with the ED data is different from setting the fitted field to zero.
            corrected.append(dict(case=key,N=n,g_star=GG[at],gc=ginf,g_field_zero=g0,
                                  nroots=len(zeros),g_retuned=zeros[0] if len(zeros)==1 else '',
                                  all_roots=json.dumps(zeros.tolist()),linear_roots=json.dumps(lin.tolist()),
                                  F_irr_star=fi[at],F_model_star=Fmodel[at],F_ED_star=F[at],
                                  residual_at_fieldzero=float(f(g0)) if gs[0]<=g0<=gs[-1] else ''))
    data=read(DEST/'comparison.csv')
    for r in data:
        if r['tuned']!='True' or r['field']!='T3':continue
        case,n=r['case'],int(r['N'])
        q={a['field']:a for a in data if a['case']==case and a['N']==str(n) and a['tuned']=='True'}
        def null(col):
            j1,j2,t2,t3=[float(q[l][col]) for l in ['J1','J2','T2','T3']]
            return (t2-7*t3)/3-(j1-5*j2)/2
        if case in ('single','scalar'):assert abs(null('fit'))<1e-10
        towers.append(dict(case=case,N=n,g=r['g'],null_ED=null('data'),
                           null_model=null('fit'),residual=null('fit')-null('data')))
    write('multi/retuned.csv',corrected)
    write('multi/null.csv',towers)
    write('multi/contributions.csv',decomp)
    write('multi/slopes.csv',slopes)


if __name__=='__main__':
    run()
