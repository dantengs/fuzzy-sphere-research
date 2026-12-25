"""Exploratory post-reveal projections only. No sampling, retuning or blind decisions."""
import csv,sys
from pathlib import Path
import numpy as np
from paths import read,save,archive,old,operators,require,verify,analysis
import estimate as est
import aggregate
sys.path.insert(0,str(old/'pairanalysis'))
import expanded
E=est.E
out=Path(sys.argv[1])
cfg=read(old/'p03/plan.json')['mc']
frozen=read('lock1/predictions.json')['methods']
with np.load('lock1/vectors.npz') as f:
    c=float(f['c'])
    verify(est.basis(c),f['F'],'frozen operator')
eye=np.eye(8)
l=np.arange(4,-1,-1)
x=(l*(l+1)-12)/2.
q=np.stack([np.ones(5),x/6,(x*x+x/2-12)/21])
Q=np.column_stack([8*q[:,::2],q*np.array([-3.,1.,-3.,1.,-3.])])
b2=np.r_[np.zeros(3),q[2]]
ostar=est.basis(c)[0]
s1,s2=operators()[:,:8]
verify(s1,.5*Q[0]-Q[1]/3,'angular one')
verify(s2,Q[0]/3-Q[1]/3+Q[2]/21,'angular two')
vectors={'A':eye[1:3],'B':ostar,'V0':eye[0],'Q0':Q[0],'Q1':Q[1],'Q2':Q[2],'B2':b2,
         'S1':s1,'S2':s2,'Q0_reduced':16*eye[:3].sum(0),
         'multipole4':np.vstack([Q,b2]),'compact4':np.stack([Q[0],ostar,b2,eye[0]])}
vectors={k:np.atleast_2d(a) for k,a in vectors.items()}
nulls={'Npairs':eye[3:].sum(0), 'L2_div6':np.r_[np.zeros(3),q[1]],
       'H':eye[3]-eye[0], 'Casimir_proxy':(Q[0]-vectors['Q0_reduced'][0])/8,
       'V0_residual':eye[0]-(30*Q[0]+51*Q[1]+21*(Q[2]-b2))/280}
def anchor(F,arr):
    return expanded._anchor(F@arr[0]@F.T,F@arr[1]@F.T) if len(F)>1 else dict(direction=[1.],reasons=[])
def spec(F,a,C):
    return est.mkcurve(F@C@F.T,a)
def diagnostic(f,C):
    return float(f@C[0]@f)
def signal(x,t):
    return x['mc']['signal'].get(t+'_fixed',{}).get('snr')
def pairdata(i):
    def get(mode):
        with np.load(f'{mode}{i%5}/p{i:02d}/{mode}.npz') as z:
            require(list(z['ids'])==[i,i+32],'wrong IDs')
            return {k:z[k] for k in ('M','a','b','w','log')}
    raw=get('paths')
    ver=est.summary(raw,est.conditional(raw,get('swap')))
    def blocks(j):
        d=archive.read(f'sample1/chains/{j}/checkpoints/2/state.bin')
        require(all(int(d[b+'_count'][0])==96 for b in analysis.BLOCKS),'partial block')
        return {k:sum(d[b+'_'+k] for b in analysis.BLOCKS) for k in
                ['weight','energy','spin','spin_one','singlet_one','singlet_two']}
    parts=[blocks(j) for j in (i,i+32)]
    verify(ver['w'],np.array([d['weight'][0] for d in parts]),'reweight')
    bypair={k:parts[0][k]+parts[1][k] for k in parts[0]}
    bypair['weight']=bypair['weight'].item()
    return ver,bypair
def check(reps):
    s0,bl=map(list,zip(*(pairdata(i) for i in range(reps))))
    stats=est.pool(est.stack(s0)); full=est.totals(stats)
    curves=[est.curves(full)]+[est.curves(est.omit(full,stats,i)) for i in range(reps)]
    ref=aggregate.reduce_all(est.stack(bl),cfg)
    verify(est.sym(ref['conn']),np.stack([row[''][:,:3,:3] for row in curves]),'cross-backend pair deletions')
    return curves,ref['j'].real
if len(sys.argv)>2:
    check(2)
    sample=np.exp(-.08*np.arange(12)*2)[:,None,None]
    r=spec(vectors['B'],anchor(vectors['B'],None),sample*eye)
    verify(r['candidate_gap'],2.,'single exponential')
    save(out/'check.json',dict(ok=True))
    sys.exit()
curves,j=check(32)
pred=E._run(curves[0][''][:,:3,:3],j[0],[x[''][:,:3,:3] for x in curves[1:]],j[1:,:,None])
J=pred['J']
dJ=[x['J'] for x in pred['deletions']]
js=np.array([y['candidate_gap'] for y in dJ])
records={};deltas={}
for k,F in vectors.items():
    anc=[anchor(F,x['']) for x in curves]
    for route in (['','P','R','U'] if k in ['A','B'] else ['','R']):
        name=k+route
        s,*sr=[spec(F,a,x[route]) for a,x in zip(anc,curves)]
        E._finish_s(s,sr)
        r=E._ratio(s,J)
        rr=[E._ratio(v,u) for v,u in zip(sr,dJ)]
        E._precision(r,rr,'ratio')
        if name in frozen:
            orig=frozen[name]
            verify(s['candidate_gap'],orig['candidate_gap'],name+' gap')
            verify(s['mc']['gap_se'],orig['mc']['gap_se'],name+' uncertainty')
            verify(signal(s,'M2'),signal(orig,'M2'),name+' SNR')
            require(s['accepted']==orig['accepted'],name+' original gate')
        if name=='A':
            verify(r['mc']['ratio_se'],pred['ratio']['mc']['ratio_se'],'ratio independent regression')
        v=s['anchor']['direction']
        v=None if v is None else np.array(v)@F
        vals=[y['candidate_gap'] for y in sr]
        corr=None if None in vals or None in js else float(np.corrcoef(vals,js)[0,1])
        records[name]=dict(route=route or 'pool',operator=k,S=s['candidate_gap'],se=s['mc']['gap_se'],
            SNR_M2=signal(s,'M2'),SNR_M3=signal(s,'M3'),S_gate=s['accepted'],S_reasons='|'.join(s['reasons']),
            S_invalid_loo=len(s['mc']['invalid_loo']),anchor_cond=s['anchor'].get('condition'),
            J=J['candidate_gap'],J_se=J['mc']['gap_se'],corr_SJ=corr,
            Delta_s=r['candidate_ratio'],Delta_se=r['mc']['ratio_se'],ratio_gate=r['accepted'],
            ratio_reasons='|'.join(r['reasons']))
        deltas[name]=dict(S=vals,delta=[y['candidate_ratio'] for y in rr],
            vector=None if v is None else v.tolist(),s_drift=s['mc']['drift_upper'],r_drift=r['mc']['drift_upper'])
refdir=Path('reference/job-43354/sealed')
ref={};ej={}; matched={}
for key,path in [('continuous200','continuum/curve200.npz'),('continuous300','continuum/curve300.npz'),
                 ('discrete200','step/curve200.npz'),('ground',None)]:
    with np.load(refdir/(key+'.npz')) as f:
        C=ref[key]=est.sym(f['conn'])
        if key=='ground': first=est.sym(f['first'])
    if path:
        with np.load(old/'ed01'/path) as f:
            verify(est.sym(f['conn']),C[:,:3,:3],key+' same ordered V')
            rawj=f['j'].real
            jj=E.raw._channel('J',rawj[:,None],None)[0]
            weighted=E.raw._estimate('J',rawj[:,None],E.raw._covariance(j[1:,:,None]),True)
            ej[key]=dict(candidate_gap=jj['candidate_gap'],using_MC_covariance=weighted['candidate_gap'],
                         reasons=jj['reasons'],raw=rawj.tolist())
    for k,F in vectors.items():
        z=spec(F,anchor(F,C),C)
        E._finish_s(z,None)
        matched.setdefault(k,{})[key]=dict(gap=z['candidate_gap'],condition=z['anchor'].get('condition'),
                                             gate=z['accepted'],reasons=z['reasons'])
for name,row in records.items():
    v=deltas[name]['vector']
    h=matched[row['operator']]
    row.update(exact_step_refit=h['discrete200']['gap'],exact_cont_refit=h['continuous200']['gap'],
               exact_ground_refit=h['ground']['gap'],exact_ground_cond=h['ground']['condition'],
               exact_step_fixed=None,first_fraction_t0=None)
    if v is not None:
        v=np.array(v)
        row.update(first_fraction_t0=float(diagnostic(v,first)/diagnostic(v,ref['ground'])),
                   exact_step_fixed=spec(v[None],dict(direction=[1.],reasons=[]),ref['discrete200'])['candidate_gap'])
bench=read('bench/FuzzifiED.json')
null={}
for k,v in nulls.items():
    det={z:diagnostic(v,w) for z,w in ref.items()}
    for u in ('','R'):
        y,*rep=[diagnostic(v,p[u]) for p in curves]
        null[k+u]=dict(C0=y,C0_se=float(est.se(rep)),exact=det)
with (out/'screen.csv').open('x',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['method']+list(records['A']))
    w.writeheader()
    for name,row in records.items():w.writerow(dict(method=name,**row))
save(out/'details.json',dict(note='Post-unblinding N5, fixed older rules, 32 paired deletions, no fresh samples. R uses pooled anchors. Exact fixed uses fitted MC direction. No further gates certified.',
    J=J,J_loo=js.tolist(),J_step_and_continuum=ej,benchmark=bench,diagnostic=null,
    data=deltas,exact=matched,coeff=c,checks='8 frozen gaps, errors, M2 SNR, gates and independent original blocks agree'))
