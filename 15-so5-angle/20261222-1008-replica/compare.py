"""Single post-review comparison. No feedback to production or selection."""
import csv,sys
from datetime import datetime,timezone
from pathlib import Path
from paths import read,save,require,archive,old,operators
from estimate import *

out=Path(sys.argv[1]); pre=Path('lock1'); ref=Path('reference/job-43354/sealed')
require(archive.digest('lock1.seal')=='3c831c87d008f2b176b26ee8657d0239f3619f2b54bea62cd06ad788aba66536','wrong lock')
ed=old/'fuzz/r1/43179/cold.sealed.json'
require(archive.digest(ed)=='409c444cd66828951a7eb02b8b9ea797e759de76d4d65e11cae71d536f353363','ED changed')
ed=read(ed); goal=ed['S']
pred=read(pre/'predictions.json')
with np.load(pre/'vectors.npz') as z:
    F=z['F']; c=float(z['c']); obs=z['one'][0].real
    op={k:z['op_'+k]@F for k in ['A','B'] if 'op_'+k in z}
label=['V0','V2','V4','D0','D1','D2','D3','D4']
keys=['continuous200','continuous300','discrete200','ground']
exact={};S=operators()
def static(o):
    v=S[:,:8]@o.real+S[:,8]
    return dict(S1=v[0],S2=v[1],residual=v[1]-c*v[0],ideal_c=v[1]/v[0] if v[0] else None)
for k in keys:
    with np.load(ref/(k+'.npz')) as a:
        require(list(a['labels'])==label and np.allclose(a['tau'],np.arange(12)*.08),'exact labels')
        C=sym(a['conn'])
        ex=extract({'':F@C@F.T})
        x=dict(mid=static(a['one'][0]))
        for m in ['A','B']:
            r=ex[m]; E._finish_s(r,None)
            y=dict(gap=r['candidate_gap'],gate=r['accepted'],reasons=r['reasons'],drift=r['relative_drift'])
            if m in op:
                v=op[m]; line=v@C@v
                p=series(line)
                y.update(measured_op_gap=float(-np.log(p[2]/p[0])/.16) if 0<p[2]<p[0] else None,
                         measured_op_curve=line.tolist())
                if 'first' in a:
                    y['fraction']=(v@sym(a['first'])@v/line).tolist()
            x[m]=y
        exact[k]=x
check={}
def delta(x,y):
    return None if x is None or y is None or y<=0 else x/y-1
def accept(x,a):
    return x is not None and abs(x)<=a
for method,d in pred['methods'].items():
    base=method[0]
    a,b,u,h=[exact[k][base] for k in keys]
    x=d['candidate_gap']; e=d['mc']['gap_se']
    z=None if x is None or u['gap'] is None or not e else (x-u['gap'])/e
    checks=dict(precision=d['accepted'],vs_ed=accept(delta(x,goal),.1),
                match=accept(z,3),depth=accept(delta(b['gap'],a['gap']),.02),
                step=accept(delta(u['gap'],a['gap']),.05),
                exact=all(v['gate'] and accept(delta(v['gap'],goal),.05) for v in [a,b,u]))
    s=d['mc']['signal']
    def snr(k):return s.get(k,{}).get('snr')
    check[method]=dict(estimate=x,se=e,residual=delta(x,goal),z_match=z,
        z_ed=(x-goal)/e if x is not None and e else None,
        gate=all(checks.values()),checks=checks,snr_m0=snr('M0_fixed'),snr_m2=snr('M2_fixed'),
        snr_m2_refit=snr('M2_recomputed'),snr04=d.get('curve_snr',[None]*12)[4],snr08=d.get('curve_snr',[None]*12)[8],
        reasons=d['reasons'])
save(out/'comparison.json',dict(op=check,S=goal,ED_E0=ed['E0'],ED_Es=ed['E_S'],c=c,c_se=pred['c_se'],
    observed_mid=static(obs),exact=exact,paired=pred['comparisons'],unblinded=datetime.now(timezone.utc).isoformat()))
with (out/'gaps.csv').open('x',newline='') as f:
    cols=['method','estimate','se','residual','z_match','z_ed','gate','snr_m0','snr_m2','snr_m2_refit','snr04','snr08']
    w=csv.DictWriter(f,cols,extrasaction='ignore');w.writeheader()
    w.writerow(dict(method='FuzzifiED',estimate=goal))
    for k,d in check.items(): w.writerow(dict(d,method=k))
with (out/'correlations.csv').open('x',newline='') as f:
    w=csv.writer(f);w.writerow(['method','tau','C','SE_fixed','SNR_fixed','MC_op_exact_step','MC_op_exact_ground','MC_op_fraction_lowest_ground'])
    for k,d in pred['methods'].items():
        if 'curve' not in d: continue
        for j in range(12):
            u=exact['discrete200'][k[0]]; h=exact['ground'][k[0]]
            w.writerow([k,j*.08,d['curve'][j],d['curve_se'][j],d['curve_snr'][j],u['measured_op_curve'][j],h['measured_op_curve'][j],h['fraction'][j]])
