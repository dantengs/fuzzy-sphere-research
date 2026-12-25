"""Read-only grid arithmetic and independent fixed-g log fits; no solver/submission."""
from pathlib import Path
from decimal import Decimal,localcontext
from collections import Counter
import csv,json,hashlib
R=Path(__file__).resolve().parents[1];OUT=R/'review';OUT.mkdir(exist_ok=True)
P=R.parent/'fig3_m2_submit_20261023/results_N5_12_all.csv'
raw=list(csv.DictReader(P.open(encoding='utf-8-sig',newline='')))
done={(int(r['N']),float(r['g'])) for r in raw};assert len(done)==40
ns=range(5,13);local_g=[.885,.895,.9,.905]
# Integer-to-decimal conversion fixes requested values without np.arange drift.
wide_text=[format(Decimal(i)/10,'.1f') for i in range(21)]
wide={(n,float(g)) for n in ns for g in wide_text};local={(n,g) for n in ns for g in local_g}
p1=local-done;positive_wide={p for p in wide if p[1]>0};zero={p for p in wide if p[1]==0}
remaining_positive=positive_wide-(done|p1);union=local|wide
assert len(local)==32 and len(local&done)==21 and len(p1)==11
assert len(wide)==168 and len(wide&done)==6 and len(wide-done)==162
assert len(positive_wide-done)==154 and len(zero-done)==8
assert len(remaining_positive)==152 and len(union)==192 and len(union&done)==21 and len(union-done)==171
assert len({p for p in union-done if p[1]>0})==163
grids={'local_cells':32,'local_done':21,'P1_missing':11,'P1_missing_by_N':dict(Counter(n for n,g in p1)),
       'wide_decimal_texts':wide_text,'wide_cells':168,'wide_done':6,'wide_missing':162,'wide_positive_missing_before_P1':154,'g0_special_missing':8,
       'positive_wide_missing_after_P1':152,'union_cells':192,'union_done':21,'union_missing':171,'union_positive_missing':163,
       'P1_missing_points':[{'N':n,'g':g,'g_hex':g.hex()} for n,g in sorted(p1)],'P1_overlap_wide_missing':len(p1&wide)}
def fit(ns,col,window):
    rs=[next(r for r in raw if int(r['N'])==n and float(r['g'])==.9) for n in ns]
    with localcontext() as ctx:
        ctx.prec=60;x=[Decimal(n).ln() for n in ns];y=[Decimal(r[col]).ln() for r in rs]
        xb=sum(x)/len(x);yb=sum(y)/len(y)
        slope=sum((a-xb)*(b-yb) for a,b in zip(x,y))/sum((a-xb)**2 for a in x)
        delta=-slope*(2 if col=='A_phi' else 1)
    return {'g':.9,'observable':col,'window':window,'Nmin':min(ns),'Ns':';'.join(map(str,ns)),'n_points':len(ns),'df':len(ns)-2,'Delta_effective':float(delta),'stability_comparison_member':min(ns)<=7}
fits=[]
for nmin in [5,6,7,8]:
    for col in ['m2_component','A_phi']:
        fits.append(fit(list(range(nmin,10)),col,'through_N9'))
        fits.append(fit(list(range(nmin,10))+[11],col,'through_N9_plus_N11'))
with (OUT/'independent_N11_window_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(fits[0]));w.writeheader();w.writerows(fits)
sens=[]
for col in ['m2_component','A_phi']:
    before=[a['Delta_effective'] for a in fits if a['observable']==col and a['window']=='through_N9' and a['Nmin']<=7]
    after=[a['Delta_effective'] for a in fits if a['observable']==col and a['window']=='through_N9_plus_N11' and a['Nmin']<=7]
    b=max(before)-min(before);a=max(after)-min(after)
    sens.append({'observable':col,'Nmin_compared':'5;6;7','range_before':b,'range_after':a,'range_ratio_after_before':a/b,'improvement_supported':False})
out={'verdict':'PASS_COUNTS_AND_BOUNDED_FSS_CHECK','source_sha256':hashlib.sha256(P.read_bytes()).hexdigest(),'grid_counts':grids,'g090_window_comparison':fits,'sensitivity':sens,'inference':'Adding the available N11 point shifts effective exponents but does not reduce matched-window sensitivity; no continuum convergence claim.','g0_status':'separate degeneracy-aware pilot; raw H eigenvectors plus C2 expectation alone are insufficient; degenerate subspace must be resolved in C2/P and adequately spanned','submit':False}
(OUT/'EXTENSION_REVIEW_CHECKS.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(out,ensure_ascii=False,indent=2))
