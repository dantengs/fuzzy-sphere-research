"""Post-hoc diagnostics. Fit inputs are aggregate totals from slopes.py and not new draws."""
import csv,hashlib,json,math
from pathlib import Path
import numpy as np

out=Path(__file__).resolve().parent
archive=out.parent
raw=Path("E:/CodeXFiles/fuzzy sphere计算事务")
unified=raw/"DQCP_audit_Nle12_20261101/data/N12/unified"
tv=raw/"stfig5_results_20261026/TableV/results_raw"
source={}
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_bytes())
def rows(p):
    source[str(p)]=sha(p)
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))
def write_csv(p,data):
    with (out/p).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def one(p,g):
    rec,=[x for x in rows(p) if float(x["g"])==g and int(x["N"])==12 and x["status"]=="ok"]
    return rec

data=[json.loads(x) for x in (out/'slopes.jsonl').read_text(encoding='utf-8-sig').splitlines()]
assert len(data)==3
names=data[0]["names"]
ed=read(archive/"ed.json")["values"]["12"]
base=np.array([ed[k] for k in names])
gs=float(rows(unified/"calibration.csv")[0]["g"])
levels=rows(unified/"levels_dedup.csv")
def lowest(L,c,par):
    return min(float(r['energy']) for r in levels if abs(float(r['g'])-gs)<1e-12 and (int(r['L']),int(r['C2']),int(r['P']))==(L,c,par))
e0=lowest(0,0,1)
ref_legs=[(0,2,-1),(2,3,1),(0,5,1),(1,5,1),(1,3,1),(1,2,-1),(2,2,-1)]
gs_vals=np.array([lowest(*key)-e0 for key in ref_legs]+[e0,float(one(raw/'fig3_m2_submit_20261023/results_wide/N12/results.csv',gs)['m2_component'])])
right=(gs_vals-base)/(gs-1)
spec={r['operator']:float(r['E']) for r in rows(unified/"gscan_stfig5.csv") if float(r['g'])==.9}
def tv_gap(p,key):
    r=one(tv/p,.9)
    return float(r['E_'+key])-float(r['E_E0'])
lower=[spec['phi']-spec['E0'],tv_gap("N12_B2/results_5660.csv","dJ"),spec['T']-spec['E0'],tv_gap("N12_L1/results_5663.csv","dT")]
left=(base[:4]-lower)/.1
assert np.max(abs(right[:4]/left-1))<.01
fig3=one(raw/'fig3_m2_submit_20261023/results_wide/N12/results.csv',1)
residue=1-float(fig3['A_phi'])**2/float(fig3['m2_component'])
def bound(a,b):
    t=np.arange(a,b+1)*.04
    z=t-t.mean()
    return (residue/(1-residue))/math.e * float(z@np.log(t)/(z@z))

def gls(tag,k,idx,gradient):
    cov=np.array(tag[k]['cov'])[np.ix_(idx,idx)]
    diff=(np.array(tag[k]['mean'])-base[:len(tag[k]['mean'])])[idx]
    h=gradient[idx]
    invh=np.linalg.solve(cov,h)
    dg=float(diff@invh/(h@invh))
    residual=diff-h*dg
    return dict(dg=dg,dg_se=float(1/np.sqrt(h@invh)),fixed_chi2=float(diff@np.linalg.solve(cov,diff)),
                residual_chi2=float(residual@np.linalg.solve(cov,residual)),residual_dof=len(idx)-1)

summary=dict(order=names,g=1.,reference=ed,auxiliary_g=gs,auxiliary_values=gs_vals.tolist(),
             forward_slope=right.tolist(),backward_slope_first4=left.tolist(),sources=source,
             phi_other_equal_time_weight=residue,phi_upper_bound_old=bound(7,18),phi_upper_bound_late=bound(15,25),
             samples={},sha256_slopes=sha(out/'slopes.jsonl'))
prior={x["arm"]:x for x in map(json.loads,(archive/'source/stage_audit.jsonl').read_text(encoding='utf-8-sig').splitlines()) if x['N']==12}
records=[]
for d in data:
    arm=d['arm']
    mp=archive/f"source/stage1_N12_g1.0_{arm}.json"
    assert d['manifest_sha256']==sha(mp)==prior[arm]['manifest_sha256']
    assert d['names']==names
    assert read(mp)['planned_chain_ids']==list(range(d['n']))
    fit=summary['samples'][arm]={}
    for k in ['old','late','earlier_half','later_half']:
        fit[k+'_4']=gls(d,k,np.arange(4),right)
    fit['old_4_left']=gls(d,'old',np.arange(4),left)
    fit['old_4_and_energy']=gls(d,'old',np.array([0,1,2,3,7]),right)
    fit['old_all_7']=gls(d,'old',np.arange(7),right)
    fit['old_7_energy_m2']=gls(d,'old',np.arange(9),right)
    for k in ('old','half_shift','late','window_shift'):
        val=np.array(d[k]['mean'])[:4]
        cov=np.asarray(d[k]['cov'])[:4,:4]
        if k in ['old','late']:val=val-base[:4]
        fit['joint_'+k+'_chi2_dof4']=float(val@np.linalg.solve(cov,val))
    for i,key in enumerate(names):
        assert np.allclose([d['old'][k][i] for k in ['mean','se']],prior[arm]['estimates'][key],atol=1e-10,rtol=0)
        if i>=7:continue
        assert np.allclose([d['late'][k][i] for k in ['mean','se']],prior[arm]['late'][key]['estimate'],atol=1e-10,rtol=0)
        r=dict(arm=arm,chains=d['n'],name=key,ED=base[i])
        for k in ['old','earlier_half','later_half','half_shift','late','window_shift','block_shift']:
            v,se=d[k]['mean'][i],d[k]['se'][i]
            r.update({k:v,k+'_se':se,k+'_z':(v-(0 if k.endswith('shift') else base[i]))/se,
                      k+'_max_chain_variance_share':d[k]['largest_chain_share'][i]})
        r.update(ED_g_slope=right[i],apparent_dg=(r['old']-r['ED'])/right[i],apparent_dg_se=r['old_se']/right[i])
        records.append(r)
    print(arm,fit['old_4'],fit['old_4_left'],fit['joint_half_shift_chi2_dof4'])
write_csv('paired_windows.csv',records)
(out/'sensitivity.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
print('Other phi weight and upper bounds',residue,bound(7,18),bound(15,25))
print('ED directional sensitivities',right[:4],left)
print('all archived values checked, 3 groups',sum(d['n'] for d in data))

