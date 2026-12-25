"""Postprocess archived energies only. Units J=2. No solver or cluster calls."""
from pathlib import Path
import csv, json, math
D=Path(__file__).resolve().parent
repo=D.parents[1]
ed=repo.parent/'fuzzy sphere计算事务'
grid=ed/'stfig5_results_20261026'
audit=ed/'DQCP_audit_Nle12_20261101/data'
paper=repo.parent/'DQCP_vstmixing/fuzzy_methods_revision_20261027/revision_data'
def read(p):
    with p.open(encoding='utf-8-sig') as f: return list(csv.DictReader(f))
def save(p,rs):
    with (D/p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rs for k in r)))
        w.writeheader()
        w.writerows(rs)
ns=range(5,13)
def index(x):return int(x['N']),float(x['g'])
scans={}
for x in read(grid/'stfig5_wide.csv'):
    n,g=index(x)
    z=dict(N=n,g=g,E0=float(x['E_E0']),EJ=float(x['E_J']))
    for k in ['phi','T','S','stress','curlJ','dphi','ddphi']:
        if x['E_'+k]:
            v=2*(float(x['E_'+k])-z['E0'])/(z['EJ']-z['E0'])
            assert abs(v-float(x['Delta_'+k]))<1e-9
            z['t' if k=='T' else k]=v
    assert (n,g) not in scans
    scans[n,g]=z
assert len(scans)==160
for x in read(paper/'fixed_coupling_diagnostics_full.csv'):
    z=scans[index(x)]
    a=[float(y) for y in x['E_operands'].split(';')]
    v=2*(a[0]-(a[1] if len(a)>1 else z['E0']))/(z['EJ']-z['E0'])
    assert abs(v-float(x['value']))<1e-9
    k=dict(a='stress',b='dphi_gap',c='ddphi_gap',d='curlJ',e='dJ',f='dt_gap')[x['panel']]
    if k in z: assert abs(v-z[k])<1e-9
    z[k]=v
for n in ns:
    for x in read(audit/f'N{n:02}/unified/gscan_fig3.csv'):
        if index(x) not in scans: continue
        z=scans[index(x)]
        assert abs(z['E0']-float(x['E0']))<1e-8
        z['m2']=float(x['m2_SO5sum'])
        z['sqrtN_m2']=math.sqrt(n)*z['m2']
        z['Aphi']=float(x['A_phi'])
        z['m2_over_A2']=float(x['m2_component'])/z['Aphi']**2
save('fixed.csv',list(scans.values()))
for k in ['phi','t','S','stress','sqrtN_m2','m2_over_A2','curlJ','dJ']:
    bins=[]
    for g in sorted(set(g for n,g in scans)):
        if not all(k in scans[n,g] for n in ns): continue
        vals=[scans[n,g][k] for n in ns]
        ds=[b-a for a,b in zip(vals,vals[1:])]
        bins.append((g,sum(d<0 for d in ds),round(ds[-1],6)))
    print(k,bins)
raw=read(ed/'Tcc_manuscript_validation_20261106/blind_base_v051_N5_N12/run/raw_levels_classified.csv')
tuned=[]
for x in read(repo/'analysis/n12a_3888_20261023/out/per_N_scalars.csv'):
    n,g=index(x)
    z=dict(N=n,g=g,phi=float(x['Delta_phi']),t=float(x['Delta_T']),S=float(x['Delta_S']),stress=float(x['Delta_stress']))
    for key,tag,L in [('J1','10|L1|P+1|b1',1),('J2','10|L1|P+1|b1',2),('T2','1|L2|P+1|b1',2),('T3','1|L2|P+1|b1',3)]:
        r,=[r for r in raw if int(r['N'])==n and r['parent_blind_name']==tag and r['parent_level']=='1.0' and int(r['L'])==L]
        assert r['cls']=='descendant' and r['guarded']=='True'
        z[key]=float(r['Delta'])
        z[key+'_weight']=float(r['parent_weight'])
        assert abs(z[key]-float(x['alpha'])*(float(r['energy'])-float(x['E0'])))<1e-8
    z['j_from_J']=((z['J1']-3)-5*(z['J2']-3))/2
    z['j_from_T']=((z['T2']-z['stress']-1)-7*(z['T3']-z['stress']-1))/3
    z['null_difference']=z['j_from_T']-z['j_from_J']
    print(n,*[round(z[k],6) for k in ('j_from_J','j_from_T','null_difference')])
    tuned.append(z)
save('matched.csv',tuned)
responses=[]
pts=read(repo/'results/local/dqcp_dmrg_20261223/n10cal/audit-0622140/low/ed_scans.csv')
for n in (6,8,10):
    rows=sorted((r for r in pts if int(r['N'])==n),key=lambda x:float(x['g']))
    def slope(k): return (float(rows[-1][k])-float(rows[0][k]))/(float(rows[-1]['g'])-float(rows[0]['g']))
    responses.append(dict(N=n,method='ED secant',g0=rows[0]['g'],g1=rows[-1]['g'],dS=slope('Delta_S'),dT=slope('R')))
p12=repo.parent/'dqcp_dmrg_staging/worktrees/cal1416-1224/v0.4.0/results_cluster/calibration_n12/dmrg/reports/wider.json'
pts14=repo/'results/local/cal14_16_20261224/figure'
for n,tag in [(12,'wider'),(14,'A'),(14,'B')]:
    if n==12:
        data=json.loads(p12.read_text())['point']
        g=data['g']
        e,d=[[data[key][s] for s in ('vacuum','S','current','stress')] for key in ('energy','slope')]
    else:
        names=['a1','ja','ta'] if tag=='A' else ['b2','jb','tb']
        files=[json.loads((pts14/'raw'/f'{name}.json').read_text()) for name in names]
        gs={f['identity']['g'] for f in files}
        g,=gs
        pair,j,t=[f['rows'][-1] for f in files]
        assert all(r['labels'] and r['stable'] for r in [pair,j,t])
        e=pair['energy']+[j['E'],t['E']]
        d=pair['slope']+[j['slope'],t['slope']]
    def y(i):return 2*(e[i]-e[0])/(e[2]-e[0])
    def dy(i):return (2*(d[i]-d[0])-y(i)*(d[2]-d[0]))/(e[2]-e[0])
    responses.append(dict(N=n,method='DMRG HF '+tag,g0=g,g1=g,dS=dy(1),dT=dy(3),S=y(1),stress=y(3)))
for r in responses:
    r['abs_ratio']=abs(r['dS']/r['dT'])
    print(r)
save('responses.csv',responses)
# Sensitivity of a direct order-parameter crossing to exponent/size convention.
# Only a diagnostic. Interpolation between adjacent sampled couplings is marked.
cross=[]
for a,b in [(6,8),(8,10),(10,12),(11,12)]:
    for shift in [0,1]:
        for p in [0.50,0.53,0.58]:
            points=[]
            for g in sorted({g for _,g in scans}):
                if not all('m2' in scans[n,g] for n in [a,b]): continue
                points.append((g,scans[b,g]['m2']*(b-shift)**p-scans[a,g]['m2']*(a-shift)**p))
            signs=[(g,h,g-v*(h-g)/(w-v)) for (g,v),(h,w) in zip(points,points[1:]) if w*v<0]
            if not signs: signs=[(None,None,None)]
            for lo,hi,lin in signs:cross.append(dict(N1=a,N2=b,shift=shift,p=p,g_left=lo,g_right=hi,g_linear_interpolation=lin))
save('m2_checks.csv',cross)
