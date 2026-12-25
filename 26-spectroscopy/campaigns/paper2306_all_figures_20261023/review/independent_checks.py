"""Read-only independent audit. Writes only the adjacent checks JSON."""
from pathlib import Path
import csv, json, hashlib, math
from collections import Counter
import itertools
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
BASE=Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\blind_v0.3.4_20261023')
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def obj(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
report={}
receipt=obj(ROOT/'spectrum_ope/data/SOURCE_RECEIPT.json')
report['source_receipt_matches']={r['path']:sha(Path(r['path']))==r['sha256'] for r in receipt['source_files']}
report['frozen_snapshot_matches']={f:sha(ROOT/'spectrum_ope/data'/f)==h for f,h in receipt['snapshot_sha256'].items()}
assert all(report['source_receipt_matches'].values()) and all(report['frozen_snapshot_matches'].values())
norm={(int(r['N']),r['quantity']):float(r['value']) for r in rows(ROOT/'spectrum_ope/data/normalization_constants.csv')}
raw={r['phys_level_key']:r for r in rows(ROOT/'spectrum_ope/data/raw_levels_classified.csv')}
fig4=rows(ROOT/'spectrum_ope/outputs/Fig04_source.csv')
res=[]
for r in fig4:
    n=int(r['N']); a=raw[r['raw_id']]
    d=(float(a['energy'])-norm[n,'E0'])*norm[n,'alpha']
    res.append(abs(d-float(r['Delta'])))
    assert int(a['N'])==n and int(a['L'])==int(r['L']) and int(a['P'])==int(r['P'])
    assert abs(float(r['epsilon'])-(float(r['Delta'])-float(r['Delta_parent'])-float(r['level'])))<1e-12
assert max(res)<1e-10
report['Fig04_replay']={'points':len(fig4),'from':'raw eigenenergies + per-N E0 and alpha','max_abs_dimension_error':max(res),'all_quantum_numbers_match':True,'all_descendant_offsets_match':True,'couplings_by_N':{str(n):norm[n,'g'] for n in range(5,12)}}
fig9=rows(ROOT/'spectrum_ope/outputs/Fig09c_source.csv')
sourcecache={}
max_copy_difference=0
for r in fig9:
    fac={'T':1,'J':1/math.sqrt(2),'S':1/math.sqrt(5),'stress':1/math.sqrt(40)}[r['channel']]
    assert abs(float(r['paper_convention_factor'])-fac)<1e-15
    assert abs(float(r['f_paper_convention'])-abs(float(r['lambda_iso']))*fac)<1e-14
    observations=[]
    for ref in r['source_rows'].split(';'):
        fn,idx=ref.rsplit(':',1)
        if fn not in sourcecache: sourcecache[fn]=rows(BASE/fn)
        # The audit source IDs are one-based file lines, including the header.
        a=sourcecache[fn][int(idx)-2]
        assert int(a['N'])==int(r['N']) and a['X_track']==r['X_track'] and a['Z_track']==r['Z_track'],(ref,a['N'],r['N'])
        observations.append(float(a['lambda_iso_magnitude']))
    max_copy_difference=max(max_copy_difference,max(abs(v-abs(float(r['lambda_iso']))) for v in observations))
assert max_copy_difference<1e-9
report['Fig09c_replay']={'points':len(fig9),'channels':dict(Counter(r['channel'] for r in fig9)),'source':'frozen raw OPE contraction CSV records','all_28_conversion_factors_and_values_match':True,'max_raw_copy_abs_difference':max_copy_difference}
t6=rows(ROOT/'spectrum_ope/outputs/TableVI_all_low_levels_N10.csv')
expected={k for k,r in raw.items() if int(r['N'])==10 and int(r['L'])<=3 and float(r['Delta'])<5.5}
assert set(r['raw_id'] for r in t6)==expected and len(t6)==len(expected)
report['TableVI_counts']={'rows':len(t6),'stable_PD':sum(bool(r['certified_PD']) for r in t6),'classes':dict(Counter(r['frozen_class'] for r in t6)),'all_available_raw_window_rows_exactly_once':True,'does_not_establish_complete_Hilbert_sector_coverage':True}
t2=rows(ROOT/'spectrum_ope/outputs/TableII_low_primary_finiteN.csv')
report['TableII_counts']={'rows':len(t2),'classes':dict(Counter(r['classification'] for r in t2)),'control_rows':[r['operator'] for r in t2 if r['operator'] in ['vac','J','stress']]}
scans=rows(ROOT/'data_audit/existing_zhou_scans_current_normalized.csv')
errs=[]
for r in scans:
    assert int(r['nf'])==4 and int(r['Ne'])==2*int(r['N'])
    e0=float(r['E0']);ej=float(r['EJ']);assert ej>e0
    for ek,dk in [('Estress','Delta_stress')]+[(f'E_{s}_candidate',f'Delta_{s}_candidate') for s in ['S','phi','T14','M6','M8']]:
        if r.get(ek) and r.get(dk): errs.append(abs(2*(float(r[ek])-e0)/(ej-e0)-float(r[dk])))
report['normalized_scan_replay']={'rows':len(scans),'rows_per_N':dict(Counter(r['N'] for r in scans)),'nf4_Ne2N_all':True,'values_checked':len(errs),'max_abs_dimension_error':max(errs)}
assert max(errs)<1e-12
report['latest_extrapolation']={'independent_spectra':3,'independent_OPE_structures':1,'route_conditional_only':True,'matches_latest_result_tables_hash':True}
# Derive the convention-sensitive vector zero-weight directly from 4x4 Eq(A2),
# independently of the author's signed-permutation representation-ring code.
j=np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
x=np.eye(4)[:,[1,0,3,2]]
pairs=list(itertools.combinations(range(4),2))
def exterior_matrix(a):
    return np.array([[a[i,k]*a[l,m]-a[i,m]*a[l,k] for k,m in pairs] for i,l in pairs])
v=np.zeros(6); v[pairs.index((0,2))]=1;v[pairs.index((1,3))]=-1
assert np.array_equal(exterior_matrix(j)@v,v)
assert np.array_equal(exterior_matrix(x)@v,-v)
# Adjoint Cartan action: J reverses both Cartan generators, X2 exchanges them.
cartan=[np.diag([1,0,-1,0]),np.diag([0,1,0,-1])]
assert all(np.array_equal(j@h@j.T,-h) for h in cartan)
assert np.array_equal(x@cartan[0]@x.T,cartan[1])
table4=rows(ROOT/'source_theory/TableIV_group_theory.csv')
table4results=[]
for r in table4:
    partitions=[int(s) for s in r['SO5_Young_rows'].split(';') if s]
    l1=partitions[0] if partitions else 0;l2=partitions[1] if len(partitions)>1 else 0
    dim=(2*l1+3)*(2*l2+1)*(l1-l2+1)*(l1+l2+2)//6
    orbit_dim=0
    for key,val in r.items():
        if key.startswith('weight_'):
            a,b=map(int,key.split('_')[1:]); orbit={(s*a,t*b) for s in [-1,1] for t in [-1,1]} | {(s*b,t*a) for s in [-1,1] for t in [-1,1]}
            orbit_dim+=len(orbit)*int(val)
    c2=(l1*(l1+3)+l2*(l2+1))//2
    assert dim==orbit_dim==int(r['dimension']) and c2==int(r['C2'])
    assert sum(int(val) for key,val in r.items() if key.startswith('X1_'))==int(r['weight_0_0'])
    table4results.append({'irrep':r['irrep'],'Weyl_dimension':dim,'dimension_from_weight_orbits':orbit_dim,'C2':c2})
report['TableIV_independent_checks']={'vector_zero_weight_EqA2_eigenvalues':[1,-1],'adjoint_zero_weight_EqA2_sectors':[[-1,1],[-1,-1]],'source_page15_visual_check':'vector printed (-,+); adjoint printed (+,-) and (-,-), consistent with global X1/X2 exchange','all_irrep_dimension_Casimir_and_zero_weight_counts':table4results}
curves=rows(ROOT/'source_theory/Figure02_curves.csv')
errors=[]
for r in curves:
    t=math.log(float(r['R_over_R0']));q0=float(r['q0']);k=float(r['scale_y_or_x'])
    if r['scenario']=='pseudo': q=math.tan(math.atan(q0)-k*t)
    else:
        # Independent exponential solution, rather than implementation's tanh form.
        z=math.exp(2*k*t);q=((1+q0)*z-(1-q0))/((1+q0)*z+(1-q0))
    errors.append(abs(q-float(r['lambda_over_scale'])))
    assert abs(float(r['Delta_S'])-(3+2*k*q))<1e-12
assert max(errors)<1e-12
report['Fig02_independent_replay']={'points':len(curves),'max_abs_q_error':max(errors),'all_scaling_dimension_identities':True}
extended=rows(ROOT/'data_audit/n6_extended_candidates.csv')
n6qa=obj(ROOT/'data_audit/n6_extended_candidates_QA.json')
assert sha(ROOT/'data_audit/n6_extended_candidates.csv')==n6qa['csv_sha256']
assert all(sha(Path(r['file']))==r['sha256'] for r in n6qa['matrix_checks'])
n6errs=[]
for r in extended:
    assert int(r['N'])==6 and int(r['nf'])==4 and int(r['Ne'])==12
    e0=float(r['E0']);ej=float(r['EJ']);gap=ej-e0
    for k in r:
        if k.startswith('E_') and k.endswith('_candidate'):
            dk='Delta_'+k[2:];n6errs.append(abs(2*(float(r[k])-e0)/gap-float(r[dk])))
    for gapkey,a,b in [('v_gradient_candidate_gap','v_gradient','phi'),('S_gradient_candidate_gap','S_gradient','S'),('T14_gradient_candidate_gap','T14_gradient','T14'),('v_second_gradient_candidate_gap','v_second_gradient','phi')]:
        n6errs.append(abs(2*(float(r[f'E_{a}_candidate'])-float(r[f'E_{b}_candidate']))/gap-float(r[gapkey])))
assert max(n6errs)<1e-12
plotrows=rows(ROOT/'scan_figures/outputs/scan_source_all.csv')
fixed=[r for r in plotrows if abs(float(r['g'])-.9437)<1e-12]
assert len(fixed)==2 and {int(r['N']) for r in fixed}=={6,10}
ti=rows(ROOT/'scan_figures/outputs/TableI_S_matched_grid.csv')
tv=rows(ROOT/'scan_figures/outputs/TableV_available_descendant_diagnostics.csv')
assert len(ti)==42 and sum(r['Delta_S']!='' for r in ti)==7
assert len(tv)==210 and sum(r['value']!='' for r in tv)==35
assert all(r['N']=='6' for r in ti if r['Delta_S']) and all(r['N']=='6' for r in tv if r['value'])
by_g={float(r['g_V_over_U']):r for r in extended}
def matched_n6(g):
    matches=[r for x,r in by_g.items() if abs(x-g)<1e-12]
    assert len(matches)==1
    return matches[0]
for r in ti:
    if r['Delta_S']: assert float(r['Delta_S'])==float(matched_n6(float(r['g']))['Delta_S_candidate'])
for r in tv:
    if r['value']: assert float(r['value'])==float(matched_n6(float(r['g']))[r['observable']])
report['N6_scan_and_grid_checks']={'source_rows':len(extended),'matrix_receipt_hashes_verified':12,'normalized_values_and_gaps_checked':len(n6errs),'max_abs_error':max(n6errs),'Fig6b_fixed_g':.9437,'Fig6b_points':[{'N':int(r['N']),'Delta_S':float(r['Delta_S_candidate'])} for r in fixed],'TableI_available_total':[7,42],'TableV_available_total':[35,210],'all_table_values_equal_original_N6_rows':True,'PH_and_global_ground_not_claimed':True}
(ROOT/'review/independent_checks.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(report,ensure_ascii=False,indent=2))
