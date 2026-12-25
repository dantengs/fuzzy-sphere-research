"""Expose N6 C2/rank candidates by local processing of existing affine exports.

No Hamiltonian reconstruction, remote computation, adaptive g scan, fit, PH
operator construction, or off-reference primary/descendant identification.
"""
import os
for _key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[_key]='1'
import csv, hashlib, json, pathlib, time, tomllib
import numpy as np
from scipy.linalg import eigh

BASE=pathlib.Path(__file__).resolve().parent
SOURCE=BASE.parents[1]/'N6_wide_tuning_20261023'
EXPORT=SOURCE/'export'
ORIGINAL=SOURCE/'results'/'N6_wide_coupling_scan.csv'
RAW=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\blind_v0.3.4_20261023\raw_levels_classified.csv')
C2_TOL=1e-7
LEAK_TOL=1e-7
REGRESSION_TOL=1e-9
GREF=.8614354464649371
start=time.perf_counter()
meta_path=EXPORT/'meta.toml'
meta=tomllib.loads(meta_path.read_text(encoding='utf-8'))
identity_path=SOURCE/'input_identity.json'
identity=json.loads(identity_path.read_text(encoding='utf-8'))
assert meta['status']=='validated_dense_export' and meta['N']==6
assert meta['source_src_tree_sha256_canonical']==identity['src_tree_sha256_canonical']
assert meta['export_script_sha256']==identity['export_script_sha256']

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
qa={'schema':'n6-existing-affine-candidates-qa-v1','source_export':str(EXPORT),
    'meta_sha256':sha(meta_path),'input_identity_sha256':sha(identity_path),
    'production_commit':meta['expected_production_commit'],
    'source_tree_sha256':meta['source_src_tree_sha256_canonical'],
    'normalization':'Delta=2*(E-E0)/(EJ-E0); Delta_J=2; N=6,nf=4,Ne=12; g=V/U',
    'matrix_checks':[],'sector_checks':{},'C2_tolerance':C2_TOL,
    'maximum_absolute_selected_eigenpair_residual':0.0,
    'scope':'lowest ranks in complete specified C2/rotation-spin spaces; no global ground or PH parity certification; no primary/descendant proof away from reference',
    'missing':['J_L2_gap: L2,C2=3 target space not present in exported blocks'],
    'new_remote_compute':False,'new_adaptive_scan_or_fit':False}
full={}
for block,bm in meta['blocks'].items():
    full[block]={}
    for kind in ['A','B','C2']:
        entry=bm[kind]; p=EXPORT/entry['file']; blob=p.read_bytes()
        assert len(blob)==entry['bytes']
        actual=hashlib.sha256(blob).hexdigest()
        assert actual==entry['sha256'],p
        m=np.frombuffer(blob,dtype='<f8').reshape((entry['rows'],entry['columns']),order='F').copy()
        sym=float(np.linalg.norm(m-m.T))
        assert sym<1e-10*max(1.,np.linalg.norm(m))
        full[block][kind]=(m+m.T)/2
        qa['matrix_checks'].append(dict(file=str(p),sha256=actual,matched=True,
            full_dimension=entry['rows'],absolute_symmetry_frobenius_error=sym))
assert len(qa['matrix_checks'])==12

spec={'ground':[0,2,5,9,14], 'scalar_L1':[0,2,5], 'stress':[0,2], 'current':[3]}
sectors={}
for block,cs in spec.items():
    mats=full[block]; w,u=eigh(mats['C2'],check_finite=False)
    for c in cs:
        q=u[:,abs(w-c)<C2_TOL]
        assert q.shape[1]>0,(block,c)
        a=q.T@mats['A']@q; b=q.T@mats['B']@q
        a=(a+a.T)/2; b=(b+b.T)/2
        leakA=float(np.linalg.norm(mats['A']@q-q@a))
        leakB=float(np.linalg.norm(mats['B']@q-q@b))
        leakC=float(np.linalg.norm(mats['C2']@q-c*q))
        assert max(leakA,leakB,leakC)<LEAK_TOL,(block,c)
        qa['sector_checks'][f'{block}:C2={c}']=dict(dimension=len(a),
            C2_frobenius_residual=leakC,leak_A_frobenius=leakA,
            leak_B_frobenius=leakB,leak_bound_over_g0_10=leakA+10*leakB)
        sectors[block,c]=(a,b)

old=list(csv.DictReader(ORIGINAL.open(encoding='utf-8-sig')))
gs=sorted(set([float(r['g_V_over_U']) for r in old]+[.9437]))
assert len(old)==283 and len(gs)==284

def evaluate(g):
    es={}
    for key,(a,b) in sectors.items():
        h=a-g*b
        count=2 if key in [('ground',0),('current',3)] else 1
        e,v=eigh(h,subset_by_index=[0,count-1],check_finite=False)
        res=float(np.linalg.norm(h@v-v*e,ord='fro'))
        qa['maximum_absolute_selected_eigenpair_residual']=max(qa['maximum_absolute_selected_eigenpair_residual'],res)
        assert res<1e-8
        es[key]=e
    e0=float(es['ground',0][0]); ej=float(es['current',3][0]); et=float(es['stress',0][0])
    d=ej-e0
    assert d>1e-8
    r=dict(N=6,nf=4,Ne=12,g_V_over_U=g,E0=e0,EJ=ej,Estress=et,current_gap=d,
        Delta_stress=2*(et-e0)/d)
    labels={'phi':('ground',2,0),'S':('ground',0,1),'T14':('ground',5,0),
            'M6':('ground',9,0),'M8':('ground',14,0),
            'v_gradient':('scalar_L1',2,0),'S_gradient':('scalar_L1',0,0),
            'T14_gradient':('scalar_L1',5,0),'v_second_gradient':('stress',2,0),
            'curl_J':('current',3,1)}
    energies={}
    for label,(block,c,index) in labels.items():
        energy=float(es[block,c][index]); energies[label]=energy
        r[f'E_{label}_candidate']=energy
        r[f'Delta_{label}_candidate']=2*(energy-e0)/d
    r['v_gradient_candidate_gap']=2*(energies['v_gradient']-energies['phi'])/d
    r['S_gradient_candidate_gap']=2*(energies['S_gradient']-energies['S'])/d
    r['T14_gradient_candidate_gap']=2*(energies['T14_gradient']-energies['T14'])/d
    r['v_second_gradient_candidate_gap']=2*(energies['v_second_gradient']-energies['phi'])/d
    r['J_L2_candidate_gap']=''
    r['global_ground_verified']=False
    r['PH_parity_verified']=False
    r['candidate_identity_scope']='lowest specified C2 and L; curl_J is C2=3,L1 energy rank 2; PH/primary/descendant identities not certified away from reference'
    r['production_commit']=meta['expected_production_commit']
    return r

rows=[evaluate(g) for g in gs]
lookup={r['g_V_over_U']:r for r in rows}
regmap={'E0':'E0','E_J':'EJ','E_stress':'Estress','current_gap':'current_gap',
    'Delta_v_candidate':'Delta_phi_candidate','Delta_S_candidate':'Delta_S_candidate',
    'Delta_T14_candidate':'Delta_T14_candidate','v_gradient_candidate_gap':'v_gradient_candidate_gap',
    'S_gradient_candidate_gap':'S_gradient_candidate_gap',
    'T14_gradient_candidate_gap':'T14_gradient_candidate_gap'}
reg={}
for oldkey,newkey in regmap.items():
    errors=[abs(float(r[oldkey])-lookup[float(r['g_V_over_U'])][newkey]) for r in old]
    mx=max(errors); assert mx<=REGRESSION_TOL,(oldkey,mx)
    reg[newkey]={'compared_points':len(errors),'maximum_absolute_difference':mx,'pass':True}
errors=[abs(float(r['F_stress_Delta_minus_3'])+3-lookup[float(r['g_V_over_U'])]['Delta_stress']) for r in old]
assert max(errors)<=REGRESSION_TOL
reg['Delta_stress']={'compared_points':len(errors),'maximum_absolute_difference':max(errors),'pass':True}
qa['original_csv_regression']=dict(source=str(ORIGINAL),sha256=sha(ORIGINAL),
    exact_g_matches=len(old),g_match_tolerance=0.0,acceptance_tolerance=REGRESSION_TOL,columns=reg)

ref=lookup.get(GREF) or evaluate(GREF)
raw=list(csv.DictReader(RAW.open(encoding='utf-8-sig')))
reference=[]
for name,c,L,P in [('M6',9,0,-1),('M8',14,0,1),('v_second_gradient',2,2,-1),('curl_J',3,1,-1)]:
    matches=[r for r in raw if int(r['N'])==6 and abs(float(r['C2'])-c)<C2_TOL and int(r['L'])==L and int(r['P'])==P]
    assert matches,(name,c,L,P)
    nearest=min(matches,key=lambda r:float(r['energy']))
    energy_error=abs(ref[f'E_{name}_candidate']-float(nearest['energy']))
    delta_error=abs(ref[f'Delta_{name}_candidate']-float(nearest['Delta']))
    assert max(energy_error,delta_error)<1e-8,(name,energy_error,delta_error)
    reference.append(dict(candidate=name,C2=c,L=L,P=P,raw_phys_level_key=nearest['phys_level_key'],
        raw_energy=float(nearest['energy']),raw_Delta=float(nearest['Delta']),
        absolute_energy_error=energy_error,absolute_Delta_error=delta_error,pass_reference_only=True))
qa['frozen_reference_regression']=dict(g=GREF,raw_path=str(RAW),raw_sha256=sha(RAW),
    comparisons=reference,scope='only numerical agreement at this one production g; does not certify rank identity or parity at any other g')
out=BASE/'n6_extended_candidates.csv'
with out.open('w',newline='',encoding='utf-8-sig') as f:
    writer=csv.DictWriter(f,list(rows[0])); writer.writeheader(); writer.writerows(rows)
qa.update(verdict='PASS_NUMERICAL_EXTRACTION_WITH_IDENTITY_SCOPE_LIMITS',rows=len(rows),
    g_min=min(gs),g_max=max(gs),additional_g=[.9437],
    csv_path=str(out),csv_sha256=sha(out),script_sha256=sha(pathlib.Path(__file__)),
    elapsed_seconds=time.perf_counter()-start)
(BASE/'n6_extended_candidates_QA.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(verdict=qa['verdict'],rows=len(rows),
    maximum_regression_error=max(v['maximum_absolute_difference'] for v in reg.values()),
    elapsed_seconds=qa['elapsed_seconds'],columns=list(rows[0])),indent=2))
