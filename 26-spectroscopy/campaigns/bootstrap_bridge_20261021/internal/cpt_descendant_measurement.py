"""Read frozen local matrices; measure the S level-two scalar descendant.

Writes only adjacent independent audit JSON files. Requires NumPy, not pandas.
The signed scalar is P.P S = -sqrt(3) R10 R01 S for the exported CG convention.
No phase is selected by fitting or by proximity to r=1.
"""
from pathlib import Path
import csv, hashlib, json, math, sys, tomllib
import numpy as np

ROOT = Path(__file__).resolve().parent
BASE = Path(r'E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline')
SRC = BASE/'results/blind_v0.3.0_20261021'
KK = BASE/'inputs/kk_export_20261021/export'
OPE = BASE/'inputs/ope_export_20261021/export'
PHYS = BASE.parent/'Nle10_corrected_release_20261019/inputs/physics'
HASHES = {}

def read_bytes(p):
    data=p.read_bytes();HASHES[str(p)]=hashlib.sha256(data).hexdigest();return data
def read_json(p):return json.loads(read_bytes(p))
def read_csv(p):return list(csv.DictReader(read_bytes(p).decode('utf-8-sig').splitlines()))
def parts(p,nt,ns,np_):
    a=np.frombuffer(read_bytes(p),dtype='<f8');assert len(a)==nt*ns*np_
    return [a[i*nt*ns:(i+1)*nt*ns].reshape((nt,ns),order='F') for i in range(np_)]

prim=read_csv(SRC/'primaries_per_N.csv')
tracks=read_csv(SRC/'primary_tracks.csv')
families=read_csv(SRC/'family_spans.csv')
ledger=read_csv(SRC/'normalization_constants.csv')
leading=read_json(ROOT/'conversion_analysis.json')['leading']
record=[]
for n in range(5,11):
    meta=read_json(KK/f'N{n}/meta.json');om=read_json(OPE/f'N{n}/ope_meta.json')
    l={r['quantity']:float(r['value']) for r in ledger if int(r['N'])==n}
    b0=meta['blocks']['s0_s0_L0'];b1=meta['blocks']['s0_s0_L1']
    E0=np.array(b0['energy']);E1=np.array(b1['energy']);D0=l['alpha']*(E0-l['E0'])
    ps=next(r for r in prim if int(r['N'])==n and r['track_id']=='T0002')
    pv=next(r for r in prim if int(r['N'])==n and r['track_id']=='T0001')
    assert float(ps['dominant_weight'])>1-1e-12 and float(ps['sigma_Delta'])<1e-12
    assert ps['block']=='s0_s0'
    iS=int(ps['dominant_index'])-1;iV=int(pv['dominant_index'])-1
    S=np.eye(len(E0))[:,iS];vac=np.eye(len(E0))[:,iV]
    maps={};fullmaps={}
    for li,lf in [(0,1),(1,0)]:
        e=next(e for e in meta['edges'] if e['a']==e['b']==0 and (e['li'],e['lf'])==(li,lf))
        assert e['target_status']=='reused_run_window'
        nt,ns=e['nt'],e['ns'];arr=np.frombuffer(read_bytes(KK/f'N{n}'/e['bin']),dtype='<f8')
        assert len(arr)==2*nt*ns+4*ns
        A=arr[:nt*ns].reshape((nt,ns),order='F');B=arr[nt*ns:2*nt*ns].reshape((nt,ns),order='F')
        M=l['generator_c1']*A+l['generator_c2']*B
        sE=np.array(e['source_E']);tE=np.array(e['target_E'])
        assert np.max(abs(sE-(E0 if li==0 else E1)))<1e-12
        assert np.max(abs(tE-(E0 if lf==0 else E1)))<1e-12
        fullmaps[(li,lf)]=M
        maps[(li,lf)]=M*(tE[:,None]>sE[None,:]+float(e['energy_atol']))
    conjugacy=float(np.max(abs(fullmaps[(1,0)].T+math.sqrt(3)*fullmaps[(0,1)])))
    assert conjugacy<1e-9
    edge=next(e for e in om['edges'] if e['name']=='fullQ_s0_s0_singlet_r0')
    m1,m2=parts(OPE/f'N{n}'/edge['bin'],edge['nt'],edge['ns'],2)
    assert edge['nt']==len(E0)
    col=edge['identity']['source_labels'].index('kk_C2_0_m1')
    col=int(edge['scols'][col])-1
    Ov=l['beta_1']*m1[:,col]+l['beta_2']*m2[:,col]
    source_vac_sign=float(np.sign(vac@Ov/l['O_S_vacuum_expectation']))
    vac*=source_vac_sign
    assert abs(vac@Ov-l['O_S_vacuum_expectation'])<1e-8
    connected=Ov-l['O_S_vacuum_expectation']*vac
    # Choose S target phase from the frozen signed vacuum normalization. The
    # descendant inherits this phase; the ratio itself is independent of it.
    S*=np.sign(l['Z_S_raw']/(S@connected))
    vacS=float(S@connected);assert abs(vacS-l['Z_S_raw'])<1e-9
    q1=maps[(0,1)]@S;q2=maps[(1,0)]@q1
    norm2=float(np.linalg.norm(q2));chain=q2/norm2
    # CG(1,m;1,-m|0,0)=(-1)^(1-m)/sqrt(3), giving P.P=-sqrt(3)R10R01.
    box=-chain
    delta=float(D0[iS]);qfactor=math.sqrt(delta*(2*delta-1)/3)
    vac_chain=float(chain@connected);vac_box=float(box@connected)
    r=vac_box/(qfactor*vacS)
    r_chain=vac_chain/(qfactor*vacS)
    denom=(delta+2)**2-r*delta**2
    d=(r-1)/denom
    C=1-delta**2*(r-1)/(4*(delta+1))
    assert abs(C-1/(1+d*delta**2))<1e-12
    mean=float((box*box)@D0);sigma=float(np.sqrt((box*box)@((D0-mean)**2)))
    family=next(f for f in families if int(f['N'])==n and f['block']=='s0_s0' and f['C2']=='0' and f['parent_L']=='0' and f['L']=='0' and f['level']=='2' and abs(float(f['Delta_parent'])-delta)<1e-8)
    assert abs(mean-float(family['Delta_mean']))<1e-9
    # Existing family rank-one vector agrees in projector, energy and generation.
    values={k:float(v['source'][f'lambda_iso_N{n}'])*float(v['factor']) for k,v in leading.items()}
    corrected={k:dict(raw=v,corrected=v/C if leading[k]['route']=='S' else None,
                      correction_applied=leading[k]['route']=='S') for k,v in values.items()}
    record.append(dict(N=n,g=l['g'],Delta_S=delta,qfactor=qfactor,vac_S=vacS,
        vac_box=vac_box,vac_chain=vac_chain,r_signed_physical_P_squared=r,r_signed_raw_chain=r_chain,r_abs=abs(r),
        d_ratio_a_dt2S_over_aS_R2=d,C=C,C_inverse=1/C,
        q1_reduced_norm=float(np.linalg.norm(q1)),q1_CFT_norm=math.sqrt(2*delta),
        q2_reduced_chain_norm=norm2,q2_CFT_reduced_chain_norm=2*math.sqrt(delta*(2*delta-1)),
        P_squared_norm=math.sqrt(3)*norm2,P_squared_CFT_norm=math.sqrt(12*delta*(2*delta-1)),
        descendant_Delta_mean=mean,descendant_energy_sigma=sigma,descendant_gap_minus_2=mean-delta-2,
        descendant_max_raw_weight=float(np.max(box*box)),descendant_vac_overlap=float(box@vac),descendant_S_overlap=float(box@S),
        family_csv_rank=int(family['rank']),family_csv_rank_ambiguous=family['rank_ambiguous'],
        reduced_conjugacy_error=conjugacy,source_vac_sign=source_vac_sign,values=corrected))

out=dict(method='Direct finite-window calibrated raising-chain measurement; no SVD phase selection',
    theory_source='https://arxiv.org/html/2602.04958v1#S4.E9',
    sign_derivation='Exported reduced convention uses CG(Lm,1q|Lprime mprime); sum_q (-1)^q P_q P_-q = -sqrt(3) R10 R01. Verified reverse conjugacy M10.T=-sqrt(3)M01.',
    q2_norm_derivation='CFT norm squared of P^2|S> is 12 Delta(2 Delta-1), for normalized scalar primary in d=3.',
    correction_derivation='r=[1+d(Delta+2)^2]/[1+d Delta^2]; d=(r-1)/[(Delta+2)^2-r Delta^2]; C=1/[1+d Delta^2]. Equal external energy diagonal numerator has no time derivative term, so f=F/C.',
    caveats=['Conditional on the retained S and time-second-derivative contamination model; finite-N state and generator corrections remain.',
             'S is a pure energy eigenstate to numerical precision, but its generated level-two state is not an exact CFT descendant.',
             'The family mean deviation from Delta_S+2 is measured, not absorbed into the ideal-CFT formula.',
             'No correction is asserted for T-insertion vvt/ttt from the S measurement.',
             'd includes R^-2 and is not itself the bare ratio a_dt2S/aS.'],measurements=record)
out['input_sha256']=HASHES.copy()
(ROOT/'cpt_descendant_measurement.json').write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')

def select_track(tid):return next(t for t in tracks if t['track_id']==tid)
constraints=dict(N_definition=dict(orbitals_per_flavour='N=2s+1',monopole_s='(N-1)/2',total_single_particle_modes='4N',particle_number='2N',filling='half',production_radius_squared='N',fixed_magnetic_length_geometric_radius_squared='proportional to N-1; distinct finite-shift convention'),
    coupling_path=[dict(N=x['N'],g=x['g']) for x in record],
    coupling_condition='2(E_stress-E0)/(E_J-E0)=3; Delta_J=2 fixes energy unit; g_N is size-dependent, not fixed g',
    OS_conditions=['vacuum-to-stress rank2 matrix element =0','vacuum-to-S rank0 matrix element = Z_S_raw=-1','vacuum expectation subtracted; PH-even projection'],
    boxS_explicitly_annihilated=False,
    singlet_even_scalar_modes=[r for r in prim if r['C2']=='0' and r['L']=='0' and r['P']=='1'],
    relevant_scalar_tracks=[select_track(t) for t in ['T0001','T0002','T0003','T0004','T0041','T0042','T0043','T0085','T0086','T0087','T0088']],
    exponent_relations=dict(Hamiltonian_irrelevant_even_scalar='omega_N=(Delta_irrelevant-3)/2',insertion_next_primary='p_N=(Delta_next-Delta_inserted)/2',second_derivative='p_N=1',fourth_derivative='p_N=2'),
    limitations=['Finite-N dimensions do not fix continuum exponents exactly; do not freely fit exponents from six sizes.',
                 'T0004 and untracked higher singlets are outside the Delta<=6.25 curated window; do not connect them across N by rank alone.',
                 'A nonzero relevant S scaling field can remain along finite-size stress/current tuning; g_N drift alone does not identify its amplitude.',
                 'No file named curatedT1_N5..10 was found; quantities here are taken directly from frozen v0.3 primary data and its T1 source.'])
constraints['source_locations']={
    'model':str(BASE.parents[1]/'review/tcc_v0115_resume_20261012/code/Tcc_v0.0.1/src/model.jl'),
    'operator_definition':str(BASE.parent/'xy_ope_final_20261017/inputs/code/ZhouGenerator.jl'),
    'OS_calibration':str(BASE.parent/'xy_ope_final_20261017/inputs/code/ope3.jl'),
    'CG_implementation_crosscheck':str(BASE.parents[1]/'tile_segment_n11/vendor/FuzzifiED.jl/src/so3lver/core/seg_operator.jl'),
    'CG_note':'Implementation line133 uses source⊗operator→target CG; opening 3j documentation is stale. Actual exported conjugacy is independently tested in the measurement.'}
constraints['finite_N_effective_exponents']=[]
for n in range(5,11):
    ds={t:float(select_track(t)[f'Delta_N{n}']) for t in ['T0002','T0003','T0041','T0042','T0085','T0086']}
    constraints['finite_N_effective_exponents'].append(dict(N=n,
        H_Sprime=(ds['T0003']-3)/2,S_insertion_Sprime=(ds['T0003']-ds['T0002'])/2,
        vector_insertion_next=(ds['T0042']-ds['T0041'])/2,tensor_insertion_next=(ds['T0086']-ds['T0085'])/2))
constraints['fit_basis_recommendations']=[
    'First measure and display descendant contamination, applying F/C only as a conditional two-operator diagnostic; it does not remove finite-N state/Hamiltonian effects.',
    'R^-2=1/N follows the actual radius convention and a two-derivative insertion; use its coefficient as a fitted amplitude only when slow amplitude drift along g_N is defensible.',
    'If independent continuum dimensions are supplied, fix omega=(Delta_Sprime-3)/2 for Hamiltonian corrections, and p=(Delta_next-Delta_inserted)/2 for operator contamination, with dimension uncertainty profiled.',
    'Six sizes cannot independently identify several close exponents, amplitudes, and detuning. Use one or two theoretically identified corrections per conditional model, not free powers.',
    'A rational denominator 1+d_N Delta_S^2 is physically motivated by the normalization response; measured d_N is preferable to guessing a constant/N.',
    'S changes sign from N7 to N8 in both original and descendant-corrected SSS. Positive multiplicative normalization correction cannot explain this crossing alone.',
    'Switching N to N-1 changes subleading analytic coefficients, not the leading exponent. Treat it as a declared length convention sensitivity.']
(ROOT/'cpt_data_constraints.json').write_text(json.dumps(constraints,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    for r in record:print({k:r[k] for k in ['N','r_signed_physical_P_squared','r_signed_raw_chain','d_ratio_a_dt2S_over_aS_R2','C','descendant_gap_minus_2']},r['values']['sss'])
