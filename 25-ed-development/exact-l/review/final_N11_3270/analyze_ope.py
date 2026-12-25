"""Independent read-only replay of saved N11 small matrices; no production imports."""
import csv, hashlib, json, math
from collections import defaultdict
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'n11_cpu_opt_20261010/receipts/final_3270'
AUD=SRC/'audit/full_results-3270'
OUT=SRC/'results/full_N11-3270'
HERE=Path(__file__).resolve().parent
def rows(p):
    with p.open(newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
errors=defaultdict(float)
def check(name,x,y,tol=1e-7):
    x,y=np.asarray(x),np.asarray(y)
    assert x.shape==y.shape,(name,x.shape,y.shape)
    assert np.isfinite(x).all() and np.isfinite(y).all(),name
    delta=float(np.max(abs(x-y),initial=0));errors[name]=max(errors[name],delta)
    assert delta<=tol,(name,delta,tol)

manifest=json.loads((AUD/'audit.json').read_text())
for name,h in manifest['output_sha256'].items():assert sha(AUD/name)==h,name
original=rows(AUD/'original_states.csv');states={(x['pair'],int(x['L']),int(x['index'])):x for x in original}
blocks=defaultdict(list)
for x in original:blocks[x['pair'],int(x['L'])].append(x)
for k,v in blocks.items():
    v.sort(key=lambda x:int(x['index']))
    assert [int(x['index']) for x in v]==list(range(1,len(v)+1))
assert len(original)==739
matrices={};entry_count=0
for p in (SRC/'results/edges').glob('*.csv'):
    assert p.with_suffix('.csv.sha256').read_text().strip().split()[0]==sha(p)
    rr=rows(p);r0=rr[0];pair=r0['source_pair'];rank,li,lf=[int(r0[x]) for x in ['rank','source_L','target_L']]
    M=np.full((len(blocks[pair,lf]),len(blocks[pair,li])),np.nan)
    for r in rr:
        i,j=int(r['source_index']),int(r['target_index'])
        assert not np.isfinite(M[j-1,i-1]);M[j-1,i-1]=float(r['reduced_matrix_element'])
        for side,l,n in [('source',li,i),('target',lf,j)]:
            s=states[pair,l,n];assert r[side+'_payload_sha256']==s['eig_sha']
            check('atlas_original_energy',float(r[side+'_energy']),float(s['energy']),1e-12)
            check('atlas_original_C2',float(r[side+'_C2']),float(s['C2']),1e-12)
    assert np.isfinite(M).all();matrices[pair,rank,li,lf]=M;entry_count+=M.size
assert len(matrices)==84 and entry_count==141114

modes={x['projection_id']:x for x in rows(AUD/'projected_states.csv')};Q={p:np.zeros(len(blocks[x['pair'],int(x['L'])]),complex) for p,x in modes.items()};seen=set()
for c in rows(AUD/'projection_coefficients.csv'):
    p=c['projection_id'];s=modes[p];i=int(c['source_index']);k=s['pair'],int(s['L'])
    assert (p,i) not in seen and 1<=i<=len(Q[p]);seen.add((p,i))
    assert c['source_state_key']==states[*k,i]['state_key']
    assert c['pair']==s['pair'] and c['L']==s['L'] and c['mode']==s['mode']
    Q[p][i-1]=complex(float(c['real']),float(c['imag']))
groups=defaultdict(list)
cal=json.loads((AUD/'calibration.json').read_text());alpha=cal['alpha'];e0=cal['vacuum_energy']
for p,s in modes.items():
    k=s['pair'],int(s['L']);q=Q[p];E=np.array([float(x['energy']) for x in blocks[k]]);C=np.array([float(x['C2']) for x in blocks[k]])
    check('Q_norm',np.vdot(q,q),1.)
    check('Q_energy',np.vdot(q,E*q),float(s['energy']))
    check('Q_Hmixres',np.linalg.norm((E-float(s['energy']))*q),float(s['Hmixres']))
    check('Q_C2_purity',np.linalg.norm((C-float(s['C2']))*q),0.,1e-5)
    assert s['source_eig_sha']==blocks[k][0]['eig_sha']
    groups[*k,float(s['threshold'])].append(p)
for ids in groups.values():
    A=np.column_stack([Q[p] for p in ids]);check('Q_group_orthonormality',A.conj().T@A,np.eye(len(ids)))

M=matrices['s0_s0',0,0,0];R=matrices['s0_s0',2,0,2];raw_norm=abs(M[1,0]);anchor=rows(SRC/'inputs/anchors/paper_phi_phi_J.csv')[0]
anchors={'phi_phi_SO5_singlet_S':abs(M[4,1])/raw_norm,'phi_phi_SO5_14_tensor_T':math.sqrt(5)/2*abs(M[2,1])/raw_norm,'phi_phi_spacetime_stress':math.sqrt(15/8)*abs(R[1,1])/raw_norm,'phi_phi_SO5_current_J':math.sqrt(3)*abs(float(anchor['amp_phi_to_J_rank1']))/raw_norm}
for r in rows(SRC/'inputs/anchors/n11_four_paper_channels.csv'):check('four_anchors',anchors[r['channel']],float(r['finite_size_ope_estimate']),1e-10)
check('raw_normalization',raw_norm,float(anchor['density_normalization_R2_11']),1e-12)
check('current_signed_m0_conjugacy',float(anchor['amp_phi_to_J_rank1']),-float(anchor['amp_J_to_phi_rank1_m0']),1e-12)
normalizations={};phivecs={};vacvecs={}
for th in [.05,.1,.25,.5]:
    ids=groups['s0_s0',0,th]
    v=max([p for p in ids if float(modes[p]['C2'])==0],key=lambda p:abs(Q[p][0]))
    phi=max([p for p in ids if float(modes[p]['C2'])==2],key=lambda p:abs(Q[p][1]))
    vacvecs[th]=Q[v];phivecs[th]=Q[phi];normalizations[th]=abs(np.vdot(Q[phi],M@Q[v]))
    check('projected_normalization',normalizations[th],raw_norm,1e-12)
    check('vacuum_anchor_overlap2',abs(Q[v][0])**2,1.,1e-12);check('phi_anchor_overlap2',abs(Q[phi][1])**2,1.,1e-12)

matrix_rows=rows(OUT/'ope/projected_gamma2_matrix.csv')
for r in matrix_rows:
    z=np.vdot(Q[r['bra_projection_id']],M@Q[r['ket_projection_id']])
    check('all_exported_QdagMQ',z,complex(float(r['real']),float(r['imag'])),1e-12)
towers=rows(OUT/'ope/projected_towers.csv')
for r in towers:
    L=int(r['L']);th=float(r['threshold']);c=int(r['C2']);factor={0:{0:1.,5:math.sqrt(5)/2},2:{0:math.sqrt(15/8)}}[L][c]
    z=np.vdot(Q[r['state_key']],matrices['s0_s0',L,0,L]@phivecs[th])
    check('all_projected_signed_amplitudes',z,complex(float(r['signed_amplitude_stored_gauge_real']),float(r['signed_amplitude_stored_gauge_imag'])),1e-12)
    check('all_projected_magnitudes',factor*abs(z)/normalizations[th],float(r['finite_N_magnitude']),1e-12)
    check('all_projected_dimensions',alpha*(float(r['energy'])-e0),float(r['delta']),1e-10)
    check('all_projected_Hmix_delta',alpha*float(r['Hmixres']),float(r['H_mixing_delta']),1e-10)

scalar=[r for r in towers if r['L']=='0' and r['C2']=='0'];nominal=[r for r in scalar if float(r['threshold'])==.25]
raw={int(r['index']):r for r in rows(OUT/'ope/raw_phi_phi_towers.csv') if r['L']=='0' and abs(float(r['C2']))<1e-5}
identity={int(r['index']):r for r in rows(OUT/'identity/finite_N_identity_master.csv') if r['pair']=='s0_s0' and r['L']=='0' and abs(float(r['C2']))<1e-5}
projidentity={r['projection_id']:r for r in rows(OUT/'identity/projection_identity_master.csv')}
projections=json.loads((AUD/'projections.json').read_text());scalar_rec=next(r for r in projections if r['pair']=='s0_s0' and r['L']==0 and r['C2']==0 and r['threshold']==.25)
K2=np.array(scalar_rec['k2_matrix']);sourceids=scalar_rec['source_indices'];ev=np.linalg.eigvalsh(K2)
candidate_rows=[]
for r in nominal:
    p=r['state_key'];q=Q[p];parts=[]
    check('scalar_projected_K2',np.vdot(q[np.array(sourceids)-1],K2@q[np.array(sourceids)-1]),float(r['K2_expectation']),1e-9)
    for j,coef in enumerate(q):
        if abs(coef)>1e-8:parts.append({'original_index':j+1,'coefficient_real':float(coef.real),'overlap2':float(abs(coef)**2),'raw_delta':alpha*(float(states['s0_s0',0,j+1]['energy'])-e0),'signed_phi_amplitude_contribution':float((coef.conjugate()*(M@phivecs[.25])[j]).real)})
    parts.sort(key=lambda x:-x['overlap2']);matches=[]
    for th in [.05,.1,.25,.5]:
        candidates=[x for x in scalar if float(x['threshold'])==th]
        best=max(candidates,key=lambda x:abs(np.vdot(q,Q[x['state_key']]))**2)
        matches.append({'threshold':th,'id':best['state_key'],'overlap2':float(abs(np.vdot(q,Q[best['state_key']]))**2),'delta':float(best['delta']),'f':float(best['finite_N_magnitude']),'Hmix_delta':float(best['H_mixing_delta']),'K2':float(best['K2_expectation'])})
    candidate_rows.append({'id':p,'is_vacuum':r['is_identity_anchor']=='True','delta':float(r['delta']),'f':float(r['finite_N_magnitude']),'Hmix_delta':float(r['H_mixing_delta']),'K2':float(r['K2_expectation']),'dominant_original_index':parts[0]['original_index'],'components':parts,'threshold_matches':matches,'lowering_norm2_L1':float(projidentity[p]['lowering_saved_norm2_to_L1']),'lowering_outside_original_L1_norm2':float(projidentity[p]['outside_original_subspace_norm2_to_L1'])})

paths=rows(OUT/'identity/mapped_singlet_two_step_paths.csv');toS={int(r['source_index']):r for r in paths if r['pair']=='s0_s0' and r['target_index']=='5'}
original_singlets=[]
for j,r in raw.items():
    x=identity[j];t=toS[j]
    check('m0_two_step_CG',complex(float(t['m0_amplitude_real']),float(t['m0_amplitude_imag'])),-complex(float(t['reduced_product_real']),float(t['reduced_product_imag']))/math.sqrt(3),1e-10)
    original_singlets.append({'index':j,'delta':float(r['delta']),'f_raw':float(r['finite_N_magnitude']),'K2_diagonal':float(x['raw_K2_complete_saved_target']),'lowK_weight_t025':float(x['low_K_subspace_weight_t0.25']),'raw_exchange':float(x['raw_exchange_expectation']),'raw_exchange_residual':float(x['raw_exchange_residual']),'physical_parity':x['physical_parity'],'m0_two_step_to_S':float(t['m0_amplitude_real']),'delta_drop_to_S':float(t['delta_drop']),'first_step_outside_old_L1_norm2':float(t['first_step_outside_old_L1_norm2'])})
sens=[]
for hcut in [.01,.025,.05,.1]:
    for fcut in [1e-8,1e-6,1e-4,1e-3]:
        eligible=[r for r in candidate_rows if not r['is_vacuum'] and r['f']>fcut and r['Hmix_delta']<=hcut]
        sens.append({'Hmix_delta_cutoff':hcut,'f_cutoff':fcut,'count':len(eligible),'deltas':[r['delta'] for r in eligible]})

report={'status':'PASS_saved_matrix_OPE_replay; higher_CFT_primary_identity_not_certified','job':3270,'scope':'Independent Python reconstruction from saved small matrices/coefficients only; no new large H/C2 action and no original many-body vectors loaded.','verified_original_states':len(original),'verified_projected_modes':len(modes),'verified_atlas_edges':len(matrices),'verified_atlas_entries':entry_count,'verified_QdagMQ_entries':len(matrix_rows),'verified_projected_tower_rows':len(towers),'max_absolute_errors':dict(errors),'normalization':{'raw_phi_vacuum':raw_norm,'projected_by_threshold':normalizations,'phi_delta':alpha*(float(states['s0_s0',0,2]['energy'])-e0),'vacuum_energy':e0,'alpha':alpha},'four_anchor_values':anchors,'current_anchor_scope':'J amplitude and conjugacy verified from independently validated half-sector anchor record; integer atlas does not contain a fresh half-sector current matrix.','scalar_K2_eigenvalues':ev.tolist(),'nominal_scalar_candidates':candidate_rows,'all_original_s0_s0_scalar_singlets':original_singlets,'sensitivity':sens,'completion_third_nonzero_certifies_Sdoubleprime':False,'interpretation':['The scalar low-K projector is identical across thresholds .05,.1,.25,.5; these thresholds do not independently stress its retained dimension.','At Hmix_delta<=.05 there are three nonzero nonvacuum scalar candidates; tightening to .025 leaves two and .01 leaves S only.','The retained delta5.32118866 scalar has effectively zero phi-phi coupling and raw exchange +1, just as S. Raw segment-exchange selection therefore does not explain this zero. Preserve this distinct low-K candidate without assigning an unvalidated physical parity or erasing it in prime numbering.','Small K2 is finite-window lowering evidence, not simultaneous energy eigenstate certification. The two higher nonzero candidates have finite H mixing and projection-sensitive small couplings.','Source frontier multiplets and enlargement stability remain uncertified; two-step paths omit the new intermediate complement, and mixed-Q exterior-window norms lack cross-source full-image Gram.','A singleN finite-size proxy and conditional nonzero ordering cannot certify S-prime/S-double-prime CFT labels or a continuum OPE coefficient.'],'input_audit_sha256':sha(AUD/'audit.json'),'script_sha256':sha(Path(__file__))}
report['contraction_scope']='All exported1522 scalar-block QdagM Q entries and all46 phi-phi tower rows. Validation of812 Q vectors does not mean every possible three-point OPE among812 modes was computed.'
report['anchor_dimensions']={'phi':report['normalization']['phi_delta'],'S':alpha*(float(states['s0_s0',0,5]['energy'])-e0),'internal_SO5_T14':alpha*(float(states['s0_s0',0,3]['energy'])-e0),'spacetime_stress':alpha*(float(states['s0_s0',2,2]['energy'])-e0),'SO5_current':alpha*(cal['current_energy']-e0)}
report['scalar_lowK_gap']={'largest_retained_K2_eigenvalue':float(ev[4]),'smallest_discarded_K2_eigenvalue':float(ev[5]),'retained_dimension_including_vacuum':5,'comment':'Large low/highK spectral gap supports robustness of this finite source-space projector. All four thresholds select exactly the same projector and therefore do not test source-window enlargement.'}
for r in candidate_rows:
    j=r['dominant_original_index'];r['dominant_state_raw_f']=float(raw[j]['finite_N_magnitude'])
    if r['dominant_state_raw_f']>1e-12:r['relative_f_shift_from_dominant_raw_state']=r['f']/r['dominant_state_raw_f']-1
    if r['lowering_norm2_L1']>1e-20:r['fraction_lowering_in_new_L1_complement']=r['lowering_outside_original_L1_norm2']/r['lowering_norm2_L1']
report['descendant_evidence_summary']={'raw_index12':{'delta':5.02644888731642,'delta_minus_S':2.204520401195277,'raw_K2':8.962766471330276,'lowK_weight':0.00012265580481739014,'m0_two_step_to_S':4.106278608821627,'interpretation':'Strong lowering/descendant-like evidence; finiteN level spacing differs from exactly2 and the full conformal representation is not certified.'},'other_lowering_dominated_raw_indices':[33,38,39],'zero_coupling_contrast':'Raw14 is retained with lowK weight1; raw38 also has tiny OPE but lowK weight6.54e-26 and K2~17.7058. A small coupling alone does not classify primaries.'}
HERE.mkdir(parents=True,exist_ok=True)
(HERE/'ope_review.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')
print(json.dumps({k:report[k] for k in ['status','verified_projected_modes','verified_QdagMQ_entries','verified_projected_tower_rows','max_absolute_errors','scalar_K2_eigenvalues']},indent=2))
print('CANDIDATES',[(r['delta'],r['f'],r['Hmix_delta'],r['K2'],r['dominant_original_index']) for r in candidate_rows])
print('RAW',original_singlets)
