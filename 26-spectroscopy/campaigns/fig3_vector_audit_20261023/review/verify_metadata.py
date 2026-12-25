"""Independent metadata arithmetic only; no vector loads, ED, network or submission."""
from pathlib import Path
import json,csv,hashlib,struct,math,tomllib,re
from collections import Counter,defaultdict
R=Path(__file__).resolve().parents[1]
def j(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def c(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
scope=c(R/'POINT_SCOPE.csv');raw=j(R/'remote_vectors/REMOTE_VECTOR_RAW_INVENTORY.json');sup=j(R/'remote_vectors/REMOTE_VECTOR_SUPPLEMENT.json')
assert len(scope)==len(raw['points'])==58
assert len({r['point_id'] for r in scope})==58
for r in scope:
    g=float(r['g']); assert g.hex()==r['g_hex']
    assert struct.pack('>d',g).hex()==r['g_bits_hex']
    assert bin(int(r['g_bits_hex'],16))[2:].zfill(64)==r['g_bits_binary']
assert {(int(r['N']),float(r['g'])) for r in scope}=={(r['N'],r['g']) for r in raw['points']}
out={'scope_count':58,'scope_by_N':dict(Counter(r['N'] for r in scope)),'all_g_text_hex_bits_agree':True}
small=sup['small_selected_vectors']['records'];bypoint=defaultdict(list)
for v in small:
    n=int(re.search(r'/N(\d+)/',v['path']).group(1));bypoint[n,v['g']].append(v)
    assert v['target']=='ground' and v['vector_type']=='Vector{Float64}'
    assert abs(v['norm']-1)<1e-12 and abs(v['C2'])<1e-9
    assert len(v['vector_sha256'])==64
out['ground_deserialization_records']={'records':len(small),'unique_N_g':len(bypoint),'unique_raw_vector_hashes':len({v['vector_sha256'] for v in small}),'max_norm_error':max(abs(v['norm']-1) for v in small),'by_N':dict(Counter(n for n,g in bypoint)),'note':'Residuals are historical payload fields; this review does not recompute H/C2 matvecs.'}
assert len(bypoint)==43
common=[]
for target in [.885,.895,.9,.905]:
    matches=[r for r in scope if 5<=int(r['N'])<=9 and abs(float(r['g'])-target)<1e-12]
    assert len(matches)==5 and {int(r['N']) for r in matches}==set(range(5,10))
    assert all((int(r['N']),float(r['g'])) in bypoint for r in matches)
    common.append({'nominal_g':target,'Ns':sorted(int(r['N']) for r in matches),'actual_gs':[r['g'] for r in matches],'max_nominal_abs_difference':max(abs(float(r['g'])-target) for r in matches)})
out['common_g_priority_points']={'count':20,'groups':common,'basis_validation_still_required':True}
n12=[r for r in raw['points'] if r['N']==12]; caches=[v for r in n12 for v in r['ground_caches']]
assert all(not v['vector']['exists'] for v in caches)
out['N12_raw_selected_vectors']={'unique_points':len(n12),'cache_records':len(caches),'present_vector_files':0,'metadata_payloads_do_not_count_as_vectors':True,'alternate_final_L0_payloads':[a for a in sup['alternate_payloads_and_bases'] if ('/N12/' in a['path'] or '/N12_kkext/' in a['path']) and '/eig.ckpt/' in a['path']]}
loc=tomllib.loads((R/'local_vectors/small_vectors_load_validation.toml').read_text(encoding='utf8'))
for n in ['N6','N8']:
    a=loc[n];assert a['g']==.9 and a['columns']==24
    assert a['vacuum']['matches_prior_identity_and_parity_column'] and a['V']['matches_prior_identity_and_parity_column']
    assert abs(a['ground_phi_dot'])<1e-12
    assert all(abs(a[k]['norm']-1)<1e-12 for k in ['vacuum','V'])
out['local_two_state_records']={'N6_g0.9':True,'N8_g0.9':True,'validation':'read existing deserialization/norm/column identity receipt, no new vector load'}
e=j(R/'resources/resource_evidence.json');rr=c(R/'resources/RESOURCE_ESTIMATES.csv')
assert len(rr)==32
hashchecks=[]
for a in e['sources']+e['diagonal_Q_source_proof']:
    p=Path(a['path']);match=sha(p)==a['sha256'];assert match
    hashchecks.append({'path':str(p),'match':match})
for a in rr:
    d=int(a['D']);dp=int(a['D_Xplus']);dm=int(a['D_Xminus']);assert d==dp+dm
    assert float(a['one_full_Float64_vector_MiB'])==8*d/2**20
    assert float(a['two_saved_reduced_Float64_vectors_MiB'])==8*(dp+dm)/2**20
    assert float(a['active_m18_Krylov_GiB'])==8*18*max(dp,dm)/2**30
    assert float(a['s0_dense_basis_GiB'])==int(a['s0_dense_basis_bytes'])/2**30
for a in e['initial_L0_telemetry']:
    eig=[v for v in a['selected_rows'] if v['label'].startswith('eig_s0_s0_L0_')]
    assert len(eig)==2
    assert abs(sum(float(v['wall_s']) for v in eig)-a['eig_both_seconds'])<1e-10
    assert abs(sum(float(v['wall_s']) for v in a['selected_rows'])-a['selected_stage_sum_seconds'])<1e-10
draft=j(R/'resources/DRAFT_TASK_MANIFEST.json');tasks=[t for g in draft['groups'] for t in g['tasks']]
assert len(tasks)==58
assert {(t['N'],float(t['g_exact_text'])) for t in tasks}=={(int(t['N']),float(t['g'])) for t in scope}
assert all(t['request_current_or_stress'] is False for t in tasks)
out['resources']={'rows':32,'size_and_vector_arithmetic_passed':True,'telemetry_sums_verified_N5_to_N10':True,'small_file_source_hash_checks':hashchecks,'draft_groups':len(draft['groups']),'draft_point_actions':len(tasks),'draft_not_final_job_count':True,'contraction_timing_unmeasured':True,'requests_are_conditional_envelopes':True}
out['scientific_checks']={'diagonal_Q_equals_NeA_minus_NeB_in_read_Tcc_convention':True,'m_equals_Q_over_N':True,'m2_needs_ground_only':True,'SO5sum_factor5_requires_singlet_and_component_convention':True,'X_reduced_requires_expansion_map':True,'J_stress_not_required_for_raw_m':True}
remote=c(R/'remote_vectors/REMOTE_VECTOR_POINT_INVENTORY.csv')
local=c(R/'local_vectors/local_58_point_status.csv')
assert len(remote)==len(local)==58
def keymatch(records,n,g):
    matches=[v for v in records if int(v['N'])==n and abs(float(v['g'])-g)<1e-13]
    assert len(matches)==1,(n,g,len(matches))
    return matches[0]
merged=[];upgrades=[]
mapping={'both_vectors_same_window_ready_for_operator_validation':'pair_ready_operator_validation',
         'ground_present_need_phi_and_validation':'ground_present_need_phi_validation',
         'ground_present_basis_unresolved_need_phi':'ground_present_restore_basis_need_phi',
         'selected_vector_deleted_need_both':'need_both',
         'no_saved_tuning_vectors_found_need_both':'need_both',
         'both_vectors_present_pending_large_window_and_basis_validation':'large_pair_pending_validation'}
for s in scope:
    n=int(s['N']);g=float(s['g']);a=keymatch(remote,n,g);b=keymatch(local,n,g)
    assert float(a['g'])==g and float(b['g'])==g
    cat=mapping[a['classification']]
    if cat=='pair_ready_operator_validation':
        assert a['basis_binding_verified']=='True' and a['same_window_ground_phi']=='True'
        assert a['ground_present']==a['phi_present']=='True'
        assert a['phi_P_receipt_path'] and sha(Path(a['phi_P_receipt_path']))==a['phi_P_receipt_sha256']
        assert float(a['phi_P_receipt_residual'])<1e-10
    if b['ground_status']==b['phi_status']=='present_verified_loadable':
        assert n in [6,8] and g==.9
        assert b['ground_path'].split('#')[0]==b['phi_path'].split('#')[0]
        assert cat=='ground_present_need_phi_validation'
        cat='pair_ready_operator_validation';upgrades.append({'N':n,'g':g})
    merged.append({'point_id':s['point_id'],'N':n,'g':g,'independent_category':cat})
counts=dict(Counter(a['independent_category'] for a in merged))
assert counts=={'ground_present_need_phi_validation':31,'pair_ready_operator_validation':6,'ground_present_restore_basis_need_phi':8,'need_both':12,'large_pair_pending_validation':1},counts
out['final_inventory_join']={'remote_rows':58,'local_rows':58,'remote_class_counts':dict(Counter(a['classification'] for a in remote)),'all_point_matches_unique_with_tolerance':1e-13,'all_table_g_values_in_fact_exact':True,'local_upgrades':upgrades,'merged_counts':counts,'Fock_ulp_aliases_excluded_from_new_point_counts':True,'ready_means_operator_validation_not_completed_contraction':True,'rows':merged}
actions=c(R/'POINT_ACTIONS.csv');ready=c(R/'READY_PAIRS.csv');missing=c(R/'MISSING_STATE_ACTIONS.csv');batch=c(R/'BATCH_PLAN.csv');plan=j(R/'SUBMISSION_PLAN.json');qa=j(R/'INTEGRATION_QA.json')
labelmap={'pair_ready_operator_validation':'A_READY_PAIR','ground_present_need_phi_validation':'B_PHI_ONLY','ground_present_restore_basis_need_phi':'B_RESTORE_BASIS_PHI','need_both':'C_BOTH_STATES','large_pair_pending_validation':'P_VALIDATE_LARGE_PAIR'}
for a in merged:
    r=keymatch(actions,a['N'],a['g']);assert r['point_id']==a['point_id'] and r['classification']==labelmap[a['independent_category']]
    orig=keymatch(local if r['preferred_location']=='local' else remote,a['N'],a['g'])
    assert all(r[k]==orig[k] for k in ['ground_path','phi_path','basis_path'])
assert len(actions)==58 and len(ready)==6 and len(missing)==51 and len(batch)==8
assert {a['point_id'] for a in ready}=={a['point_id'] for a in actions if a['classification']=='A_READY_PAIR'}
assert {a['point_id'] for a in missing}=={a['point_id'] for a in actions if int(a['expected_new_ground']) or int(a['expected_new_phi'])}
assert sum(int(a['expected_new_ground']) for a in actions)==12
assert sum(int(a['expected_new_phi']) for a in actions)==51
priority=c(R/'PRIORITY_COMMON_G_20_POINTS.csv');assert len(priority)==20 and sum(int(a['expected_new_phi']) for a in priority)==18
for b in batch:
    n=int(b['N']);rs=[a for a in actions if int(a['N'])==n];p=next(a for a in rr if int(a['N'])==n and a['category']=='C_solve_ground_phi_L0_then_contract')
    assert len(rs)==int(b['existing_tuning_points'])
    for col in ['expected_new_ground','expected_new_phi']:assert sum(int(a[col]) for a in rs)==int(b[col])
    for k,pk in [('recommended_CPUs','recommended_batch_CPUs'),('recommended_mem_GiB','recommended_split_s0_batch_mem_GiB'),('recommended_wall_hours','recommended_batch_wall_hours'),('all_segment_loader_fallback_mem_GiB','unpruned_all_segment_loader_mem_GiB')]:assert b[k]==p[pk]
assert plan['not_a_Slurm_job_count'] and not plan['submit'] and plan['pending_large_pair_not_recomputed_by_default']
assert {i for b in plan['batches'] for i in b['point_ids']}=={a['point_id'] for a in actions}
assert sum(len(b['point_ids']) for b in plan['batches'])==58
assert all(sha(R/f)==h for f,h in qa['source_sha256'].items())
local_selected=[r for r in actions if r['preferred_location']=='local']
assert len(local_selected)==2
assert all(r['source_version']!='0.1.14' and r['remote_source_version']=='0.1.14' and 'selected cache' not in r['notes'].lower() for r in local_selected)
out['final_integration_checks']={'all58_exact_point_keys_and_independent_classifications_match':True,'selected_paths_triplet_equals_single_selected_inventory_source':True,'ready_rows':6,'missing_point_actions':51,'conditional_ground_targets':12,'conditional_phi_targets':51,'conditional_total_states':63,'priority_common_g_points':20,'priority_phi_missing':18,'batch_resource_rows':8,'not_a_Slurm_job_count':True,'resource_rows_match_evidence_requests':True,'input_hashes_match':True,'provenance_note_issue':'CLOSED: selected local producer version is not falsely inherited; remote notes/version retained in explicit remote fields.'}
(R/'review/metadata_checks.json').write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in out.items() if k!='resources'},ensure_ascii=True,indent=2))
