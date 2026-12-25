"""Merge current vector inventories into a non-submitting measurement plan."""
from pathlib import Path
from collections import Counter,defaultdict
import csv,json,hashlib

ROOT=Path(__file__).resolve().parent

def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    with Path(p).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def key(r):return int(r['N']),float(r['g']).hex()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

MAP={
 'both_vectors_same_window_ready_for_operator_validation':('A_READY_PAIR','无需重求态；先算符/排序回归，再直接收缩 Aphi 与 m2'),
 'ground_present_need_phi_and_validation':('B_PHI_ONLY','优先复用 ground；复验匹配基底和H/C2后只补phi；m2可先算'),
 'ground_present_basis_unresolved_need_phi':('B_RESTORE_BASIS_PHI','先恢复或同版本重建匹配基底并复验ground，再补phi；不默认重求ground'),
 'selected_vector_deleted_need_both':('C_BOTH_STATES','当前未找到存活物理载荷；只补L0 ground+phi，并算矩阵元'),
 'no_saved_tuning_vectors_found_need_both':('C_BOTH_STATES','当前检查范围未找到物理两态；只补L0 ground+phi'),
 'both_vectors_present_pending_large_window_and_basis_validation':('P_VALIDATE_LARGE_PAIR','优先从现有大窗口提取两列并验收，不先重求；失败后再决定补态')}

def main():
    scope=read(ROOT/'POINT_SCOPE.csv');remote={key(r):r for r in read(ROOT/'remote_vectors'/'REMOTE_VECTOR_POINT_INVENTORY.csv')}
    local={key(r):r for r in read(ROOT/'local_vectors'/'local_58_point_status.csv')}
    aliases={int(r['N']):r for r in read(ROOT/'local_vectors'/'final_g_local_fock_aliases.csv')}
    output=[]
    for s in scope:
        r=remote[key(s)];l=local[key(s)]
        cat,action=MAP[r['classification']]
        origin='remote';gp=r['ground_path'];pp=r['phi_path'];bp=r['basis_path']
        check=r['vector_validation_level'];phi_proof=r['phi_P_evidence'];source_version=r['source_version'];notes=r['notes']
        if l['ground_status']=='present_verified_loadable' and l['phi_status']=='present_verified_loadable':
            cat='A_READY_PAIR';action=MAP['both_vectors_same_window_ready_for_operator_validation'][1]
            origin='local';gp=l['ground_path'];pp=l['phi_path'];bp=l['basis_path'];check=l['identity_validation'];phi_proof='current column SHA matches existing PH/C2 identity audit'
            source_version='local Tcc native full-window producer; see local validation receipt'
            notes=l['status_note']+' '+l['basis_status']
        alias=aliases.get(int(s['N'])) if s['is_selected_g']=='True' else None
        output.append({
            'point_id':s['point_id'],'N':int(s['N']),'g':s['g'],'g_hex':s['g_hex'],'is_selected_g':s['is_selected_g'],
            'classification':cat,'action':action,'preferred_location':origin,
            'ground_path':gp,'phi_path':pp,'basis_path':bp,'validation_level':check,'phi_identity_evidence':phi_proof,
            'ground_m2_action':('compute after operator/order validation' if cat=='A_READY_PAIR' else
                               'validate/restore basis then use saved ground' if cat.startswith('B_') else
                               'extract and validate saved ground first' if cat=='P_VALIDATE_LARGE_PAIR' else 'solve ground first'),
            'expected_new_ground':1 if cat=='C_BOTH_STATES' else 0,
            'expected_new_phi':1 if cat.startswith('B_') or cat=='C_BOTH_STATES' else 0,
            'fallback_note':'basis restoration/load validation may change action; do not resubmit without rechecking existing outputs',
            'alternate_local_Fock_bundle':alias['path'] if alias else '',
            'alternate_actual_g':alias['actual_saved_g'] if alias else '',
            'alternate_delta_g_ulp':alias['delta_g_in_requested_ulp'] if alias else '',
            'alternate_note':'use both Fock columns in own embedded basis; verify residual at requested g, no automatic resolve for ulp text difference' if alias else '',
            'remote_original_class':r['classification'],'source_version':source_version,'notes':notes,
            'remote_source_version':r['source_version'],'remote_notes':r['notes']})
    counts=Counter(r['classification'] for r in output)
    assert counts=={'A_READY_PAIR':6,'B_PHI_ONLY':31,'B_RESTORE_BASIS_PHI':8,'C_BOTH_STATES':12,'P_VALIDATE_LARGE_PAIR':1},counts
    assert sum(r['expected_new_ground'] for r in output)==12 and sum(r['expected_new_phi'] for r in output)==51
    write(ROOT/'POINT_ACTIONS.csv',output)
    write(ROOT/'READY_PAIRS.csv',[r for r in output if r['classification']=='A_READY_PAIR'])
    write(ROOT/'MISSING_STATE_ACTIONS.csv',[r for r in output if r['expected_new_ground'] or r['expected_new_phi']])
    by=defaultdict(list)
    for r in output:by[r['N']].append(r)
    res=read(ROOT/'resources'/'RESOURCE_ESTIMATES.csv')
    batches=[];manifest=[]
    for n,rs in sorted(by.items()):
        p=next(x for x in res if int(x['N'])==n and x['category']=='C_solve_ground_phi_L0_then_contract')
        c=Counter(x['classification'] for x in rs)
        job={'N':n,'existing_tuning_points':len(rs),'ready_pairs':c['A_READY_PAIR'],'ground_reuse_phi_only':c['B_PHI_ONLY'],
             'basis_restore_phi_only':c['B_RESTORE_BASIS_PHI'],'both_states_missing':c['C_BOTH_STATES'],
             'large_pair_validation':c['P_VALIDATE_LARGE_PAIR'],'expected_new_ground':sum(r['expected_new_ground'] for r in rs),
             'expected_new_phi':sum(r['expected_new_phi'] for r in rs),
             'recommended_CPUs':p['recommended_batch_CPUs'],'recommended_mem_GiB':p['recommended_split_s0_batch_mem_GiB'],
             'recommended_wall_hours':p['recommended_batch_wall_hours'],
             'all_segment_loader_fallback_mem_GiB':p['unpruned_all_segment_loader_mem_GiB'],
             'resource_type':'advisory per-N batch envelope, not measured runtime',
             'grouping':'split further by producer + basis ordering; setup once per compatible group',
             'scope':'old g only; L0 only; no current/stress/new tuning/full spectrum',
             'status':'PLANNED_NOT_SUBMITTED'}
        batches.append(job)
        manifest.append({'planning_group':f'N{n}_L0_observables','resources':job,'point_ids':[r['point_id'] for r in rs]})
    write(ROOT/'BATCH_PLAN.csv',batches)
    common=[r for r in output if int(r['N'])<=9 and any(float(r['g'])==g for g in [.885,.895,.9,.905])]
    assert len(common)==20
    write(ROOT/'PRIORITY_COMMON_G_20_POINTS.csv',common)
    (ROOT/'SUBMISSION_PLAN.json').write_text(json.dumps({
        'submit':False,'status':'PLANNED_NOT_SUBMITTED','point_scope_count':58,'initial_N_groups':8,
        'not_a_Slurm_job_count':True,'grouping':'N plus compatible producer/basis; pilot before production',
        'counts':dict(counts),'conditional_new_states':{'ground':12,'phi':51,'total':63},
        'pending_large_pair_not_recomputed_by_default':True,
        'pilot':{'points':['N6 g=.9','N8 g=.9'],'CPUs':4,'mem_GiB':8,'wall_minutes':30,
                 'conditions':'selected columns + sector layout or native matching basis; contract benchmark not measured'},
        'priority_fixed_g':{'g':[.885,.895,.9,.905],'N':[5,6,7,8,9],'points':20,'phi_missing':18,
                            'ground_payload_present_all20':True,'N9_basis_restore_required':True},
        'required_outputs':['raw Q matrix element','Aphi=abs(Q)/N','m2_component','m2_SO5sum with documented convention',
                            'm expectation','state vectors and sector ordering metadata','H/C2/P/norm checks','timing and peak memory'],
        'batches':manifest},ensure_ascii=False,indent=2),encoding='utf-8')
    audit={'point_count':58,'unique_N_g':len({key(x) for x in output}),'classification_counts':dict(counts),
           'conditional_new_ground':12,'conditional_new_phi':51,'conditional_new_states':63,
           'priority_common_g_points':20,'priority_common_g_phi_missing':sum(r['expected_new_phi'] for r in common),
           'new_eigensolves':0,'matrix_element_measurements':0,'new_cluster_jobs_submitted':0,
           'source_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [ROOT/'POINT_SCOPE.csv',ROOT/'remote_vectors'/'REMOTE_VECTOR_POINT_INVENTORY.csv',ROOT/'local_vectors'/'local_58_point_status.csv',ROOT/'resources'/'RESOURCE_ESTIMATES.csv']}}
    (ROOT/'INTEGRATION_QA.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(audit,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
