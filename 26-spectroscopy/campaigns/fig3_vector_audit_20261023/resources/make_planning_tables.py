"""Generate advisory allocations and an inert task manifest; never submit."""
from pathlib import Path
import csv,json
P=Path(__file__).resolve().parent
E=json.loads((P/'resource_evidence.json').read_text(encoding='utf-8'))
# Wall requests are deliberately broad batch envelopes, not contraction measurements.
plans={5:(4,8,8,8,0.5,1),6:(4,8,8,8,0.5,1),7:(4,8,8,8,0.5,1),
       8:(4,8,8,8,0.5,1),9:(8,16,16,16,1,2),10:(16,32,32,32,1,2),
       11:(32,64,64,64,2,3),12:(48,96,128,192,4,6)}
rows=[]
for c in E['counts']:
    n=c['N']; acpu,bcpu,amem,bmem,ah,bh=plans[n]
    t=next((r for r in E['initial_L0_telemetry'] if r['N']==n),None)
    eig=t['eig_both_seconds'] if t else sum(E['N11_Tcc_L0']['eigensolve_seconds']) if n==11 else E['N12_Tcc_L0']['eig_wall_sum_seconds']
    stage=t['selected_stage_sum_seconds'] if t else E['N11_Tcc_L0']['selected_stage_sum_seconds'] if n==11 else 3722.4772
    for category in ['A_reuse_both_contract','A2_reuse_ground_m2_only','B_reuse_ground_solve_phi_then_contract','C_solve_ground_phi_L0_then_contract']:
        solve=category.startswith(('B','C'))
        rows.append({**c,'category':category,
                     'one_full_Float64_vector_MiB':8*c['D']/2**20,
                     'two_saved_reduced_Float64_vectors_MiB':8*(c['D_Xplus']+c['D_Xminus'])/2**20,
                     'active_m18_Krylov_GiB':8*18*max(c['D_Xplus'],c['D_Xminus'])/2**30,
                     'recorded_both_exchange_eig_seconds':eig,'recorded_selected_stage_sum_seconds':stage,
                     'recommended_batch_CPUs':bcpu if solve else acpu,
                     'recommended_split_s0_batch_mem_GiB':bmem if solve else amem,
                     'recommended_batch_wall_hours':bh if solve else ah,
                     'preferred_diagonal_A_CPUs':4 if not solve else '',
                     'preferred_diagonal_A_mem_GiB':8 if not solve else '',
                     'preferred_diagonal_A_wall_hours':0.5 if not solve else '',
                     'preferred_A_condition':'selected vectors + exact sector offsets + exchange expansion map exported and audited; no dense-basis load' if not solve else '',
                     'unpruned_all_segment_loader_mem_GiB':256 if n==12 else 128 if n==11 else (bmem if solve else amem)*2,
                     'contraction_runtime':'unmeasured; benchmark first point',
                     'allocation_status':'advisory batch envelope; valid only after basis and runner preflight',
                     'batch_scope':'one N; sequential existing g points; setup once; no new tuning; no J/stress'})
with (P/'RESOURCE_ESTIMATES.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
point_rows=list(csv.DictReader((P.parent.parent/'paper2306_all_figures_20261023/tuning_details/all_saved_tuning_F.csv').open(encoding='utf-8-sig')))
task_groups=[]
for n in range(5,13):
    tasks=[]
    for r in point_rows:
        if int(r['N'])!=n: continue
        tasks.append({'N':n,'g_exact_text':r['g'],'g_source_receipt':r['source'],
                      'priority':'P0_common_g_m2' if n<=9 and any(abs(float(r['g'])-g)<1e-10 for g in (.885,.895,.9,.905)) else 'P1_existing_point',
                      'inventory_join_key':['N','g_exact_text','basis_fingerprint','producer_code_sha'],
                      'ground_input':None,'phi_input':None,'basis_fingerprint':None,'producer_code_sha':None,
                      'category':'JOIN_VECTOR_AUDIT_BEFORE_FINALIZE',
                      'compute_m2_if_ground_verified':True,
                      'compute_Aphi_if_phi_verified':True,
                      'if_ground_missing':'solve only lowest C2=0 L0 X+ candidate; certify identity',
                      'if_phi_missing':'solve only lowest C2=2 L0 P- X- candidate; certify X and P separately',
                      'save':['N','g','basis/source/operator SHA','ground and phi stateID','raw Qphi0 complex','Aphi=abs(Qphi0)/N','q2_component','m2_component=q2/N^2','m2_SO5sum=5*m2_component if isotropy certified','H residual','C2 residual','state norms','X','physical P','timings','peak RSS'],
                      'request_current_or_stress':False})
    p=plans[n]
    task_groups.append({'N':n,'allocation':'one per N, sequence g points; reuse verified g-independent basis and H components/C2/Q',
                        'P0_first':True,'restart_per_point':True,'advisory_max_solve_batch_request':{'cpus':p[1],'mem_GiB':p[3],'wall_hours':p[5]},'tasks':tasks})
manifest={'schema':'fig3-minimal-L0-draft-v1','status':'DRAFT_NOT_SUBMITTABLE_MISSING_VECTOR_AUDIT_JOIN',
          'authorized_now':'audit and resource planning only; no sbatch, no new eigenstate production',
          'operator':{'Q_i':'sum_orbitals cdagger Gamma_i c; same Gamma convention as source',
                      'm_i':'Q_i/N','Aphi':'abs(<phi_i|Q_i|ground>)/N',
                      'm2_component':'norm(Q_i|ground>)^2/N^2',
                      'm2_SO5sum':'sum_i norm(Q_i|ground>)^2/N^2; equals5*m2_component only with SO5-singlet/isotropy validation',
                      'spherical_mode_conversion':'derive Q_i to stored n00 factor explicitly; do not use CFT Zphi as raw normalization'},
          'preferred_contract_path':{'component':'Gamma2=diag(+1,+1,-1,-1) in the A/B segment convention',
                                     'proof':'Q=NA-NB; stored gamma2_terms(N,0)=(NA-NB)/(N*sqrt(4*pi)); m=(NA-NB)/N',
                                     'algorithm':'for each CompSpace sector use neA=sgsp[1].sec[1,idsec[1,isec]], neB similarly; multiply vector indices ptr_st[isec][1]:ptr_st[isec][end]-1 by (neA-neB)/N; norm and overlap',
                                     'requirements':['selected vector export','basis SHA and exact ordering','sector start/end and neA/neB','exchange expansion/phase map for reduced vector','small-N equality with existing rank0 operator'],
                                     'advisory_request':{'cpus':4,'mem_GiB':8,'wall_hours':0.5},
                                     'status':'source-level proof; per-producer metadata export and numerical regression still required; monolithic checkpoint deserialization can need more RAM'},
          'first_science_output':'existing common g .885,.895,.900,.905 across N5..9: ground-only m2; Fig3c fixed-g FSS',
          'all_saved_points_count':len(point_rows),'groups':task_groups}
(P/'DRAFT_TASK_MANIFEST.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print('resource rows',len(rows),'manifest points',len(point_rows))
