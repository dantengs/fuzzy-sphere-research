"""Read-only local vector inventory, finite-N production map, and 58-point status."""
from pathlib import Path
import csv,json,tomllib,hashlib,struct,collections,math
R=Path(__file__).resolve().parent
OPT=Path(r'E:\CodeXFiles\fuzzy sphere计算优化')
TX=Path(r'E:\CodeXFiles\fuzzy sphere计算事务')
P=OPT/'analysis/blind_pd_pipeline'
read_files={}
def raw(p):
 p=Path(p);b=p.read_bytes();read_files[str(p)]={'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()};return b
def tj(p):return tomllib.loads(raw(p).decode('utf8'))
def jj(p):return json.loads(raw(p).decode('utf8'))
def cr(p):
 raw(p)
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wc(p,rows):
 fields=list(dict.fromkeys(k for a in rows for k in a))
 with Path(p).open('w',encoding='utf-8-sig',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def wj(p,o):Path(p).write_text(json.dumps(o,ensure_ascii=False,indent=2),encoding='utf8')
sha=lambda p:hashlib.sha256(raw(p)).hexdigest()
points=cr(TX/'paper2306_all_figures_20261023/tuning_details/all_saved_tuning_F.csv');assert len(points)==58
load=tj(R/'small_vectors_load_validation.toml');aliases=tj(R/'fock_aliases_load_validation.toml')
norm=cr(P/'results/blind_v0.3.4_20261023/normalization_constants.csv')
gs={int(a['N']):float(a['value']) for a in norm if a['quantity']=='g'}
confirmed={};alias_rows=[]
for n in (6,8):
 root=OPT/f'dqcp_dmrg/v0.0.1/results/N{n}_tcc_ed';meta=tj(root/'physical_parity.toml');report=tj(root/'results.toml')
 eig=root/'native/blocks/s0_s0_L0/eig.ckpt/payload.jls';basis=root/'native/segment_spaces.ckpt/payload.jls'
 assert sha(eig)==raw(eig.parent/'sha256.txt').decode().strip()
 assert sha(basis)==meta['basis_sha256']==load[f'N{n}']['basis_sha_in_eig']
 assert report['g']==meta['g']==load[f'N{n}']['g']==.9
 assert meta['targets']['vacuum']['column']==1 and meta['targets']['V']['column']==2
 assert meta['targets']['V']['C2']==2 and meta['targets']['V']['physical_parity']<-.999999
 assert load[f'N{n}']['V']['matches_prior_identity_and_parity_column']
 confirmed[n]={'ground_path':str(eig)+'#vectors[:,1]','phi_path':str(eig)+'#vectors[:,2]','basis_path':str(basis),'basis_sha256':meta['basis_sha256'],'g':.9,'dimension':load[f'N{n}']['rows'],'tier':'A_current_load_SHA_columns_basis_and_prior_C2_PH_match','operator_status':'m_i not contracted in this audit; construct in this same saved basis'}
for n in (5,6,7):
 a=aliases[f'N{n}'];root=Path(a['path']).parent;report=tj(root/'stage1_report.toml');audit=tj(root/'stage1_audit.toml')
 assert sha(root/'stage1_report.toml')==audit['report_sha256']
 assert a['prior_report_hash_matches'] and a['phi']['PH_raw']*a['vacuum']['PH_raw']<-.999999
 assert a['names'][a['phi']['column']-1]=='phi'
 assert all(abs(a[k]['norm']-1)<1e-7 for k in ['vacuum','phi'])
 alias_rows.append(dict(N=n,requested_final_g=gs[n],actual_saved_g=a['g'],delta_g=a['g']-gs[n],delta_g_in_requested_ulp=(a['g']-gs[n])/math.ulp(gs[n]),ground_column=a['vacuum']['column'],phi_column=a['phi']['column'],rows=a['rows'],columns=a['columns'],ground_energy=a['vacuum']['energy'],phi_energy=a['phi']['energy'],ground_sha256=a['vacuum']['sha256'],phi_sha256=a['phi']['sha256'],basis_kind=a['basis'],confs_sha256=a['confs_sha256'],path=a['path'],payload_bytes=Path(a['path']).stat().st_size,payload_sha256=sha(a['path']),identity_validation='Current load, embedded ordered confs, names, norms and PH recheck; prior C2/L2/H residual certificate and report SHA match',g_match_status='not_bit_identical_g; 1-2 ulp alias requiring precision acceptance or requested-g residual check',action='Use both vectors in their own Fock basis; no automatic new solve justified by ulp difference',operator_record='prior audit computed D_phi_vac transiently; only vvt ratio retained, no standalone amplitude saved'))
wc(R/'final_g_local_fock_aliases.csv',alias_rows)
final=[];origins=[]
for n in range(5,12):
 mp=P/f'inputs/kk_export_20261021/export/N{n}/meta.json';m=jj(mp);b=m['blocks']['s0_s0_L0']
 ip=min((i for i,c in enumerate(b['c2']) if abs(c-2)<1e-6),key=lambda i:b['energy'][i]);iv=min((i for i,c in enumerate(b['c2']) if abs(c)<1e-6),key=lambda i:b['energy'][i])
 assert ip==1 and iv==0 and b['parity'][ip]==-1
 e=next(a for a in m['edges'] if a['a']==0 and a['b']==0 and a['li']==0)
 # An edge can retain an older window SHA after same-basis extension. Record
 # that distinction; use the current block's eig SHA for physical-vector lookup.
 assert abs(e['source_E'][0]-b['energy'][iv])<1e-8 and abs(e['source_E'][1]-b['energy'][ip])<1e-8
 run=m['run_dir'];origin=dict(N=n,g=gs[n],production_run_dir=run,remote_eig_checkpoint=run+'/blocks/s0_s0_L0/eig.ckpt',remote_result_checkpoint=run+'/blocks/s0_s0_L0/result.ckpt',expected_eig_sha=b['eig_ckpt_sha'],expected_result_sha=b['result_ckpt_sha'],basis_sha256=e['identity']['basis_sha'],edge_source_sha=e['identity']['source_sha'],edge_source_matches_current_eig=e['identity']['source_sha']==b['eig_ckpt_sha'],source_manifest_sha256=m['run_manifest_sha256'],local_export_metadata=str(mp))
 origins.append(origin)
 final.append(dict(N=n,g=gs[n],block='s0_s0_L0',ground_column_1based=iv+1,phi_column_1based=ip+1,ground_E=b['energy'][iv],phi_E=b['energy'][ip],ground_C2=b['c2'][iv],phi_C2=b['c2'][ip],ground_PH=b['parity'][iv],phi_PH=b['parity'][ip],ground_X=b['x'][iv],phi_X=b['x'][ip],physical_dimension=b['dim'],saved_window_columns=len(b['energy']),full_window_vector_bytes=8*b['dim']*len(b['energy']),two_selected_vector_bytes=16*b['dim'],basis_sha256=e['identity']['basis_sha'],expected_eig_sha=b['eig_ckpt_sha'],remote_eig_checkpoint=origin['remote_eig_checkpoint'],local_exact_production_V='not_copied',local_export_content='result labels and KK matrix elements only; no physical Hilbert vectors',local_near_g_alias='yes' if n in [5,6,7] else 'no',validation='mapping from frozen exporter metadata plus source save/load contract; actual remote inventory delegated'))
wc(R/'final_g_production_state_mapping_N5_11.csv',final);wc(R/'remote_origins_N5_11.csv',origins)
n12=jj(OPT/'zhou_v0.0.5/n12_gstar_20261008/receipts/selected_g.json')
wj(R/'N12_remote_selected_ground_origin.json',{'g':n12['g'],'basis_sha256':n12['basis_sha256'],'final_ground':n12['final']['targets']['ground'],'cache_contract':'sector_worker saves only selected target raw vector, not all returned energies','phi_vector':'not included among tuning targets; inspect final spectrum separately','spectrum_root_candidate':'/nfs/work/researcher/Zhou005_N12Gstar_20261008/checkpoints/k40_pair00','selected_source_receipt':str(OPT/'zhou_v0.0.5/n12_gstar_20261008/receipts/selected_g.json')})
status=[]
for i,p in enumerate(points,1):
 n=int(p['N']);g=float(p['g']);selected=abs(g-float(p['selected_g']))<1e-15
 row=dict(N=n,g=g,point_id=f'N{n:02d}_'+struct.pack('>d',g).hex(),ground_status='not_copied_local; remote_not_asserted',phi_status='not_copied_local; remote_not_asserted',basis_status='matching_local_basis_not_identified',ground_path='',phi_path='',basis_path='',identity_validation='local saved F(g) receipt only; energies and normalization constants are not vectors',action='await_remote_inventory; do not infer missing remote states',status_note='No matching physical vector found in readable local candidates and relevant archive headers',selected_g=selected,source_receipt=p['source'])
 if n in confirmed and g==.9:
  a=confirmed[n];row.update({k:a[k] for k in ['ground_path','phi_path','basis_path']});row.update(ground_status='present_verified_loadable',phi_status='present_verified_loadable',basis_status='present_verified_sha; schema_custom_types_not_reloaded',identity_validation=a['tier'],action='direct_same_basis_operator_contraction; no eigensolve needed',status_note='Exact requested g; both columns reloaded and SHA matched to existing C2/PH identity audit. m_i contraction has not run.')
 elif selected and n in [5,6,7]:
  a=next(a for a in alias_rows if a['N']==n);row.update(ground_status='local_near_g_alias_loaded',phi_status='local_near_g_alias_loaded',basis_status='embedded ordered Fock confs loaded',ground_path=a['path']+f"#V[:,{a['ground_column']}]",phi_path=a['path']+f"#V[:,{a['phi_column']}]",basis_path=a['path']+'#confs',identity_validation=a['identity_validation'],action='accept quantified ulp alias precision or validate requested-g residual; alternatively reuse remote exact-g production',status_note=f"Actual saved g={a['actual_saved_g']:.17g}; delta_g={a['delta_g']:.3g}. This is a physical-state alias in a different basis, never KK coefficients.")
 elif selected and n<=11:
  a=next(a for a in origins if a['N']==n);row.update(ground_path='REMOTE_METADATA:'+a['remote_eig_checkpoint']+'#vectors[:,1]',phi_path='REMOTE_METADATA:'+a['remote_eig_checkpoint']+'#vectors[:,2]',status_note='Final-g exact state columns are mapped in frozen metadata; physical vectors and basis are not in local portable exports. Remote existence must be checked separately.')
 elif selected and n==12:
  row['ground_path']='REMOTE_METADATA:'+n12['final']['targets']['ground']['vector_path'];row['status_note']='N12 selected-ground raw-vector origin recorded; local file not copied. Tuning cache never stores a phi target.'
 status.append(row)
wc(R/'local_58_point_status.csv',status)
# Saved tuning implementation and exporter are deliberately distinguished.
code=[OPT/'.agent-worktrees/Tcc_v021/Tcc_v0.0.1/src/tuning.jl',OPT/'.agent-worktrees/Tcc_v021/Tcc_v0.0.1/src/runner.jl',P/'cluster/export_kk.jl',OPT/'zhou_v0.0.5/code/sector_worker.jl',OPT/'.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/stage1_fullbasis.jl',OPT/'.agent-worktrees/Tcc_t4_operator/Tcc_v0.0.1/review/t4_operator_20261015/stage1_audit.jl']
for p in code:raw(p)
matroot=TX/'N6_wide_tuning_20261023/export';mat=tj(matroot/'meta.toml');mr=[]
for key,b in mat['blocks'].items():
 for name in ['A','B','C2']:
  p=matroot/b[name]['file'];assert p.stat().st_size==b[name]['bytes'] and sha(p)==b[name]['sha256']
 mr.append(dict(block=key,physical_dimension=b['full_dimension'],matrix_convention=mat['matrix_convention'],A_file=b['A']['file'],B_file=b['B']['file'],C2_file=b['C2']['file'],hashes_verified=True,saved_state_vectors=False,matching_basis_or_m_operator_exported=False,action='can reconstruct eigenvectors cheaply if authorized, but not executed; m operator and ordered-basis bridge still required'))
wc(R/'N6_affine_matrices_separate_inventory.csv',mr)
summary={'points':len(status),'exact_g_local_ready':2,'near_g_local_physical_aliases_loaded':3,'others_not_copied_locally':53,'no_remote_existence_claims_from_local_absence':True,'final_g_production_maps':7,'candidate_binary_stat_count':len(cr(R/'candidate_binary_inventory.csv')),'relevant_archives_checked':len(cr(R/'relevant_archive_headers.csv')),'selected_g_alias_policy':'actual g retained; no automatic full new solve for 1-2 ulp difference','strict_ready_tier':'vectors actually deserialize now, column SHA/C2/PH prior record match, current basis SHA match','basis_loadability_scope':'N6/N8 physical vector payloads loaded; custom segment basis only byte/hash checked, not reconstructed this audit','tuning_cache_contract':'TCC tune_state returns one selected vector, plus full energy/C2 arrays; TUNE_TARGETS excludes phi. N12 worker similarly writes selected vector.f64 only.','portable_exports_contract':'KK generator/OPE matrix elements, Gram matrices and projection coefficients do not constitute full-basis physical eigenvectors','no_new_eigensolves':True,'no_jobs_submitted':True,'local_scan_limitations':'rg stat inventory excludes unreadable negative-test/temp directories listed in inventory_errors.txt; relevant archives indexed without extraction; unindexed unrelated archives remain out of scope'}
wj(R/'summary.json',summary);wj(R/'read_source_hashes.json',read_files)
print(json.dumps(summary,ensure_ascii=True,indent=2))
