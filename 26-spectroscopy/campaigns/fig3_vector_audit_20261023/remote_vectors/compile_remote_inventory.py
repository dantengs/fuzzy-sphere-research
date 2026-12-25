import csv,hashlib,json,pathlib,collections
BASE=pathlib.Path(__file__).resolve().parent
raw=json.loads((BASE/'REMOTE_VECTOR_RAW_INVENTORY.json').read_text(encoding='utf-8'))
sup=json.loads((BASE/'REMOTE_VECTOR_SUPPLEMENT.json').read_text(encoding='utf-8'))
fin=json.loads((BASE/'FINAL_WINDOW_VALIDATION.json').read_text(encoding='utf-8'))
norms={x['path']:x for x in sup['small_selected_vectors']['records']}
smallfinal={x['N']:x for x in fin['small_final_windows']}
n12final=fin['N12_surviving_final_windows'][0]
PHYSICS=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\physics_Nle11_20261023')
source_shas={line.split('\t')[0]:line.split('\t')[1] for line in (PHYSICS/'SOURCES.tsv').read_text(encoding='utf-8').splitlines()}
rows=[]
for inp in raw['points']:
 n=inp['N'];g=inp['g'];selected=inp['is_final_selected']
 r=dict(N=n,g=g,final_selected_g=selected,ground_present=False,phi_present=False,
  basis_present=False,basis_binding_verified=False,ground_path='',phi_path='',basis_path='',
  ground_bytes='',phi_bytes='',ground_shape='',phi_shape='',basis_identity='',source_version='',
  ground_C2=0,ground_L=0,phi_C2=2,phi_L=0,phi_P_required=-1,
  phi_P_evidence='missing_phi_vector',vector_validation_level='',classification='',
  action='',notes='',same_window_ground_phi=False)
 if n<=10:
  caches=[x for x in inp.get('ground_caches',[]) if x['payload']['exists']]
  if caches:
   c=caches[0];r.update(ground_present=True,ground_path=c['payload']['path'],ground_bytes=c['payload']['bytes'])
   norm=norms.get(r['ground_path'])
   if norm:
    r.update(ground_shape=f"[{norm['dimension']}]",vector_validation_level=norm['status'])
    r['norm_error']=abs(norm['norm']-1);r['ground_vector_sha256']=norm['vector_sha256']
    assert abs(norm['g']-g)<1e-13 and abs(norm['C2'])<1e-5
   else:r['vector_validation_level']='serialized_payload_stat_only_pending_safe_load'
  b=inp['tuning_basis'];r.update(basis_path=b['payload']['path'],basis_present=b['payload']['exists'],basis_identity=b['recorded_payload_sha256'])
  m=inp.get('tuning_manifest') or {};r['source_version']=m.get('tcc_version','unknown_tcc_version')
  r.update(classification='ground_present_need_phi_and_validation',action='Solve phi only after validating/recovering matching basis; do not rerun existing ground solely because phi absent',
   notes='Selected cache contains one chosen vector; full energy/C2 arrays do not save other vectors. Individual tune payload has no embedded basis SHA; run basis association requires validation.')
  if not r['basis_present']:
   r['classification']='ground_present_basis_unresolved_need_phi'
   r['action']='Recover/validate exact basis or compatible vector gauge first; phi is missing. Ground need not be assumed lost.'
 if n==11:
  r.update(classification='no_saved_tuning_vectors_found_need_both',vector_validation_level='summary_and_index_only',source_version='Zhou v0.0.3 historical gscan',
   action='Need both ground and phi, subject to combined local inventory and any later archive recovery',
   notes='Actual gscan/g_overlap files are TOML summaries. Legacy .9437 index contains only metadata/energies/shape, no external vector reference; payload absent and deletion receipts found.')
 if n==12:
  checks=inp.get('ground_caches',[])
  assert checks and all(not x['vector']['exists'] for x in checks)
  first=checks[0]
  r.update(ground_path=first['vector']['path'],ground_shape=f"[{first['vector_metadata']['dimension']}]",
   source_version='Zhou v0.0.5 sector worker selected-vector schema',basis_identity=first['basis_identity'],
   basis_path='/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt/payload.jls',basis_present=True,
   classification='selected_vector_deleted_need_both',vector_validation_level='vector.toml_metadata_present_raw_vector_absent',
   action='Need both ground and phi for this g unless an independently matched surviving full window is found',
   notes='All selected raw vector.f64 files at this g are actually absent; payload.jls here is metadata only, not a vector. Basis input exists 49.34GB with recorded matching fingerprint; not decoded or rehashed.')
 if selected and n in smallfinal:
  f=smallfinal[n];p=raw['final_production'][str(n)];basis=p['basis']
  assert f['first_two_column_shas']==f['first_two_saved_column_shas']
  assert f['basis_sha']==basis['recorded_payload_sha256'] and abs(f['g']-g)<1e-13
  r.update(ground_present=True,phi_present=True,same_window_ground_phi=True,
   ground_path=f['path']+'::vectors[:,1]',phi_path=f['path']+'::vectors[:,2]',
   ground_bytes=p['eig']['payload']['bytes'],phi_bytes=p['eig']['payload']['bytes'],
   ground_shape=str(f['shape']),phi_shape=str(f['shape']),basis_present=True,
   basis_path=basis['payload']['path'],basis_identity=f['basis_sha'],basis_binding_verified=True,
   source_version='Tcc v0.2.7 / 232da369f399e6ec09574dc5f1a67df1e6352a6a',
   vector_validation_level='physical_full_window_deserialized_norm_and_saved_column_sha_checked_no_matvec',
   classification='both_vectors_same_window_ready_for_operator_validation',
   action='Validate exact m=Q/N operator/gauge and PH join, then contract existing two columns; no eigensolve needed',
   notes='Both states come from same final full L0 window; no pairing of tune ground with production phi. Basis SHA in eig payload matches basis recorded SHA; full basis payload not rehashed/loaded.',
   phi_P_evidence='Frozen production parity.csv joins expected column2/C2=2/L0/energy to P=-1; recomputation of PH not performed')
  r['ground_column_sha256']=f['first_two_column_shas'][0];r['phi_column_sha256']=f['first_two_column_shas'][1]
  parity=PHYSICS/f'N{n}'/'parity.csv'
  paritysha=hashlib.sha256(parity.read_bytes()).hexdigest()
  assert paritysha==source_shas[f'N{n}/parity.csv']
  prs=list(csv.DictReader(parity.open(encoding='utf-8-sig')))
  joined=[x for x in prs if int(x['sA'])==0 and int(x['sB'])==0 and int(x['L'])==0 and x['window']=='block' and int(x['index'])==2]
  assert len(joined)==1
  ph=joined[0]
  assert abs(float(ph['energy'])-f['energies'][1])<1e-9 and abs(float(ph['C2'])-2)<1e-7 and int(ph['P'])==-1
  r['phi_P_receipt_path']=str(parity);r['phi_P_receipt_sha256']=paritysha
  r['phi_P_receipt_residual']=float(ph['residual'])
 if selected and n==12:
  r.update(ground_present=True,phi_present=True,same_window_ground_phi=True,
   ground_path=n12final['eig']['path']+'::vectors[:,1]',phi_path=n12final['eig']['path']+'::vectors[:,2]',
   ground_bytes=n12final['eig']['bytes'],phi_bytes=n12final['eig']['bytes'],
   ground_shape=str(n12final['vector_shape_expected_from_source']),phi_shape=str(n12final['vector_shape_expected_from_source']),
   basis_present=True,basis_path=str(pathlib.PurePosixPath(n12final['root'])/'segment_split'),
   basis_identity='split basis recorded hashes in FINAL_WINDOW_VALIDATION.json; embedded eig basis_sha not read',
   source_version='Tcc v0.2.7 / 232da369f399e6ec09574dc5f1a67df1e6352a6a',
   classification='both_vectors_present_pending_large_window_and_basis_validation',
   vector_validation_level='current_stat_plus_manifest_spectrum_source_schema; full4.15GBpayload_and13.66GBspace0_not_loaded_or_hashed',
   action='Safe compute-node validation/extraction pilot of two existing columns and same-run split basis; no new eigensolve assumed',
   notes='Rescued final-g full L0 payload at Tcc supp_v0116_20261012/N12. Expected shape10806640x48 from source and spectrum; ground/phi energy-order columns1/2. Other legacy N12 k24 index-only directories are not vector sources.',
   phi_P_evidence='C2=2,L0,X=-1 spectrum; PH=-1 requires frozen parity join/validation, not inferred from X')
 rows.append(r)
assert len(rows)==58
fields=[]
for r in rows:
 for k in r:
  if k not in fields:fields.append(k)
with (BASE/'REMOTE_VECTOR_POINT_INVENTORY.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fields);w.writeheader();w.writerows(rows)
receipt={'schema':'fig3-current-remote-vector-point-inventory-v1','checked_UTC':raw['checked_UTC'],
 'input_points':58,'class_counts':dict(collections.Counter(x['classification'] for x in rows)),
 'points':rows,'evidence_files':['REMOTE_VECTOR_RAW_INVENTORY.json','REMOTE_VECTOR_SUPPLEMENT.json','FINAL_WINDOW_VALIDATION.json'],
 'additional_fixed_g_windows':fin['small_alternate_windows'],
 'limits':['No new eigensolve, Hamiltonian application, m operator application, contraction, Slurm submission, or remote write',
 'Small serialized selected vectors and N5-8 final windows safely read with Julia Serialization only; no FuzzifiED custom basis loaded',
 'No large full-window deserialization or full SHA streaming; large N12 source remains pending validation',
 'Archives listed by metadata only; bounded xfer archives contain no .jls/.f64 vector members',
 'N6 broad283 affine matrices are separate reconstitution source, not savedvectors',
 'Remote inventory only; combine with local inventory before scheduling any missing states']}
(BASE/'REMOTE_VECTOR_POINT_INVENTORY.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt['class_counts'],indent=2))
