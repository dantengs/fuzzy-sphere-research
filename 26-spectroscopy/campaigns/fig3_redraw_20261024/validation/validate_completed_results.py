"""Validate existing completed scalar result tables; no eigen/matrix calculations."""
import collections,csv,hashlib,json,math,pathlib,re,struct,tomllib
BASE=pathlib.Path(__file__).resolve().parent
PROD=BASE.parents[1]/'fig3_m2_submit_20261023'
MERGED=PROD/'results_N5_12_all.csv'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def readcsv(p):return list(csv.DictReader(p.open(encoding='utf-8-sig',newline='')))
def bits(g):return format(struct.unpack('>Q',struct.pack('>d',g))[0],'064b')
def missing(x):return x.strip().lower() in ['', 'nan']
def key(r):return int(r['N']),bits(float(r['g']))
def number(x):return None if missing(x) else float(x)
def truth(x):return x.lower()=='true'
checks=[];failures=[]
def check(name,condition,**detail):
 r=dict(name=name,pass_check=bool(condition),**detail);checks.append(r)
 if not condition:failures.append(r)
source_files=[];allrows=[];runs={};jobs={};origins={}
for n in range(5,13):
 directory=PROD/('results_5355' if n<=9 else 'results_5363_5365')/f'N{n}'
 f=directory/'results.csv';rf=directory/'run.toml'
 rs=readcsv(f);run=tomllib.loads(rf.read_text(encoding='utf-8'));runs[n]=run
 job=5355 if n<=9 else {10:5363,11:5364,12:5365}[n];jobs[n]=job
 source_files.extend([dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size,kind=kind,N=n,job_id=job) for p,kind in [(f,'individual_original_results'),(rf,'run_metadata')]])
 check(f'N{n}_run_complete',run['all_ok'] and run['N']==n and run['points']==len(rs),rows=len(rs))
 for r in rs:
  check(f'original_g_encoding_N{n}_{r["g"]}',len(r['g_bits'])==64 and r['g_bits']==bits(float(r['g'])) and float.fromhex(r['g_hex'])==float(r['g']))
  origins[key(r)]=(f,rf,job);allrows.append(r)
check('original_unique_points',len(set(map(key,allrows)))==len(allrows),point_count=len(allrows))
merged=readcsv(MERGED);source_files.append(dict(path=str(MERGED),sha256=sha(MERGED),bytes=MERGED.stat().st_size,kind='merged_results'))
check('merged_40_points',len(merged)==40 and len(allrows)==40,merged_count=len(merged),original_count=len(allrows))
check('merged_unique_points',len(set(map(key,merged)))==len(merged))
orig={key(r):r for r in allrows};mer={key(r):r for r in merged}
check('merged_point_keys_identical',set(orig)==set(mer))
textfields={'g_hex','g_bits','is_gstar','m2_SO5sum_rule','old_ground_path','ground_vec_sha','phi_vec_sha','basis_sha','status'}
numeric_differences=[];text_differences=[];bits_repairs=[];bool_case=[]
for k,r in orig.items():
 m=mer[k]
 for field,value in r.items():
  if field=='g_bits':
   if m[field]!=value:bits_repairs.append(dict(N=k[0],g=r['g'],producer=value,merged=m[field],canonical=bits(float(r['g']))))
   check('merged_bits_recoverable_'+str(k),m[field].zfill(64)==value)
  elif field=='is_gstar':
   check('merged_bool_'+str(k),truth(m[field])==truth(value))
   if m[field]!=value:bool_case.append(dict(N=k[0],g=r['g'],producer=value,merged=m[field]))
  elif field in textfields:
   if m[field]!=value:text_differences.append(dict(key=k,field=field,original=value,merged=m[field]))
  else:
   a=number(value);b=number(m[field])
   if a!=b:numeric_differences.append(dict(key=k,field=field,original=value,merged=m[field]))
check('merged_numeric_exact_equality',not numeric_differences,difference_count=len(numeric_differences))
check('merged_other_text_equality',not text_differences,difference_count=len(text_differences))

maxima=collections.defaultdict(float);controls=[];basis_checks=[]
for r in allrows:
 n=int(r['N']);g=float(r['g']);f=lambda k:float(r[k]);run=runs[n]
 metrics={
  'A_phi_identity_abs':abs(f('A_phi')-abs(f('amp_m'))),
  'Q_over_N_identity_abs':abs(f('Q_amp_raw')-n*f('amp_m')),
  'gap_phi_identity_abs':abs(f('gap_phi')-(f('E_phi')-f('E0'))),
  'm2_SO5sum_identity_abs':abs(f('m2_SO5sum')-5*f('m2_component')),
  'native_amp_regression_recomputed_rel':abs(f('A_phi')-math.sqrt(4*math.pi)*abs(f('Gamma0_amp')))/f('A_phi'),
  'native_m2_regression_recomputed_rel':abs(f('m2_component')-4*math.pi*f('Gamma0_norm2'))/f('m2_component'),
  'ground_H_res':f('ground_H_res'),'phi_H_res':f('phi_H_res'),
  'ground_C2_res':f('ground_C2_res'),'phi_C2_res':f('phi_C2_res'),
  'ground_C2_error':abs(f('ground_C2')),'phi_C2_error':abs(f('phi_C2')-2),
  'ground_norm_error':abs(f('ground_norm')-1),'phi_norm_error':abs(f('phi_norm')-1),
  'parity_purity_res':f('parity_purity_res'),
  'ground_Pseg_unit_error':abs(abs(f('ground_Pseg'))-1),
  'phi_Pseg_unit_error':abs(abs(f('phi_Pseg'))-1),
  'm_expect_absolute':abs(f('m_expect')),
  'reg_amp_record_recompute_difference':abs(f('reg_amp_rel')-abs(f('A_phi')-math.sqrt(4*math.pi)*abs(f('Gamma0_amp')))/f('A_phi')),
  'reg_m2_record_recompute_difference':abs(f('reg_m2_rel')-abs(f('m2_component')-4*math.pi*f('Gamma0_norm2'))/f('m2_component'))}
 for name,val in metrics.items():maxima[name]=max(maxima[name],val)
 check(f'numerical_gates_N{n}_{g}',
  max(f('ground_H_res'),f('phi_H_res'))<=1e-8 and
  max(f('ground_C2_res'),f('phi_C2_res'),abs(f('ground_C2')),abs(f('phi_C2')-2))<=1e-6 and
  max(abs(f('ground_norm')-1),abs(f('phi_norm')-1),f('parity_purity_res'))<=1e-8 and
  max(metrics['native_amp_regression_recomputed_rel'],metrics['native_m2_regression_recomputed_rel'])<=1e-9 and
  int(r['phi_P_phys'])==-1 and int(r['ground_X'])==1 and int(r['phi_X'])==-1 and r['status']=='ok')
 check(f'physical_sanity_N{n}_{g}',f('m2_component')>=0 and f('A_phi')>=0 and f('A_phi')**2<=f('m2_component')+1e-10 and f('m_expect')**2<=f('m2_component')+1e-10 and f('gap_phi')>0)
 check(f'native_regression_record_N{n}_{g}',max(metrics['reg_amp_record_recompute_difference'],metrics['reg_m2_record_recompute_difference'])<1e-13)
 check(f'isotropy_label_N{n}_{g}','isotropy assumed' in r['m2_SO5sum_rule'] and 'not summed explicitly' in r['m2_SO5sum_rule'])
 check(f'run_identity_N{n}_{g}',r['basis_sha']==run['basis_sha'] and int(r['dim'])==run['dim'] and run['code_commit']=='232da369f399e6ec09574dc5f1a67df1e6352a6a')
 check(f'vector_and_basis_digest_shape_N{n}_{g}',all(re.fullmatch('[0-9a-f]{64}',r[k]) for k in ['ground_vec_sha','phi_vec_sha','basis_sha']))
 isstar=truth(r['is_gstar']);check(f'gstar_flag_N{n}_{g}',isstar==(g==run['reference']['g']))
 if isstar:
  ctrl=abs(abs(f('Gamma0_amp'))-run['reference']['density_normalization'])
  eerr=abs(f('E_phi')-run['reference']['phi_energy'])
  check(f'gstar_control_N{n}',ctrl<=1e-9 and abs(ctrl-f('control_density_norm_diff'))<1e-15 and eerr<1e-8)
  controls.append(dict(N=n,g=g,density_normalization=run['reference']['density_normalization'],measured_Gamma0_amplitude=abs(f('Gamma0_amp')),absolute_difference=ctrl,phi_energy_error=eerr,reference_path=run['reference']['path']))
 else:check(f'noncontrol_is_missing_N{n}_{g}',missing(r['control_density_norm_diff']))
 if not missing(r['old_ground_dE']):maxima['old_ground_dE_abs']=max(maxima['old_ground_dE_abs'],abs(f('old_ground_dE')))
 if not missing(r['old_ground_overlap']):maxima['old_ground_overlap_distance_from_one']=max(maxima['old_ground_overlap_distance_from_one'],abs(f('old_ground_overlap')-1))
check('one_gstar_per_N',len(controls)==8 and sorted(x['N'] for x in controls)==list(range(5,13)))
local_reference_root=pathlib.Path(r'E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\physics_Nle11_20261023')
local_reference_controls=[]
for ctrl in controls:
 n=ctrl['N'];p=local_reference_root/f'N{n}'/'ope3.toml'
 if not p.is_file():continue
 ref=tomllib.loads(p.read_text(encoding='utf-8'))
 err=abs(ref['phi_normalization']-ctrl['density_normalization'])
 check(f'recorded_gstar_reference_vs_frozen_local_ope_N{n}',ref['g']==ctrl['g'] and err<1e-12,absolute_difference=err)
 local_reference_controls.append(dict(N=n,path=str(p),sha256=sha(p),absolute_difference=err))
 source_files.append(dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size,kind='independent_frozen_local_OPE_phi_normalization_reference',N=n))
for name in ['A_phi_identity_abs','Q_over_N_identity_abs','gap_phi_identity_abs','m2_SO5sum_identity_abs']:
 check('identity_'+name,maxima[name]<1e-12,maximum=maxima[name])
common=[.885,.895,.9,.905]
check('N5_N9_common_grid',all((n,bits(g)) in orig for n in range(5,10) for g in common))

logs=[PROD/'results_5355'/'fig3_m2_N5_9-5355.out']+[PROD/'results_5363_5365'/f'fig3_m2_N{n}-{jobs[n]}.out' for n in [10,11,12]]
log_checks=[]
for p in logs:
 txt=p.read_text(encoding='utf-8');point_lines=[s for s in txt.splitlines() if s.startswith('FIG3_POINT')]
 check('job_log_success_'+p.name,'Exit status: 0' in txt and 'FIG3_JOB_DONE' in txt and all('status=ok' in s for s in point_lines),point_lines=len(point_lines))
 prefix=re.search(r'runner_sha=([0-9a-f]+)',txt).group(1)
 log_checks.append(dict(path=str(p),sha256=sha(p),runner_sha_prefix=prefix,point_lines=len(point_lines)))
 source_files.append(dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size,kind='job_log'))
v1=PROD/'fig3_m2_runner.jl';v2=PROD/'fig3_m2_runner_v2.jl'
v2sha=sha(v2);v1current=sha(v1)
check('v2_matches_job_log_prefix',all(v2sha.startswith(x['runner_sha_prefix']) for x in log_checks[1:]),v2sha256=v2sha)
check('v1_clobber_documented',v1current==v2sha and '本地的 `fig3_m2_runner.jl` 已经被改成和 v2 相同的内容' in (PROD/'README_提交记录.md').read_text(encoding='utf-8'))
for p,kind in [(v1,'current_local_v1_filename_clobbered_with_v2'),(v2,'v2_producer_source'),(PROD/'README_提交记录.md','submission_readme')]:
 source_files.append(dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size,kind=kind))

clean=[]
for r in sorted(allrows,key=lambda z:(int(z['N']),float(z['g']))):
 c=dict(r);k=key(r);m=mer[k];src,run,job=origins[k]
 c['g_bits']=bits(float(r['g']));c['g_hex']=float(r['g']).hex();c['is_gstar']='true' if truth(r['is_gstar']) else 'false'
 for name,value in list(c.items()):
  if name not in textfields and missing(value):c[name]=''
 c.update(g_bits_merged_original=m['g_bits'],source_result_csv=str(src),source_run_toml=str(run),source_job_id=job,validation_status='validated' if not failures else 'FAILED')
 clean.append(c)
out=BASE/'validated_points.csv'
with out.open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,list(clean[0]),quoting=csv.QUOTE_ALL);w.writeheader();w.writerows(clean)
receipt=dict(schema='fig3-completed-results-source-receipt-v1',files=source_files,job_logs=log_checks,
 producer_history=dict(first_batch_job=5355,original_v1_sha_prefix_from_runtime_log=log_checks[0]['runner_sha_prefix'],
 original_v1_full_sha='not available in local provided files; remote RUNNER.sha256 first line referenced by README, not queried',
 current_local_v1_filename_sha256=v1current,current_local_v1_filename_is_original_producer=False,
 v2_sha256=v2sha,v2_jobs=[5363,5364,5365],ssh_used=False),
 point_basis_identity={str(n):dict(basis_sha=run['basis_sha'],dim=run['dim'],tcc_version=run['tcc_version'],code_commit=run['code_commit'],segment_source=run.get('segment_source','not recorded by v1; README says rebuilt')) for n,run in runs.items()},
 measurement_definition='actual m_i=Q/N; A_phi=abs(<phi|m_i|0>); m2_component=norm(m_i|0>)^2',
 m2_SO5sum_definition='5*m2_component assuming SO5-singlet isotropy; not five explicit operator contractions',
 validated_csv_sha256=sha(out),validation_script_sha256=sha(pathlib.Path(__file__)))
(BASE/'SOURCE_RECEIPT.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
validation=dict(schema='fig3-completed-results-validation-v1',verdict='PASS' if not failures else 'FAIL',point_count=len(allrows),
 counts_by_N=dict(collections.Counter(int(r['N']) for r in allrows)),
 numerical_maxima=dict(maxima),gstar_controls=controls,independent_local_reference_checks=local_reference_controls,
 merged_numeric_difference_count=len(numeric_differences),merged_other_text_difference_count=len(text_differences),
 g_bits_format_repair_count=len(bits_repairs),g_bits_format_repairs=bits_repairs,
 boolean_case_difference_count=len(bool_case),boolean_case_differences=bool_case,
 repair_rule='Canonical 64-bit IEEE754 encoding reconstructed from exact float g and cross-checked against original per-N quoted g_bits and g_hex; only new clean CSV changed; all numeric fields exact-equal to originals. Keep g_bits as text when importing.',
 checks=checks,failures=failures,failed_numeric_rows=numeric_differences,failed_text_rows=text_differences,
 limits=['Table-level independent recomputation of numerical identities and gate checks, not a new wavefunction/Hamiltonian/PH replay',
 'Old ground cross-run overlap may reflect gauge/basis mismatch and is diagnostic only; not an acceptance gate',
 'FSS must use fixed g grid; tuned gstar(N) series must stay separate','No random repeat sampling; no statistical confidence intervals implied',
 'Old historical normalization provenance gap is superseded for these new points by direct Q/N measurement and native Gamma control'],
 validated_csv=str(out),validated_csv_sha256=sha(out),ssh_used=False,new_calculation=False)
(BASE/'VALIDATION.json').write_text(json.dumps(validation,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:validation[k] for k in ['verdict','point_count','counts_by_N','numerical_maxima','g_bits_format_repair_count','boolean_case_difference_count','failures']},indent=2))
