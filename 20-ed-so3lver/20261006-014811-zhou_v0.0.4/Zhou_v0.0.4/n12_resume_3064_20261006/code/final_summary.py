#!/usr/bin/env python3
"""Combine independently gated fixed-N raw OPE results and explicit KK coverage."""
import csv, hashlib, json, math, pathlib, sys, tomllib
root=pathlib.Path(sys.argv[1])
audit_file=root/'results/complete_independent_audit.json'
audit=json.loads(audit_file.read_text())
assert hashlib.sha256(audit_file.read_bytes()).hexdigest()=='98050e04fdfdeccfdd1653a4fd57655746d5ea499d050b6fca33e74345704d8a'
assert audit['status']=='numerical_pass_finite_window_not_CFT'
assert audit['all_original_sources_covered'] and audit['N']==12
post=root/'results/full_post'
assert hashlib.sha256((post/'normalization.toml').read_bytes()).hexdigest()=='479b1c8db881c9f934f32fcff82d083f3e95b95da20da7317790547355d13091'
reaudit=json.loads((root/'results/reused_KK_reaudit.json').read_text())
assert reaudit['status']=='numerical_pass_finite_window_not_CFT' and reaudit['all_original_sources_covered']
rows=list(csv.DictReader((post/'ope_raw.csv').open()))
values={r['channel']:float(r['finite_N_estimate']) for r in rows}
assert set(values)=={'phi_phi_S','phi_phi_T14','phi_phi_stress'}
halfpath=root/'checkpoints/half/paper_phi_phi_J.toml'
half=tomllib.loads(halfpath.read_text())
imports=tomllib.loads((root/'code/import_manifest.toml').read_text())
assert half['status']=='validated_raw_finite_N_OPE_mixed_checkpoint_origins'
assert half['legacy_metadata_unchanged'] is True
assert half['legacy_package_sha256']=='5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b'
assert half['optimized_package_sha256']=='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1'
assert half['legacy_segment_payload_sha256']==imports['files']['segment.ckpt/payload.jls']
assert half['legacy_L0_payload_sha256']==imports['files']['blocks/L0/eig.ckpt/payload.jls']
assert half['legacy_L0_index_sha256']==imports['files']['blocks/L0/eig.ckpt/index.jls']
assert half['signed_conjugacy_error']<=1e-7
assert half['csv_sha256']==hashlib.sha256((halfpath.parent/'paper_phi_phi_J.csv').read_bytes()).hexdigest()
half_rows=list(csv.DictReader((halfpath.parent/'paper_phi_phi_J.csv').open()))
assert len(half_rows)==1
half_row=half_rows[0]
den=float(half_row['density_normalization_R2_N'])
assert den>1e-12
assert abs(den-tomllib.loads((post/'normalization.toml').read_text())['density_normalization'])<1e-14
assert abs(math.sqrt(3)*abs(float(half_row['amp_phi_to_J_rank1']))/den-half['f_phi_phi_J'])<1e-10
assert abs(math.sqrt(2)*abs(float(half_row['amp_T_to_phi_rank0']))/den-half['f_phi_phi_T'])<1e-10
assert float(half_row['maximum_H_residual'])<=1e-6 and float(half_row['maximum_C2_residual'])<=1e-6
assert float(half_row['conjugacy_error'])<=1e-7
assert half['N']==12 and half['g']==audit['g']==0.9753477137817606
assert half['normalization_receipt_sha256']==hashlib.sha256((post/'normalization.toml').read_bytes()).hexdigest()
delta=abs(half['f_phi_phi_T']-values['phi_phi_T14'])
assert delta<1e-5, f'Independent internal SO5 T components disagree: {delta}'
values['phi_phi_J']=half['f_phi_phi_J']
assert all(math.isfinite(v) for v in values.values())
telemetry=[]
for f in sorted((root/'telemetry').glob('*.json')):
    t=json.loads(f.read_text());telemetry.append({'file':f.name,**t})
report={'status':'fixed_g_finite_N_numerical_pipeline_complete_not_CFT_certification',
        'N':12,'g':audit['g'],'coupling_tuned':False,'raw_OPE_magnitudes':values,
        'T14_independent_component_difference':delta,
        'KK_original_source_count':41,'KK_audit_sha256':hashlib.sha256(audit_file.read_bytes()).hexdigest(),
        'half_OPE_sha256':hashlib.sha256(halfpath.read_bytes()).hexdigest(),
        'projected_OPE_files':[p.name for p in post.glob('ope_projected*.csv')],
        'limits':['finite N and saved source subspace','physical parity and repeated representation identities not fully resolved',
                  'generator calibration/finite-window K2 are evidence, not exact CFT certification','no continuum extrapolation'],
        'stage_telemetry':telemetry}
report['resumed_job']=3064
report['cancelled_coupling_job']=3067
report['import_manifest_sha256']=hashlib.sha256((root/'code/import_manifest.toml').read_bytes()).hexdigest()
report['half_OPE_producer']=half
report['legacy_L0_recomputed']=False
report['reuse_scope']='Job3064 full KK, original raw OPE, half segment basis and L0 states; only missing half L1 and OPE measurement computed in this continuation'
benchmark=root/'results/thread_benchmark/blas_benchmark.toml'
if benchmark.exists():
    b=tomllib.loads(benchmark.read_text())
    report['construction_blas_threads']=b['selected_threads']
    report['thread_benchmark_sha256']=hashlib.sha256(benchmark.read_bytes()).hexdigest()
dest=root/'results/final_summary.json'
text=json.dumps(report,indent=2,allow_nan=False)+'\n'
if dest.exists():assert dest.read_text()==text
else:dest.write_text(text)
with (root/'results/final_raw_ope.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['N','g','channel','finite_N_magnitude','status'])
    for k,v in values.items():w.writerow([12,audit['g'],k,v,'raw_finite_N_estimate'])
print(json.dumps({k:v for k,v in report.items() if k!='stage_telemetry'}))
