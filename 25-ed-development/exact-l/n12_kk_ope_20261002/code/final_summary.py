#!/usr/bin/env python3
"""Combine independently gated fixed-N raw OPE results and explicit KK coverage."""
import csv, hashlib, json, math, pathlib, sys, tomllib
root=pathlib.Path(sys.argv[1])
audit_file=root/'results/complete_independent_audit.json'
audit=json.loads(audit_file.read_text())
assert audit['status']=='numerical_pass_finite_window_not_CFT'
assert audit['all_original_sources_covered'] and audit['N']==12
post=root/'results/full_post'
rows=list(csv.DictReader((post/'ope_raw.csv').open()))
values={r['channel']:float(r['finite_N_estimate']) for r in rows}
assert set(values)=={'phi_phi_S','phi_phi_T14','phi_phi_stress'}
halfpath=root/'checkpoints/half/paper_phi_phi_J.toml'
half=tomllib.loads(halfpath.read_text())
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
