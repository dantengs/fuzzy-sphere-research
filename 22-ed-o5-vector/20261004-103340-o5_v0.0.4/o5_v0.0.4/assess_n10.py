"""Close out an actually completed n10 run, retaining coupling and scope limits."""
from pathlib import Path
import hashlib,json,tomllib
ROOT=Path(__file__).resolve().parent
rpath=ROOT/'results/n10_spectrum.toml'
monitor=json.loads(rpath.with_suffix('.supervisor.json').read_text(encoding='utf8'))
r=tomllib.loads(rpath.read_text(encoding='utf8'))
assert monitor['status']=='complete' and r['status']=='complete', 'n10 calculation not complete'
assert r['dimension']==619436 and r['coupling']['U1']==.197 and r['coupling']['h1']==-.0985
audit=json.loads((ROOT/'coupling_audit.json').read_text(encoding='utf8'))
assert hashlib.sha256((ROOT/'coupling_audit.json').read_bytes()).hexdigest()==r['coupling']['audit_sha256']
assert audit['history_grid_tuned']
for file,sha in r['source_sha256'].items():
    assert hashlib.sha256((ROOT/file).read_bytes()).hexdigest()==sha,file
runs=r['solver_runs']; first=runs['p16_ncv128']; second=runs['p24_ncv192']
for run in runs.values():
    assert run['converged']>=12 and max(run['serial_H_residuals'])<1e-8 and run['orthogonality_error']<1e-8
    path=Path(run['state_artifact'])
    with path.open('rb') as f: actual=hashlib.file_digest(f,'sha256').hexdigest()
    assert actual==run['state_artifact_sha256'],path
assert r['lowest12_stability_error']<1e-8 and r['frozen_ground_state_H_residual']<1e-8
gaps=[e-first['energies'][0] for e in first['energies']]
comparison={}
for label in ('t2','s','t4'):
    expected=audit['n10_independent_energy_lookup']['energy_gaps_from_delta_over_alpha'][label]
    index=min(range(len(gaps)),key=lambda i:abs(gaps[i]-expected))
    comparison[label]=dict(historical_gap=expected,nearest_computed_gap=gaps[index],
        index_one_based=index+1,absolute_difference=abs(gaps[index]-expected),
        state_identity='nearest energy match only; not a new C2 measurement')
peak=max(r['latest_memory']['peak_rss_bytes'],max(s['peak_rss_bytes'] for s in monitor['samples']))
summary=dict(status='passed',version=r['version'],dimension=r['dimension'],coupling=r['coupling'],
    energies_first12=first['energies'][:12],gaps_first12=gaps[:12],solver_runs=runs,
    lowest12_stability_error=r['lowest12_stability_error'],frozen_ground_state_H_residual=r['frozen_ground_state_H_residual'],
    peak_rss_gib=peak/2**30,wall_seconds=monitor['elapsed_seconds'],
    elapsed_seconds_after_imports=r['elapsed_seconds_after_imports'],selected_workers=r['selected_workers'],
    matvec_profile_seconds=r['matvec_profile_seconds'],legacy_gap_sanity=comparison,
    legacy_reference_scope=audit['n10_independent_energy_lookup']['validation_scope'],
    full_SO5_irrep_preblocking=False,critical_cft_accepted=False,
    worker_receipt_sha256=hashlib.sha256(rpath.read_bytes()).hexdigest(),
    supervisor_receipt_sha256=hashlib.sha256(rpath.with_suffix('.supervisor.json').read_bytes()).hexdigest())
(ROOT/'results/n10_acceptance.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
print(json.dumps({k:summary[k] for k in ('status','dimension','energies_first12','peak_rss_gib','wall_seconds','lowest12_stability_error','legacy_gap_sanity')},indent=2))
