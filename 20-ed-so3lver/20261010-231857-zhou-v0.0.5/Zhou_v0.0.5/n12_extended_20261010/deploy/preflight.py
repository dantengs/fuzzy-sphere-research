"""Read-only production provenance checks before scheduling the two jobs."""
import hashlib
import json
import sys
import tomllib
from pathlib import Path

root = Path(sys.argv[1])
source = Path('/nfs/work/researcher/Zhou005_N12Gstar_20261008')
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
reference = root/'reference'
profile = tomllib.loads((reference/'profile.toml').read_text())
selection = json.loads((reference/'receipts/selected_g.json').read_text())
summary = json.loads((root/'inputs/final_summary.json').read_text())
audit = json.loads((root/'inputs/complete_independent_audit.json').read_text())
assert profile['N'] == selection['N'] == summary['N'] == audit['N'] == 12
assert profile['g'] == selection['g'] == summary['g'] == audit['g'] == 1.0092383457693275
assert summary['status'] == 'tuned_g_finite_N_numerical_pipeline_complete_not_CFT_certification'
assert audit['status'] == 'numerical_pass_finite_window_not_CFT'
assert audit['all_selected_sources_covered'] and audit['selected_source_count'] == 40
assert sha(root/'inputs/complete_independent_audit.json') == summary['KK_audit_sha256']
assert sha(reference/'receipts/selected_g.json') == profile['selection_receipt_sha256']
assert sha(reference/'code/run_tuned_spectrum.jl') == profile['spectrum_runner_sha256']
assert sha(source/'checkpoints/k24/run.ckpt/payload.jls') == summary['source_run_sha']
for f in (reference/'code').glob('*'):
    if f.is_file():
        assert sha(f) == sha(source/'code'/f.name), f.name
for kind in ('full_post', 'current_kk'):
    for f in (root/'inputs'/kind).rglob('*'):
        if f.is_file():
            assert sha(f) == sha(source/'results'/kind/f.relative_to(root/'inputs'/kind)), str(f)
print('N12_EXTENDED_PREFLIGHT_PASS: same-g input summary, audit, reference code and small exports verified')
print('Large eigenvector payload SHA checks are performed by the compute-node loader, not this login-node preflight.')
