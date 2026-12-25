"""Archive only the failed L3 attempt; preserve accepted blocks in place."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tomllib

parser = argparse.ArgumentParser()
parser.add_argument('release')
parser.add_argument('--apply', action='store_true')
args = parser.parse_args()
release = Path(args.release).resolve()
run = release / 'results_n10'
receipt = release / 'continuation_20261009/preparation.json'
if receipt.exists():
    print(receipt.read_text())
    raise SystemExit(0)
control = json.loads((run / 'controller.json').read_text())
assert control['status'] == 'failed' and control['active_phase'] == 'n10_L3_neutral:solve'
assert 'wall_limit' in control['error']
manifest = json.loads((run / 'input_manifest.json').read_text())
assert control['fingerprint'] == manifest['fingerprint']
checks = []
def accept(folder, phase):
    path = folder / (phase + '.controller.json')
    data = json.loads(path.read_text())
    assert data['accepted'] and data['status'] == 'complete'
    assert data['fingerprint'] == manifest['fingerprint']
    report = folder / (phase + '.toml')
    digest = hashlib.sha256(report.read_bytes()).hexdigest()
    assert digest == Path(str(report) + '.sha256').read_text().strip()
    assert digest == data['validation']['receipt_sha256']
    assert tomllib.loads(report.read_text())['status'] == 'complete'
    checks.append(str(path.relative_to(run)))
for L in range(3):
    for family in ('neutral', 'vector', 'tensor'):
        for phase in ('solve', 'label'):
            accept(run / 'blocks' / f'n10_L{L}_{family}', phase)
for phase in ('neutral_phi', 'phi_tensor'):
    accept(run / 'ope', phase)
failed = run / 'blocks/n10_L3_neutral'
assert failed.resolve().parent == (run / 'blocks').resolve() and not failed.is_symlink()
data = json.loads((failed / 'solve.controller.json').read_text())
assert data['status'] == 'failed' and not data['accepted']
assert data['resources']['status'] == 'wall_limit'
assert not list(failed.glob('*.jls*')), 'A state checkpoint exists; inspect before restarting'
archive = run / 'attempts/job3077_L3_wall_limit_20261009'
assert not archive.exists()
result = {'status': 'prepared' if args.apply else 'dry_run', 'previous_job_id': 3077,
          'accepted_phases_preserved': len(checks), 'accepted_phase_receipts': checks,
          'archive': str(archive), 'fingerprint': manifest['fingerprint'],
          'restart_scope': 'L3 neutral solve from scratch, then label and remaining two L3 sectors',
          'full_artifact_hash_validation': 'performed again by unchanged controller --resume before any Julia solve'}
if args.apply:
    archive.parent.mkdir(exist_ok=True)
    shutil.copy2(run / 'controller.json', archive.parent / 'controller_job3077.json')
    failed.rename(archive)
    receipt.write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps(result, indent=2))
