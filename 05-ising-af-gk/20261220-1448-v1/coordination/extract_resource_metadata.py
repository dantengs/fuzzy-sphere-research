"""Post-release resource fields only; no numerical analysis or role execution."""
import hashlib
import json
from pathlib import Path
from cryptography.fernet import Fernet

ROOT = Path('/nfs/work/researcher/ising_af_gk_20261220_run_v1')
LOCKS = Path('/nfs/work/researcher/ising_af_gk_20261220_locks')
EXPECTED = {
    'mc': ('mc', '88e4626db4d56510a933a21d6aa6695c781966b082d5925adc972086357bebcb'),
    'ed': ('ed-v2', '48e9336ecc495088821ce91583da11df600499b280bef7715bbd2dc0188c87e0'),
}

def digest(raw):
    return hashlib.sha256(raw).hexdigest()

out = {'kind': 'post_release_resource_metadata', 'roles': {}}
for role, (folder, expected) in EXPECTED.items():
    raw = (LOCKS / folder / 'LOCK.json').read_bytes()
    if digest(raw) != expected:
        raise ValueError('lock identity')
    lock = json.loads(raw)
    raw = (ROOT / 'manifests' / (role + '.json')).read_bytes()
    if digest(raw) != lock['manifest_sha256']:
        raise ValueError('manifest identity')
    manifest = json.loads(raw)
    key = (ROOT / 'keys' / (role + '.key')).read_bytes()
    if digest(key) != manifest['key_id']:
        raise ValueError('key identity')
    receipt = (ROOT / 'receipts' / role / 'receipt.boxlines').read_bytes()
    if digest(receipt) != lock['receipt_sha256']:
        raise ValueError('receipt identity')
    box = Fernet(key)
    events = [json.loads(box.decrypt(token)) for token in receipt.splitlines()]
    head, end = events[0], events[-1]
    if head['job'] != lock['job'] or head['run'] != lock['manifest_sha256']:
        raise ValueError('job identity')
    out['roles'][role] = {
        'job': head['job'], 'host': head['host'], 'allocation': head['allocation'],
        'exit_code': end['exit'], 'child_wall_seconds': end['child_wall'],
        'child_cpu_seconds': end['cpu'], 'child_peak_rss_KiB': end['rss'],
        'authenticated_receipt_sha256': lock['receipt_sha256'],
    }
print(json.dumps(out, sort_keys=True))
