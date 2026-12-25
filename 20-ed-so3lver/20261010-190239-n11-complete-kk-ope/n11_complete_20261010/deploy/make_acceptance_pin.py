"""Pin the successful on-node integration and every production source dependency."""
import hashlib
import json
from pathlib import Path

root=Path(__file__).resolve().parents[1]
accepted=root/'receipts/integration_3263/acceptance.json'
assert json.loads(accepted.read_text())['status']=='passed'
files=[]
for folder in ('deploy','production/code','production/tests','audit','ope'):
    for f in (root/folder).rglob('*'):
        if f.is_file() and f.suffix in ('.py','.jl','.sh','.sbatch') and (
            f.parent==root/folder or folder.startswith('production/')):
            files.append(f)
files.extend((root/'production/profile.toml',root/'ope/frozen_input_identity.json'))
for f in files:
    data=f.read_bytes()
    if f.suffix in ('.py','.jl','.sh','.sbatch','.toml') and b'\r\n' in data:
        f.write_bytes(data.replace(b'\r\n',b'\n'))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
pin=dict(status='accepted_compute_node_N4_N6_integration',numeric_job=3259,integration_job=3263,
         acceptance_path='/nfs/work/researcher/Zhou005_N11Complete_20261010/smoke/integration-3263/acceptance.json',
         acceptance_sha256=sha(accepted),upstream_branch='codex/zhou-v0.0.5',upstream_commit='8a1b3e3',
         accepted_code_sha256={f.relative_to(root).as_posix():sha(f) for f in sorted(set(files))})
dest=root/'inputs/accepted_integration.json'
dest.write_text(json.dumps(pin,indent=2)+'\n',encoding='utf-8',newline='\n')
print(json.dumps({'source_files_pinned':len(pin['accepted_code_sha256']),'acceptance_sha256':pin['acceptance_sha256']}))
