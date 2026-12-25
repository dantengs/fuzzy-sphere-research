"""Build immutable source/data bundles for integration and production."""
import argparse
import hashlib
import tarfile
from pathlib import Path

root=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('stage',choices=('integration','production'));a=p.parse_args()
files=[]
folders=('deploy','production/code','production/tests','audit','ope')
for folder in folders:
    base=root/folder
    for f in base.iterdir():
        if f.is_file() and f.suffix in ('.py','.jl','.sh','.sbatch'):
            files.append(f)
    if folder.startswith('production/'):
        files.extend(f for f in base.rglob('*') if f.is_file() and f.suffix in ('.py','.jl','.sh') and f not in files)
files.append(root/'production/profile.toml')
files.append(root/'ope/frozen_input_identity.json')
if a.stage=='production':
    files.append(root/'inputs/accepted_integration.json')
    files.extend(f for f in (root/'audit/results_final').iterdir() if f.is_file() and f.suffix in ('.json','.csv'))
    files.extend(f for f in (root/'inputs/anchors').iterdir() if f.is_file())
files=sorted(set(files))
for f in files:
    data=f.read_bytes()
    if f.suffix in ('.py','.jl','.sh','.sbatch','.toml') and b'\r\n' in data:
        f.write_bytes(data.replace(b'\r\n',b'\n'))
manifest=root/f'{a.stage}_deployment.sha256'
manifest.write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.relative_to(root).as_posix()}\n' for f in files),encoding='utf-8',newline='\n')
bundle=root/'receipts'/f'{a.stage}_bundle.tar.gz'
with tarfile.open(bundle,'w:gz') as t:
    for f in files+[manifest]:
        t.add(f,arcname=f.relative_to(root).as_posix(),recursive=False)
print(f'{a.stage}: files={len(files)} bundle_sha256={hashlib.sha256(bundle.read_bytes()).hexdigest()}')
