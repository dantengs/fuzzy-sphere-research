"""Bind the copied approved runtime package; do not edit its source."""
import hashlib,sys
from pathlib import Path
root=Path(sys.argv[1]);manifest=root/'deployment.sha256'
lines=manifest.read_text().splitlines()
assert not any('  FuzzifiED.jl/' in line for line in lines),'Package already bound; preserve original manifest'
pkg=root/'FuzzifiED.jl'
files=set(pkg.rglob('*.jl'))|{pkg/'Project.toml',pkg/'Manifest.toml'}
for p in sorted(files,key=lambda p:p.relative_to(root).as_posix()):
    assert p.is_file(),p
    lines.append(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(root).as_posix())
manifest.write_text('\n'.join(lines)+'\n')
print(f'Bound {len(files)} runtime package files')
