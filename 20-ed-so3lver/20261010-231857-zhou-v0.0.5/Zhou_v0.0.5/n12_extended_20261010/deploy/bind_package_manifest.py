"""Bind the preflight-audited package source and Julia environment to the batch manifest."""
import hashlib
import sys
from pathlib import Path

root = Path(sys.argv[1])
manifest = root/'deployment.sha256'
lines = [line for line in manifest.read_text().splitlines() if '  FuzzifiED.jl/' not in line and '  inputs/' not in line]
package = root/'FuzzifiED.jl'
files = sorted({*package.rglob('*.jl'), package/'Project.toml', package/'Manifest.toml',
                *(p for p in (root/'inputs').rglob('*') if p.is_file())})
for path in files:
    if path.is_file():
        lines.append(hashlib.sha256(path.read_bytes()).hexdigest()+'  '+path.relative_to(root).as_posix())
manifest.write_text('\n'.join(lines)+'\n')
print(f'Bound {len(files)} audited package/environment and small input paths to deployment manifest')
