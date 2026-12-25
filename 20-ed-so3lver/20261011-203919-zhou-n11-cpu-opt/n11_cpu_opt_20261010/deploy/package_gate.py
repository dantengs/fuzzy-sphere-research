import hashlib,json,sys
from pathlib import Path
root=Path(sys.argv[1]);pkg=root/'FuzzifiED.jl'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
hashes={p.relative_to(pkg/'src').as_posix():sha(p) for p in (pkg/'src').rglob('*.jl')}
tree=hashlib.sha256('\n'.join(f'{n}:{hashes[n]}' for n in sorted(hashes)).encode()).hexdigest()
assert tree=='673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1',tree
assert sha(pkg/'Project.toml')=='e49eefa4819879926256db3bd4fa48fb8a6db5ea49208d4284109fb6d45fb955'
assert sha(pkg/'Manifest.toml')=='df350711048eb7b6151a900f2bdcc5a1b2482962b6128b0a67c8a013eac282a4'
receipt=dict(status='passed',physical_package_sha256=tree,project_sha256=sha(pkg/'Project.toml'),manifest_sha256=sha(pkg/'Manifest.toml'))
Path(sys.argv[2]).write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt))
