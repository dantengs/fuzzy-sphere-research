"""Package the submissions and audit trail, then read every archive entry back."""
from pathlib import Path
import sys,hashlib,zipfile
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'audit'))
from seal import files,digest,seal
seal()
archive=root/'Codex_AB_replication.zip'
manifest=root/'SHA256SUMS.txt'
include={p.relative_to(root).as_posix():p for p in files(root) if p not in (archive,manifest)}
assert all((root/name).is_file() for name in ['README.md','audit/model_pairs.csv','audit/fit_comparison.csv','audit/codex_replay.csv'])
manifest.write_text(''.join(f'{digest(p)}  {name}\n' for name,p in include.items()),encoding='utf8')
include[manifest.name]=manifest
with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for name,p in include.items():
        z.write(p,name)
with zipfile.ZipFile(archive) as z:
    assert set(z.namelist())==set(include)
    for name,p in include.items():
        assert hashlib.sha256(z.read(name)).hexdigest()==digest(p)
print(len(include),'files',archive.stat().st_size,'bytes',digest(archive))

