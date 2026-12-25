"""Local reproducibility bundle with reference code and group/chain records."""
from pathlib import Path
import hashlib,zipfile
out=Path(__file__).resolve().parent
base=out.parents[1]
prior=out.parent/'sector_sign_20261213'
ref=base/'dqcp_standalone'/'reference'/'dqcp_v2'
records=[p for p in out.iterdir() if p.is_file() and p.suffix in {'.py','.js','.md','.npz','.html','.png','.pdf','.csv','.json'}]
for folder,count in [('main',352),('half',128),('pimh',64),('scaled',384),('repeat5',192)]:
    files=list((out/folder).glob('*.npz'))
    assert len(files)==count
    records+=files
records+=[prior/'audit.py',prior/'README.md',base/'dqcp_standalone'/'docs'/'physics.md']
records+=[ref/part for part in ['__init__.py','native/__init__.py','model.py','operators.py','ed.py','propagator.py']]
def name(p):return p.relative_to(base).as_posix()
sums={name(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(records)}
assert len(sums)==len(records)
manifest=out/'SHA256SUMS'
manifest.write_text(''.join(f'{v}  {k}\n' for k,v in sums.items()),encoding='utf8',newline='\n')
bundle=out/'sector_abs_bundle.zip'
with zipfile.ZipFile(bundle,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as a:
    for p in records+[manifest]:a.write(p,name(p))
with zipfile.ZipFile(bundle) as a:
    assert a.testzip() is None
    assert all(hashlib.sha256(a.read(n)).hexdigest()==h for n,h in sums.items())
print('verified',len(records),'files',bundle.stat().st_size,'bytes',hashlib.sha256(bundle.read_bytes()).hexdigest())
