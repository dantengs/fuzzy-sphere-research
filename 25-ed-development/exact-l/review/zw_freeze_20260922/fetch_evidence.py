"""Read-only remote acquisition. Never executes any historical job script."""
from pathlib import Path
import subprocess, tarfile, json, sys

HERE=Path(__file__).resolve().parent
REMOTE=r'''
import pathlib,tarfile,sys,io,json,hashlib
root=pathlib.Path('/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830')
selected=[]; omitted=[]
for p in (root/'project').rglob('*'):
 if not p.is_file() or p.is_symlink(): continue
 if '__pycache__' in p.parts or p.stat().st_size>5000000 or p.suffix in ('.jls','.png','.pdf','.zip','.gz','.so','.dll'): continue
 selected.append(p)
for d in (root/'results').iterdir():
 if not d.is_dir(): continue
 if not (d.name.startswith('clusterseu_prod_20260904_batch01_') or d.name.startswith('clusterseu_prod_20260905_kk_n10_')): continue
 for p in d.iterdir():
  if not p.is_file() or p.is_symlink(): continue
  if p.stat().st_size>5000000:
   omitted.append({'path':str(p),'bytes':p.stat().st_size,'reason':'large result retained remotely; historical checksum copied separately'})
  else: selected.append(p)
records=[]
with tarfile.open(fileobj=sys.stdout.buffer,mode='w|gz') as tar:
 for p in sorted(selected):
  data=p.read_bytes(); name=p.relative_to(root).as_posix()
  info=tarfile.TarInfo(name);info.size=len(data);info.mtime=int(p.stat().st_mtime);info.mode=0o644
  tar.addfile(info,io.BytesIO(data))
  records.append({'path':name,'source':str(p),'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'mtime_epoch':p.stat().st_mtime})
 data=json.dumps({'files':records,'large_results_not_copied':omitted},indent=2).encode()
 info=tarfile.TarInfo('acquisition_inventory.json');info.size=len(data);tar.addfile(info,io.BytesIO(data))
'''
extra=len(sys.argv)>1 and sys.argv[1]=='extra'
if extra:
 REMOTE=REMOTE.replace('records=[]', '''
for d in (root/'results').iterdir():
 if d.is_dir() and (d.name.startswith('nm10') or d.name.startswith('clusterseu_cal_20260903')):
  for p in d.rglob('*'):
   if p.is_file() and not p.is_symlink() and p.stat().st_size<5000000 and p.suffix!='.jls': selected.append(p)
for p in (root/'logs').iterdir():
 if p.is_file() and p.stat().st_size<5000000 and (p.name.startswith('clusterseu_prod_') or p.name.startswith('clusterseu_cal_')): selected.append(p)
records=[]''')
archive=HERE/('remote_evidence_extra.tar.gz' if extra else 'remote_evidence.tar.gz')
if archive.exists(): raise SystemExit('Refusing to overwrite acquisition archive')
with archive.open('wb') as output:
 p=subprocess.run(['ssh','cluster-example','python3','-'],input=REMOTE.encode(),stdout=output,stderr=subprocess.PIPE)
if p.returncode: raise SystemExit(p.stderr.decode(errors='replace'))
dest=HERE/('acquired_extra' if extra else 'acquired')
dest.mkdir(exist_ok=False)
with tarfile.open(archive) as tar:
 for entry in tar.getmembers():
  target=(dest/entry.name).resolve()
  if not target.is_relative_to(dest.resolve()) or not entry.isfile():
   raise ValueError('Unsafe archive entry')
 tar.extractall(dest,filter='data')
data=json.loads((dest/'acquisition_inventory.json').read_text())
print(json.dumps({'files':len(data['files']),'archive_bytes':archive.stat().st_size,'large_results_not_copied':len(data['large_results_not_copied'])}))
