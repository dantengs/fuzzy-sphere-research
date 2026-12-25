"""Workspace-local verified Julia runtime. No system installation or scientific computation."""
from pathlib import Path
import hashlib,json,shutil,time,urllib.request,zipfile
R=Path(__file__).resolve().parent/'runtime'
R.mkdir(exist_ok=True)
URL='https://julialang-s3.julialang.org/bin/winnt/x64/1.11/julia-1.11.7-win64.zip'
EXPECTED='3ff4a717de380de368f0c75e3e11880220b8d2dde689a0f76c40c2ccd70579db'
SIZE=274560598
p=R/'julia-1.11.7-win64.zip'
if shutil.disk_usage(R).free<2_000_000_000:raise RuntimeError('Less than 2GB available for portable runtime')
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
if not p.exists() or p.stat().st_size!=SIZE or sha(p)!=EXPECTED:
 t=time.monotonic();n=0;last=0
 with urllib.request.urlopen(URL,timeout=90) as src,p.open('wb') as dst:
  while True:
   b=src.read(4*1024*1024)
   if not b:break
   dst.write(b);n+=len(b)
   if n-last>=32*1024*1024:print(f'downloaded {n}/{SIZE} bytes',flush=True);last=n
 print(f'download seconds {time.monotonic()-t:.1f}',flush=True)
assert p.stat().st_size==SIZE
assert sha(p)==EXPECTED
exe=R/'julia-1.11.7/bin/julia.exe'
if not exe.exists():
 with zipfile.ZipFile(p) as z:
  for x in z.infolist():
   target=(R/x.filename).resolve()
   assert target.is_relative_to(R.resolve())
  z.extractall(R)
print('verified runtime',exe,flush=True)
(R/'RUNTIME_RECEIPT.json').write_text(json.dumps(dict(url=URL,sha256=EXPECTED,size=SIZE,version='1.11.7',executable=str(exe),installation='portable, workspace-local'),indent=2)+'\n')
