import os,sys,hashlib,json,shutil,tarfile,subprocess,difflib
from pathlib import Path
d=Path(__file__).resolve().parent
r=Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')/'release'
blas=Path('/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(d/'core.tar.gz')=='7c9012fbb8158869f9b770935bf6d461ec086e86c9b8b4a6fa7d5057e009cc89'
assert sha(r/'freeze.sha256')=='6e2ca4e33f644d0d476720a49d4987447b3e289e306afd2cddd7fe875fdf2280'
assert sha(blas)=='06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b'
subprocess.run(['sha256sum','--quiet','-c','freeze.sha256'],cwd=r,check=True)
src=d/'stage'
src.mkdir()
with tarfile.open(d/'core.tar.gz') as t:
 assert all(not Path(m.name).is_absolute() and '..' not in Path(m.name).parts and (m.isfile() or m.isdir()) for m in t)
 t.extractall(src)
paths=[p for n in (8,12) for p in (r/'src/configs').glob('pilot_N%d_*.json'%n)]
assert len(paths)==128
for p in paths:shutil.copy2(p,src/'configs'/p.name)
patch=''
for name,repl in [('cluster/chain.sbatch',[('--mem=4G','--mem=2G'),('--time=00:20:00','--time=08:00:00'),('export OPENBLAS_NUM_THREADS','export OPENBLAS_CORETYPE=Zen NPY_DISABLE_CPU_FEATURES=AVX512F\nexport OPENBLAS_NUM_THREADS')]),('frontend/run.py',[('"LC_ALL":"C","OPENBLAS_NUM_THREADS":"1"','"LC_ALL":"C","OPENBLAS_NUM_THREADS":"1","OPENBLAS_CORETYPE":"Zen"')])]:
 p=src/name
 orig=s=p.read_text()
 for a,b in repl:
  assert s.count(a)==1
  s=s.replace(a,b)
 p.write_text(s)
 patch+=''.join(difflib.unified_diff(orig.splitlines(True),s.splitlines(True),fromfile='git/'+name,tofile='stage/'+name))
(d/'launcher.diff').write_text(patch)
rel=d/'release'
subprocess.run([sys.executable,'-B','-m','frontend.submit','freeze',rel,blas,'--arch=-march=znver3'],cwd=src,env=dict(os.environ,MAKEFLAGS='-j3'),check=True)
(d/'pins.json').write_text(json.dumps(dict(git='4e4e742cef96c5910f9f649427ec14e9dc476eec',git_archive=sha(d/'core.tar.gz'),launcher=sha(d/'launcher.diff'),snapshot=sha(rel/'freeze.sha256'),binary=sha(rel/'build/dqcp_cpu'),blas=sha(blas),previous=sha(r/'freeze.sha256'),old_binary=sha(r/'build/dqcp_cpu'),updates=[p.name for p in (rel/'src/backend').glob('*.*') if not (r/'src/backend'/p.name).exists() or sha(p)!=sha(r/'src/backend'/p.name)]),indent=2))
for i in range(5):
 subprocess.run([sys.executable,'-B','-m','frontend.submit','benchmark',rel,blas,d/f'bench{i}','/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/data/fixtures','--node',f'example-node-384-{i}'],cwd=rel/'src',check=True)
