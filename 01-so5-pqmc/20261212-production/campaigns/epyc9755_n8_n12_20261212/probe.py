import os,sys,json,subprocess,uuid,ctypes,hashlib
from pathlib import Path
r=Path('/nfs/work/researcher/dqcp_pilot_20261212.vARv0M')
blas='/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so'
b=r/'release'
if len(sys.argv)==1:
 for i,(core,vector) in enumerate([('',''),('Zen','AVX512F'),('Haswell','AVX512F'),('','AVX512F'),('Zen','AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL,AVX512_SPR')]):
  e=dict(os.environ,PYTHONPATH=str(b/'src'))
  if core:e['OPENBLAS_CORETYPE']=core
  if vector:e['NPY_DISABLE_CPU_FEATURES']=vector
  subprocess.run([sys.executable,'-B',__file__,str(i)],env=e)
 sys.exit()
from frontend import archive,config
import numpy as np
f=ctypes.CDLL(blas).scipy_openblas_get_corename64_
f.restype=ctypes.c_char_p
print(sys.argv[1],f(),[k for k,v in np._core._multiarray_umath.__cpu_features__.items() if v and '512' in k],flush=True)
bench=Path(json.loads((r/'benchmark/benchmark.json').read_text())['folder'])/'n8_probe-full-regular'
for p in [bench]+[r/f'pilot_first/pilot_N{n}_g1p0_theta13p76_gaussian/chain-0' for n in [8,12]]:
 meta=json.loads((p/'input.json').read_text())
 cfg=meta['config']
 h=hashlib.sha256(config.encode(cfg,config.tensors(cfg))[0]).hexdigest()
 print(p.parent.name,h==meta['input_sha256'],h[:10],meta['input_sha256'][:10],flush=True)
out=Path.cwd()/('probe-'+os.environ['SLURM_JOB_ID']+'-'+sys.argv[1])
out.mkdir()
subprocess.run([b/'build/dqcp_cpu',bench/'input.bin',out,blas,uuid.uuid4().hex,archive.digest(bench/'input.bin')],check=True,stdout=subprocess.DEVNULL)
a,d=[archive.generation(p)[1] for p in (out,bench)]
print('different',len(a),[k for k in a if a[k].tobytes()!=d[k].tobytes()],flush=True)
