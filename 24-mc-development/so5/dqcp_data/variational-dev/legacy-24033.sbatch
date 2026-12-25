#!/bin/bash
#SBATCH -p normal
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --hint=nomultithread
#SBATCH --time=00:08:00
#SBATCH --mem=2G
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=/scratch/researcher/dqcp_independent_20261212.ZhqxWa/blindC-release/src
/scratch/researcher/venv_dqcp_v2/bin/python -B -u - <<'PY'
import os, subprocess, tempfile, json
import numpy as np
from pathlib import Path
from tests.legacy import rng_trace
from frontend.archive import digest,pack
from frontend.config import tensors
src=Path(os.environ['PYTHONPATH'])
exe=src.parent/'build/dqcp_cpu_fields'
print('Installed tools', digest(exe),digest(src/'tests/legacy.py'))
for root in sorted(Path('/scratch/researcher/dqcp_cpp_release_20261212.XqXSzC/releasecheck').glob('N*_r*/guarded')):
 print('Auditing',root.parent.name,digest(root/'timing.json'),digest(root/'execution.json'))
 info=json.loads((root/'timing.json').read_text())
 extra=json.loads((root/'execution.json').read_text())
 for k in ['trace','checkpoint','extra']:
  assert digest(root/(k+'.npz'))==(extra if k=='extra' else info)[k+'_sha256']
 with np.load(root/'trace.npz') as t,np.load(root/'checkpoint.npz') as c,np.load(root/'extra.npz') as e:
  ids=info['chain_ids']
  np.testing.assert_array_equal(c['chain_ids'],ids)
  l=info['slices']
  a=np.unpackbits(t['accepted_bits'],count=l,axis=-1)
  u=info['warmup']
  np.testing.assert_array_equal(c['series_accept'],a[u:].mean(axis=2).reshape(360,2,len(ids)).mean(axis=1).T)
  w=e['reweight'][u+1::2]
  np.testing.assert_array_equal(w.T,c['series_weight'])
  np.testing.assert_array_equal(e['slice_steps'][-1],c['final_step'])
  for steps in [t['collective_step'],e['slice_steps']]:
   assert np.all(steps[u-1:]==steps[-1])
  vals={k.replace('pair_','channel_'):t[k] for k in t.files if k.startswith('pair_')}
  vals.update(weight_numerator=np.ones_like(w),channel_energy=c['series_energy'].T,channel_m2=c['series_m2'].T,one_numerator=t['singlet_one_point'],late_one_numerator=t['singlet_one_point'],two_numerator=t['singlet_two_point'])
  for key,v in vals.items():
   sums=np.add.accumulate((w.reshape(w.shape+(1,)*(v.ndim-2))*v).reshape(3,120,*v.shape[1:]),axis=1)[:,-1]
   np.testing.assert_array_equal(sums,np.stack([c['B%d_'%b+key] for b in (1,2,3)]))
  print('Checked acceptance rates, steps, weights and blocks',len(vals))
  words,joint=rng_trace(info)
  np.testing.assert_array_equal(joint,e['rng_sha256'])
  print('RNG matched',len(joint))
  cfg=json.loads((src/'configs/n8.json').read_text())
  for j,cid in enumerate(ids):
   if j:
    words,_=rng_trace(dict(info,chain_ids=[cid]))
   cfg.update(n=info['n'],slices=l,task_id=info['task_id'],root_seed=info['seed'],chain_id=cid,warmup=u,pairs=[[0,l]])
   targets={k:int(c['worst_'+k+'_sweeps'][j])//2-1 for k in ['max_condition','max_cut_logdet_spread']}
   idx=sorted(set([359]+list(targets.values())))
   tr=dict(indices=np.array(idx,'i4'),accepted=a[:,j],rng_words=words,slice_steps=e['slice_steps'][:,j],collective_accept=e['collective_accept'][:,j].astype('u1'),collective_step=t['collective_step'][:,j])
   with tempfile.TemporaryDirectory(dir='.') as tmp:
    p,q,r=[Path(tmp)/f for f in ['input','history','fields']]
    p.write_bytes(pack(tensors(cfg)))
    q.write_bytes(pack(tr))
    subprocess.run([exe,p,q,r],check=True)
    out=np.fromfile(r,dtype='f8').reshape(len(idx),l,-1)
    assert out[-1].tobytes()==c['final_fields'][j].tobytes()
    for key,row in targets.items():
     assert out[idx.index(row)].tobytes()==c['worst_'+key+'_fields'][j].tobytes()
    print('Matched final and extremal fields',cid,targets)
print('DONE')
PY
