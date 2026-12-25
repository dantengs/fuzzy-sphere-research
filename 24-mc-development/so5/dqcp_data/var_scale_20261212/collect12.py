"""Require full coverage in chain-ID order, check solver and replay pins."""
from pathlib import Path
import hashlib, json, sys, os, math
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from frontend import archive, analysis, config, operators, protocol, remeasure
from probe import read
from work import R,n,plan,cfg,folder,exe,blas,frozen

full=sys.argv[2]=='full'
count=plan['test']+plan['train']
signatures={name:archive.digest(path) for name,path in
            [('solver',exe),('blas',blas),('spot',str(exe)+'_spot'),('fields',str(exe)+'_fields')]}
expected_cfg=archive.digest(R/f'n{n}.json')
def one(k):
    src=folder/f'chain-{k:04}'
    meta,chain,blocks,series=analysis._load(src)
    c,reg=frozen(k)
    if meta['config']!=c or meta['input_sha256']!=reg[1] or chain['chain_id']!=k:
        raise ValueError('input mismatch')
    record=protocol.load(src/'logs'/(chain['attempt']+'.json'))
    if record['status']!='COMPLETE' or record['config_sha256']!=expected_cfg or record['exit_code']!=0:
        raise ValueError('solver status')
    if chain['binary_sha256']!=signatures['solver'] or chain['blas_sha256']!=signatures['blas']:
        raise ValueError('solver mismatch')
    fields=series['field_sha256']
    trajectory=hashlib.sha256(fields.tobytes()).hexdigest()
    row=dict(id=k,streams=meta['arrays']['rng_state'],run=chain['run_id'],trajectory=trajectory,
             checkpoint=chain['checkpoint_sha256'],wall=record['wall_s'],cpu=record['user_s']+record['sys_s'],
             node=record['node'],job=record['slurm']['JOB_ID'],start=record['start'],end=record['end'],
             field_sha256=fields,accept=series['accept'].mean(),w2=np.dot(series['weight'],series['weight']))
    for key in ('energy','m2','weight'):
        row[key]=np.array([blocks[b][key] for b in analysis.BLOCKS]).reshape(3)
    for j,(name,_) in enumerate(operators.widths(n)):
        spin=np.stack([blocks[b]['spin'][:,j] for b in analysis.BLOCKS]).reshape(3,-1,4)
        row['native_'+name]=spin.mean(axis=2)
    if not full:
        return row,None
    dest=folder/f'probe-{k:04}'
    info,data=read(dest)
    spec=info['spec']
    if (chain!=info['chain'] or row['streams']!=info['stream'] or trajectory!=info['trajectory']
            or info['measurements']!=360 or spec['pairs']!=c['pairs'] or spec['shift']!=0
            or spec['promote'] or spec['tools']!={f:signatures[f] for f in ('fields','spot','blas')}
            or spec['config']!={a:b for a,b in c.items() if a not in analysis.STREAM}
            or max(info['errors'].values())>1.e-9):
        raise ValueError('probe mismatch')
    for key,a in data.items():
        # Only the diagnostic w^T w is computed on two BLAS targets. Compare
        # both reductions to an independently, accurately summed reference.
        if key=='w2':
            ref=math.fsum(float(w)**2 for w in series['weight'])
            row['probe_w2']=float(a)
            row['fsum_w2']=ref
            if not max(abs(float(a)-ref),abs(row[key]-ref))<=64*np.finfo(float).eps*ref:
                raise ValueError('weight second moment differs from reference')
            continue
        if key in row and not np.array_equal(a,row[key]):
            raise ValueError(f'{key} differs from sampler')
        row[key]=a
    row.update(probe_job=info['job'],probe_node=info['node'],probe_time=info['elapsed_s'],
               promotions=info['promotions'],pin=(dest/'COMPLETE').read_text(),
               **{'error_'+key:a for key,a in info['errors'].items()})
    return row,spec

with ThreadPoolExecutor(3) as pool:
    rows,plans=zip(*pool.map(one,range(count)))
if any(set(r)!=set(rows[0]) for r in rows) or any(s!=plans[0] for s in plans):
    raise ValueError('mixed plans')
z={k:np.stack([r[k] for r in rows]) for k in rows[0]}
for key in ['streams','run','trajectory','checkpoint']:
    if len(set(z[key]))!=count:
        raise ValueError('duplicate '+key)
assert np.array_equal(z['id'],np.arange(count))
if any(v.dtype.kind in 'fc' and not np.isfinite(v).all() for v in z.values()):
    raise ValueError('nonfinite result')
prefix=('new' if full else 'base')+str(n)
path=R/(prefix+'.npz')
tmp=R/(prefix+'.part.npz')
np.savez_compressed(tmp,**z)
with np.load(tmp,allow_pickle=False) as a:
    for key,value in z.items():
        if not np.array_equal(a[key],value):
            raise ValueError('packaging')
os.replace(tmp,path)
archive.write_json(R/(prefix+'.json'),dict(n=n,count=count,spec=plans[0],study=plan,
                   signatures=signatures,sha256=archive.digest(path),script=archive.digest(__file__),
                   version='c6777ab',jobs=(R/'jobs.txt').read_text().splitlines()))
print(prefix,len(rows),archive.digest(path),flush=True)
