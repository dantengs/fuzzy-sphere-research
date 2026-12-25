"""On a compute node only. Rebuild inputs and block sums, read original data only."""
from inventory import *
import os, math, traceback
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import numpy as np
from frontend import config, archive, rng
BLAS='/nfs/work/researcher/dqcp_independent_20261212.ZhqxWa/runtime/libscipy_openblas64_-99b71e71.so'
SOLVER='bfc7c5f49397f8648b236089e660215ed09b44b549770131984440f8dbd330ec'
@lru_cache(None)
def tables(n,relatives,theta0,geom):
    return config.static_tables(dict(n=n,relatives=list(relatives),bridge_theta0=theta0,bridge_geometry=geom))
def audit(name,v,i):
    p=Path(v['folder'])/name
    base=Path(v['base'])
    chain=p/('chain-'+str(i))
    cfg=dict(v['cfg'],chain_id=i)
    assert chain.resolve()==chain and cfg['trace']==1
    assert cfg['measure_every']==2 and cfg['block_length']==120 and cfg['warmup']==(1600 if base==P else 3200)
    total=cfg['warmup']+720
    assert digest(p.parent/'campaign.json')==v['campaign_sha256']
    meta=load(chain/'input.json')
    assert meta['config']==cfg and meta['versions']==config.VERSIONS
    static=tables(cfg['n'],tuple(cfg['relatives']),cfg['bridge_theta0'],cfg['bridge_geometry'])
    tensors=config.tensors(cfg,static)
    payload,problem,run,hashes=config.encode(cfg,tensors)
    assert payload==(chain/'input.bin').read_bytes() and hashes==meta['arrays']
    assert meta['problem_id']==problem and meta['run_id']==run
    assert meta['input_sha256']==sha256(payload).hexdigest()
    assert not archive.archive_markers(chain)
    rec,a=archive.generation(chain)
    assert all(rec[k]==meta[k] for k in ('problem_id','run_id','input_sha256'))
    assert rec['implementation']=='cpp17-chain/4' and rec['mode']=='full/-1/-1'
    assert rec['binary_sha256']==SOLVER and rec['blas_sha256']=='06d1367164dca94e0a521cbaafc3978a72ead32f0add6c4da9ecd2e093ea9a2b'
    assert rec['sweep']==total and rec['measurements']==360 and rec['schema']=='DQCP1'
    (logfile,)=(chain/'logs').glob('*.json')
    log=load(logfile)
    assert log['attempt_id']==rec['attempt']==logfile.stem and log['snapshot']==pins[base]
    assert log['config_sha256']==v['config_sha256'] and log['numpy']==meta['numpy']
    assert log['status']=='COMPLETE' and log['exit_code']==0
    assert log['cmd']==[str(base/'release/build/dqcp_cpu'),str(chain/'input.bin'),str(chain),BLAS,rec['attempt'],rec['input_sha256']]
    assert all(log[k]==rec[k] for k in ('run_id','problem_id','binary_sha256','blas_sha256'))
    assert log['solver']['sweeps']==total and log['solver']['measurements']==360 and log['solver']['stage']=='full'
    job=log['slurm']['JOB_ID']
    assert int(log['slurm']['ARRAY_TASK_ID'])==i
    worker=(p/'audit'/(job+'.log')).read_text()
    assert re.findall(r'(?m)^exit=(\d+)(?:\s|$)',worker)==['0']
    rows=re.findall(r'(?m)^JobId=(\d+)\s+ArrayJobId=(\d+)\s+ArrayTaskId=(\d+)(?:\s|$)',worker)
    assert rows.count((job,v['job'],str(i)))==1 and all(x[1]==v['job'] for x in rows)
    assert len({x[0] for x in rows})==len(rows)==len({x[2] for x in rows})
    assert all(0<=int(x[2])<16 for x in rows) and (len(rows)==1 or job==v['job'])
    assert worker.splitlines()[1]=='run '+pins[base]
    w=a['weight']
    assert w.shape==(360,) and ((w>0)&(w<=1)).all()
    assert np.array_equal(w,a['reweight'][cfg['warmup']+1::2])
    assert a['accepted'].shape==(total,cfg['slices']) and a['accepted'].max()<=1
    assert np.allclose(a['accepted'][-720:].reshape(360,-1).mean(axis=1),a['accept'],atol=2e-15,rtol=0)
    assert a['rng_words'].shape==(total,4) and np.array_equal(a['_rng'],a['rng_words'][-1])
    assert a['field_sha256'].shape==(360,32)
    assert sha256(a['fields'].tobytes()).digest()==a['field_sha256'][-1].tobytes()
    assert a['components'].shape==(360,144,22)
    assert np.array_equal(a['m2'],a['structure'][:,0])
    assert a['energy'].shape==a['m2'].shape==(360,)
    blocks={}
    for b in range(3):
        sl=slice(b*120,(b+1)*120)
        prefix='B%d_'%(b+1)
        assert a[prefix+'count'].item()==120
        assert abs(a[prefix+'weight'].item()-w[sl].sum())<=3e-13*w[sl].sum()
        blocks[prefix+'weight']=w[sl].sum()
        for k in ('energy','m2','spin','spin_one','structure','singlet_one','singlet_two'):
            x=a[k][sl].reshape(120,-1)*w[sl,None]
            value=x.sum(axis=0)
            saved=a[prefix+k]
            assert np.all(abs(value-saved.ravel())<=3e-13*abs(x).sum(axis=0)),(prefix,k)
            if k in ('energy','m2','spin','spin_one','structure'):
                blocks[prefix+k]=value.reshape(saved.shape)
    info=dict(group=name,chain=i,task_id=cfg['task_id'],root_seed=cfg['root_seed'],run_id=run,
              input_sha256=meta['input_sha256'],rng=tensors['rng_state'].tobytes().hex(),attempt=rec['attempt'],
              job=job,array_job=v['job'],node=log['node'],checkpoint=rec['sha256'],final_field=a['field_sha256'][-1].tobytes().hex(),
              energy_sha=sha256(a['energy'].tobytes()).hexdigest(),m2_sha=sha256(a['m2'].tobytes()).hexdigest(),
              decisions_sha=sha256(a['accepted'].tobytes()).hexdigest(),field_sequence=sha256(a['field_sha256'].tobytes()).hexdigest(),
              job_lines=len(rows),measured=360,dd=int(a['dd'].sum()),accept=float(a['accept'].mean()),resumed=log['solver']['resumed'],
              qr=float(a['qr_residual'].max()),projector=float(a['projector_residual'].max()),condition=float(a['condition'].max()))
    return info,blocks
def group(item):
    name,v=item
    res=[]
    for cid,st in sorted(v['states'].items(),key=lambda p:int(p[0])):
        if st!='COMPLETE':continue
        try: res.append(audit(name,v,int(cid)))
        except Exception:
            print(name,cid,traceback.format_exc(),flush=True)
    if res:
        np.savez_compressed(name+'.npz',ids=[row['chain'] for row,_ in res],
            **{k:np.stack([block[k] for _,block in res]) for k in res[0][1]})
    print(name,len(res),flush=True)
    return [row for row,_ in res]
if __name__=='__main__':
    assert __debug__ and config.IMPLEMENTATION_REVISION==4
    data=load(Path(sys.argv[1]))
    streams=set()
    todo=[]
    for name,v in data['groups'].items():
        cfg=v['cfg']
        for i in range(16):
            state=rng.initial_state(cfg['root_seed'],cfg['task_id'],i).tobytes()
            assert state not in streams
            streams.add(state)
        if 'COMPLETE' in v['states'].values():todo.append((name,v))
    assert len(streams)==5184
    n=sum(list(v['states'].values()).count('COMPLETE') for _,v in todo)
    with ProcessPoolExecutor(max_workers=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))) as pool:
        out=[x for group_rows in pool.map(group,todo) for x in group_rows]
    with open('chains.json','x') as f:json.dump(out,f,allow_nan=False)
    print('verified',len(out),'expected',n)
    assert len(out)==n
    for k in ('run_id','input_sha256','attempt','job','checkpoint','rng','final_field','field_sequence','decisions_sha','energy_sha','m2_sha'):
        assert len(set(row[k] for row in out))==len(out),k
    print('PASS',len(out),len(streams))
