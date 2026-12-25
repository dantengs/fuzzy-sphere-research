"""Local audit of frozen inputs, stream identities, replayed matrices and block sums."""
import io,tarfile,json,sys,hashlib
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parents[1]/'dqcp_standalone'))
from frontend import archive,rng
def require(ok,name):
    if not ok: raise ValueError(name)
def hashes(txt):
    return {line.split()[1]:line.split()[0] for line in txt.splitlines() if line}
def ident(a):
    return archive.identity([a.dtype.str,a.shape,hashlib.sha256(a.tobytes()).hexdigest()])
def verify(n,full=True):
    plan=json.loads((D/f'n{n}.json').read_text())
    cfg=plan['config']
    frozen=hashes((D/'initial.sha256').read_text()+(D/'analysis.sha256').read_text())
    with tarfile.open(D/'inputs.tgz') as tar:
        frozen.update(hashes(tar.extractfile('runtime.sha256').read().decode()))
        table=f'n{n}/static.npz'
        payload=tar.extractfile(table).read()
    require(hashlib.sha256(payload).hexdigest()==frozen[table],'tables')
    with np.load(io.BytesIO(payload),allow_pickle=False) as z:
        tables={k:ident(z[k]) for k in z}
    for path in (f'n{n}.json','work.py','batch.sh','probe.py','collect.py'):
        require(archive.digest(D/path)==frozen[path],path)
    signatures=dict(solver=frozen['bin/dqcp_cpu'],spot=frozen['bin/dqcp_cpu_spot'],
                    fields=frozen['bin/dqcp_cpu_fields'],blas=next(v for k,v in frozen.items() if 'openblas' in k))
    count=plan['train']+plan['test']
    if full and n==12:
        frozen.update(hashes((D/'collect12.sha256').read_text()))
        require(archive.digest(D/'collect12.py')==frozen['collect12.py'],'collect12.py')
    def load(stem):
        collector='collect12.py' if n==12 and stem=='new' else 'collect.py'
        path=D/f'{stem}{n}.npz'
        info=json.loads(path.with_suffix('.json').read_text())
        require(info['n']==n and info['version']=='c6777ab' and info['count']==count and
                info['study']==plan and info['script']==frozen[collector] and
                info['signatures']==signatures and archive.digest(path)==info['sha256'],stem)
        with np.load(path,allow_pickle=False) as z: return info,dict(z)
    info,base=load('base')
    require(np.array_equal(base['id'],np.arange(count)),'IDs')
    for k in ('streams','run','trajectory','checkpoint'):
        require(len(set(base[k]))==count,k)
    for k in range(count):
        require(base['streams'][k]==ident(rng.initial_state(cfg['root_seed'],cfg['task_id'],k)),'RNG')
        require(base['trajectory'][k]==hashlib.sha256(base['field_sha256'][k].tobytes()).hexdigest(),'trajectory')
    hashes_set={r.tobytes() for r in base['field_sha256'].reshape(-1,32)}
    require(len(hashes_set)==count*360,'duplicate measured fields')
    result=dict(n=n,chains=count,fields=len(hashes_set),solver_sha256=signatures['solver'],
                native_sha256=info['sha256'],config_sha256=frozen[f'n{n}.json'])
    if full:
        info,d=load('new')
        for key in base:
            require(np.array_equal(base[key],d[key]),'different '+key)
        if n==12:
            ref=d['fsum_w2']
            err=np.maximum(abs(ref-d['probe_w2']),abs(ref-base['w2']))/ref
            require(np.isfinite(err).all() and err.max()<=64*np.finfo(float).eps,'w2')
            result.update(w2_max_rel=float(err.max()),w2_different=int((d['probe_w2']!=base['w2']).sum()))
        spec=info['spec']
        require(spec['tables']==tables and spec['pairs']==cfg['pairs'] and
                spec['config']=={k:v for k,v in cfg.items() if k not in ('root_seed','task_id','chain_id')}
                and spec['solver']==signatures['solver'] and spec['library']==signatures['blas']
                and spec['tools']=={k:signatures[k] for k in ('fields','spot','blas')},'replay plan')
        with tarfile.open(D/'c6777ab.tar.gz') as tar:
            for key,sha in spec['runtime']['frontend'].items():
                require(hashlib.sha256(tar.extractfile('frontend/'+key).read()).hexdigest()==sha,key)
        errors={k[6:]:float(v.max()) for k,v in d.items() if k.startswith('error_')}
        require(max(errors.values())<=1.e-9 and len(set(d['pin']))==count,'replay checks')
        diff={}
        for k in ('phi_perp','dJ','tensor_T','dT'):
            a,b=d[k][:,:,:,0,0],base['native_'+k]
            diff[k]=float((abs(a-b)/np.maximum(1.,np.maximum(abs(a),abs(b)))).max())
            require(diff[k]<=1.e-9,k)
        result.update(checked_00=diff,replay_errors=errors,promotions=int(d['promotions'].sum()),
                      sha256=info['sha256'],probe_wall=np.percentile(d['probe_time'],[0,50,100]).tolist())
    (D/f'checked{n}{"-base" if not full else ""}.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('verified',n,count,len(hashes_set),full)
    return result

if __name__=='__main__':
    verify(int(sys.argv[1]),'--base' not in sys.argv)
