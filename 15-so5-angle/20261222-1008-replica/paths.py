"""No reference inputs. Evaluate full signed Wick terms, including after midpoint exchange."""
import json, ctypes as ct, os, time, sys, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from frontend import archive,analysis
import tasks
read=lambda path:json.loads(Path(path).read_text())
spec=read(Path(__file__).with_name('design.json'))
old=Path(spec['base'])
binary=old/'pqham/v04/build/combined'
blas=Path(os.environ['BLAS_FILE'])
train=old/'pq01'
def require(ok,label):
    if not ok: raise ValueError(label)
def save(path,d):
    with Path(path).open('x') as f: json.dump(d,f,allow_nan=False,sort_keys=True)
def verify(a,b,label):
    r=float(np.max(np.abs(a-b)/np.maximum(1,np.maximum(np.abs(a),np.abs(b)))))
    require(r<2e-8,label)
    return r
def operators():
    # V0,V2,V4,D0,D1,D2,D3,D4. Last column is the one-body constant.
    L=np.arange(4,-1,-1)
    x=(L*(L+1)-12)/2
    q=np.stack([np.ones(5),x/6,(x*x+x/2-12)/21])
    Q=np.column_stack([8*q[:,::2],q*np.array([-3,1,-3,1,-3]),np.full(3,50.)])
    b=np.array([1.,2/3,2/7])
    return np.array([[.5,-.5,0],[1/3,-.5,1/6]])@(b[:,None]*Q)

class Kernel:
    def __init__(self,inp):
        k=ct.CDLL(os.environ['LIB_FILE'])
        k.last_error.restype=ct.c_char_p
        self.k=k
        self.check(k.begin_case(os.fsencode(inp),os.fsencode(blas)))
    def check(self,rc):
        if rc: raise ValueError(self.k.last_error().decode())
    def layer(self,x):
        a=np.empty((1,200,10,10),complex)
        require(x.shape==(200,360) and x.dtype==np.float64 and x.flags.c_contiguous,'prior fields')
        self.check(self.k.old_layer(ct.c_void_p(x.ctypes.data),ct.c_void_p(a.ctypes.data)))
        return a
    def measure(self,L,G=None):
        m=len(L)
        require(L.flags.c_contiguous and L.dtype==complex and L.shape==(m,200,10,10),'L')
        if G is not None: require(G.flags.c_contiguous and G.dtype==complex and G.shape==(m,12,4,10,10),'G')
        a=np.empty((m,12,8),complex); b=np.empty_like(a)
        M=np.empty((m,12,8,8),complex); w=np.empty((m,2))
        self.check(self.k.batch(m,1 if G is None else 2,*[
             None if t is None else ct.c_void_p(t.ctypes.data) for t in (L,G,w,a,b,M)]))
        require(all(np.isfinite(t).all() for t in [w,a,b,M]) and np.all(w[:,1]>0),'nonfinite kernel')
        return dict(a=a,b=b,M=M,w=w[:,1],log=w[:,0])
def invariants(d):
    return max(
        verify(d['a'][:,:,3:].sum(-1),90,'number a'),verify(d['b'][:,:,3:].sum(-1),90,'number b'),
        verify(d['M'][:,:,:,3:].sum(-1),90*d['b'],'number cols'),
        verify(d['M'][:,:,3:,:].sum(-2),90*d['a'],'number rows'))
def compare(d,raw,ix):
    a=raw['singlet_one'][ix]
    return max(invariants(d), verify(d['a'][:,:,:3],a[:,11-np.arange(12)],'early'),
             verify(d['b'][:,:,:3],a[:,11+np.arange(12)],'late'),
             verify(d['M'][:,:,:3,:3],raw['singlet_two'][ix],'ordered V'),
             verify(d['a'][:,0,3]-d['a'][:,0,0],raw['energy'][ix],'energy'),
             verify(d['log'],raw['target'][1025::2][ix],'log W'),
             verify(d['w'],raw['weight'][ix],'bridge r'))
def read_archive(base,i,reg):
    p=base/'chains'/str(i); r,d=archive.generation(p)
    t=reg[str(i)]
    require(r['sweep']==1600 and r['measurements']==288 and r['run_id']==t['run_id'] and
            t['input_sha256']==r['input_sha256']==archive.digest(p/'input.bin') and
            r['blas_sha256']==archive.digest(blas) and d['weight'].shape==(288,) and
            d['field_sha256'][-1].tobytes()==hashlib.sha256(d['fields'].tobytes()).digest(),'trace provenance')
    return p,d
def crossed(L,R,k):
    x=L.copy(); y=R.copy()
    x[:,100:]=R[:,100:]; y[:,100:]=L[:,100:]
    return k.measure(x),k.measure(y)
def pilot(out,full):
    lock=read(train/'inputs.json')
    k=Kernel(train/'chains/0/input.bin')
    ids=list(range(64)) if full else [0,32]
    errors=[]; mid=[]; ls=[]; sig=[]
    for i in ids:
        p,raw=read_archive(train,i,lock)
        L=k.layer(raw['fields'])
        o=k.measure(L)
        errors.append(compare(o,raw,slice(-1,None)))
        mid.append([o['w'][0],*o['a'][0,0].real])
        sig.append(raw['field_sha256'][-1].tobytes().hex())
        if i in (0,32): ls.append(L)
    require(len(set(sig))==len(sig),'old sample collision')
    if not full:
        a,b=crossed(*ls,k)
        errors.extend([invariants(a),invariants(b)])
        p,raw=read_archive(train,0,lock)
        errors.append(compare(k.measure(raw['layers'][-1:],raw['greens'][-1:]),raw,slice(-1,None)))
    else:
        m=np.asarray(mid); weights=m[:,0]; vec=operators()
        s=m[:,1:]@vec[:,:8].T+vec[:,8]
        totals=(weights[:,None]*s).sum(0)
        require(abs(totals[0])>1e-12 and np.isfinite(totals).all(),'undefined frozen c')
        z=totals-weights[:,None]*s
        np.savez(out/'trained.npz',c=totals[1]/totals[0],c_loo=z[:,1]/z[:,0],
                 vec=vec,mid=m,fields=sig)
    save(out/'quality.json',dict(passed=True,n=len(ids),max_error=max(errors),swap_check=not full))
def prepare(out):
    oldplan=read(old/'p03/plan.json')
    require(archive.digest(old/'p03/plan.json')==spec['prior'] and
            archive.digest(binary)==spec['test']['solversha'],'prior or sampler changed')
    cfg=oldplan['mc']
    cfg.update({k:spec['test'][k] for k in ('root_seed','task_id','trace')})
    plan=dict(mc=cfg,trace2_chains=list(range(64)),chains=64,experiment=spec['id'])
    require(all(cfg[k]==spec['test'][k] for k in ['warmup','block_length','measure_every']),'statistics')
    save(out/'plan.json',plan)
    (out/'chains').mkdir()
    tasks.create(plan,out)
    regs=read(out/'inputs.json')
    previous={v['seed_hash'] for base in (train,old/'score/fresh01') for v in read(base/'inputs.json').values()}
    require(len(regs)==64 and not previous.intersection(v['seed_hash'] for v in regs.values()),'overlap')
    save(out/'quality.json',dict(passed=True,chains=len(regs)))
def one_pair(i):
    os.sched_setaffinity(0,{cpus[i//5]})
    t0=time.monotonic(); items=[]; provenance=[]; layers=[]; err=[]; series=[]
    dst=out/f'p{i:02}'; dst.mkdir()
    k=Kernel(sample/'chains/0/input.bin')
    for j in (i,i+32):
        p,raw=read_archive(sample,j,registered)
        r,d=analysis._load(p)[:2]
        receipt=read(p/'logs'/(d['attempt']+'.json'))
        require(r['config']==registered[str(j)]['cfg'] and d['binary_sha256']==spec['test']['solversha']
              and len(list((p/'logs').glob('*.json')))==1 and receipt['status']=='COMPLETE'
              and receipt['solver']['resumed']==0 and receipt['solver']['measurements']==288 and
              receipt['exit_code']==0 and not (p/'failure_dumps').exists(),'production provenance')
        provenance.append({key:receipt[key] for key in ('node','start','end','wall_s','max_rss_kib',
                      'user_s','sys_s','slurm','run_id')})
        x=k.measure(raw['layers'],raw['greens'])
        err.append(compare(x,raw,slice(None)))
        layers.append(raw['layers']); items.append(x)
        series.append((raw['field_sha256'],raw['accept']))
        del raw
    t1=time.monotonic()
    np.savez(dst/'paths.npz',**{key:np.stack([i[key] for i in items]) for key in items[0]},
             ids=[i,i+32],fields=np.stack([a[0] for a in series]),accept=np.stack([a[1] for a in series]))
    save(dst/'checked.json',dict(passed=True,ids=[i,i+32],max_error=max(err),elapsed_s=t1-t0,provenance=provenance))
    return i
def swap_pair(i):
    os.sched_setaffinity(0,{cpus[i//5]})
    t0=time.monotonic()
    dst=out/f'p{i:02}'; dst.mkdir()
    k=Kernel(sample/'chains/0/input.bin')
    layers=[read_archive(sample,j,registered)[1]['layers'] for j in (i,i+32)]
    items=crossed(*layers,k)
    err=max(map(invariants,items))
    np.savez(dst/'swap.npz',**{key:np.stack([a[key] for a in items]) for key in items[0]},ids=[i,i+32])
    save(dst/'checked.json',dict(passed=True,ids=[i,i+32],max_error=err,elapsed_s=time.monotonic()-t0))
    return i
if __name__=='__main__':
    mode=sys.argv[1]; out=Path(sys.argv[2])
    if mode in ('pilot','train'): pilot(out,mode=='train')
    elif mode=='prepare': prepare(out)
    elif mode in ('paths','swap'):
        sample=Path(sys.argv[3]); part=int(sys.argv[4])
        cpus=sorted(os.sched_getaffinity(0))
        registered=read(sample/'inputs.json')
        ids=list(range(part,32,5))
        require(len(cpus)>=len(ids),'CPU assignment')
        with ProcessPoolExecutor(len(ids)) as pool:
            require(list(pool.map(one_pair if mode=='paths' else swap_pair,ids))==ids,'partial partition')
        save(out/'complete.json',dict(passed=True,pairs=ids,mode=mode,job=os.environ['SLURM_JOB_ID']))
    else: raise ValueError(mode)
