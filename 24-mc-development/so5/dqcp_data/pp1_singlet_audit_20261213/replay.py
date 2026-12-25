"""Targeted PP1 replay. Retain each observation, not just the largest one."""
from audit import *
from frontend import archive,analysis,remeasure
from tempfile import TemporaryDirectory
from concurrent.futures import ProcessPoolExecutor
import subprocess
tasks=[(8,271,0,6),(8,16,0,11),(8,26,6,16),(12,116,8,13)]
def dense(g,w):
    # Pair space up x down. Orbit/valley labels explicit, no partial orbital transform.
    b,a,gu,hu=g
    d=len(a); n=d//2
    z=np.diag([1.,-1.]*n)
    gd=z@hu.conj().T@z
    hd=z@gu.conj().T@z
    B=np.eye(d)-z@b.conj().T@z
    A=np.eye(d)-z@a.conj().T@z
    F=np.zeros((d,d,2*n-1))
    for i in range(d):
        for l in range(d):
            s=i//2+l//2
            if i%2!=l%2:
                F[i,l,s]=w[s,i//2]
    f=F.reshape(d*d,-1)
    Z=f@f.T
    V=Z.reshape(d,d,d,d)
    def lines(up,dn):
        return np.einsum('ijkl,lj->ik',V,dn),np.einsum('ijkl,ki->jl',V,up),np.trace(Z@np.kron(up,dn))
    u,v,y=lines(b,B)
    r,s,x=lines(a,A)
    return x,y,x*y+np.trace(u@gu@r@hu)+np.trace(v@gd@s@hd)+np.trace((f.T@np.kron(gu,gd)@f)@(f.T@np.kron(hu,hd)@f))
def worker(job):
    n,i,k,j=job
    root=Path(sys.argv[1]); out=Path(sys.argv[2]); tag=f'n{n}-{i:04d}'
    src=root/'runs'/tag
    meta,chain,blocks,_=analysis._load(src)
    cfg=meta['config']
    assert archive.digest(root/'plan.json')=='1a1e27a399868ff320bbe1a6815ee8d54d7ab9b7f639bdfd038f3e01740642e1'
    assert archive.digest(root/'seal.json')=='9c4e2f1c26ecd47a1343a48701722b28bb967658afc9655a827150d36afc0d0f'
    assert chain==json.loads((root/'seal.json').read_bytes())['chains'][str(n)][i]['chain']
    plan=json.loads((root/'plan.json').read_bytes())
    tools=[Path(plan['paths'][t]) for t in ('fields','spot','blas')]
    for path in tools:
        assert archive.digest(path) in plan['tools'].values()
    data=archive.generation(src)[1]
    inp=archive.read(src/'input.bin')
    report=dict(spec=dict(tools=plan['tools']),promotions=0,errors={})
    with TemporaryDirectory(dir='/dev/shm') as tmp:
        tmp=Path(tmp)
        work=tmp/'fields';work.mkdir()
        rows=[(row['singlet_one'],row['singlet_two']) for row in remeasure._reconstruct(src,data,cfg,inp,tools,False,report,work)]
        w=data['weight']
        for key,vals in zip(['singlet_one','singlet_two'],zip(*rows)):
            for a,name in enumerate(analysis.BLOCKS):
                sl=slice(96*a,96*(a+1))
                remeasure._compare(report['errors'],key,np.tensordot(w[sl],np.asarray(vals)[sl],axes=1),blocks[name][key])
        p,t=map(np.stack,zip(*rows))
        np.savez_compressed(out/(tag+'.npz'),weight=w,one=p,two=t)
        q=k//2
        totals=load(n,384)
        mu=totals['singlet_one'].sum((0,1))/totals['weight'].sum()
        late,early=mu[16+j,q],mu[16-j,q]
        c=totals['singlet_two'][:,:,j,q,q].sum()/totals['weight'].sum()-late*early
        impact=w*(t[:,j,q,q]-p[:,16+j,q]*early-p[:,16-j,q]*late+late*early-c)
        idx=int(abs(impact.real).argmax())
        trace=remeasure._history(src,data,cfg)
        trace['indices']=np.array([idx],'<i4')
        archive.atomic(tmp/'history',archive.pack(trace))
        subprocess.run([tools[0],src/'input.bin',tmp/'history',tmp/'actual'],check=True)
        field=np.fromfile(tmp/'actual',dtype='<f8').reshape(cfg['slices'],-1)
        assert hashlib.sha256(field.tobytes()).digest()==data['field_sha256'][idx].tobytes()
        a=cfg['warmup']+(idx+1)*cfg['measure_every']-1
        extra=dict(collective_accept=data['collective_accept'][a:a+1],weight_midpoint=archive.weight_midpoint(data)[a:a+1])
        fixed=tmp/'fixed'
        archive.atomic(fixed,archive.pack(dict(inp,fields=field,**extra)))
        subprocess.run([tools[1],fixed,tmp,tools[2],'--matrices','--promote'],check=True)
        receipt,r=archive.generation(tmp)
        assert receipt['input_sha256']==archive.digest(fixed) and r['dd'][0]
        assert receipt['binary_sha256']==plan['tools']['spot'] and receipt['blas_sha256']==plan['tools']['blas']
        remeasure._compare(report['errors'],'promoted_one',p[idx],r['singlet_one'])
        remeasure._compare(report['errors'],'promoted_two',t[idx],r['singlet_two'])
        for h in (0,j,16):
            for l in sorted({0,q}):
                ref=dense(r['greens'][h],inp['w_anti'][l])
                original=[p[idx,16-h,l],p[idx,16+h,l],t[idx,h,l,l]]
                remeasure._compare(report['errors'],'dense',ref,original)
        report.update(N=n,chain=i,k=k,j=j,idx=idx,weight=float(w[idx]),
                      impact=float(impact[idx].real),impact_sum=float(impact.sum().real),
                      weighted_shift=float(impact[idx].real/totals['weight'].sum()),
                      real_two=float(t[idx,j,q,q].real),hash=hashlib.sha256(field.tobytes()).hexdigest())
        with (out/(tag+'.json')).open('x') as dest: json.dump(report,dest,indent=2)
        return tag,report['errors']
if __name__=='__main__':
    Path(sys.argv[2]).mkdir(exist_ok=False)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for item in pool.map(worker,tasks): print(item,flush=True)
