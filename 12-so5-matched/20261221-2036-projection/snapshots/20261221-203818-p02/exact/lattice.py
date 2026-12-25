"""Reference at the identical Gaussian-averaged time step and symmetric cuts.
Never used to create MC weights/inputs, select operators, or fit windows."""
import json
from pathlib import Path
import sys,time,resource
import numpy as np
from basis import sector,contact,current,trial,pair_coefficients
from transfer.discrete import make_step


def system(n):
    src,i,z=sector(n,n,n)
    dest,ii,zz=sector(n,n+1,n-1)
    h,ops=contact(n,src,tuple(range(0,n,2)))
    qs=[current(n,src,dest,m) for m in (-1,0,1)]
    return src,i,z,ii,zz,h,ops,qs


def outer(n,mid,dt,js,source=None):
    src,i,z,ii,zz,h,ops,qs=system(n) if source is None else source
    step=make_step(n,n,n,dt)
    v=np.zeros((1,z),complex)
    v[0,i]=trial(n,src)
    hist={}
    scale=np.exp(-dt*2*(2*n-1))
    for k in range(mid+1):
        if mid-k in js: hist[mid-k]=v[0,i].copy()
        if k<mid: v=step(v)*scale
    norm=np.linalg.norm(hist[0])
    if not (norm>0 and np.isfinite(norm)): raise RuntimeError("zero projection")
    z0=hist[0]/norm
    h0=np.vdot(z0,h@z0)
    if abs(h0.imag)>1e-9: raise RuntimeError("midpoint")
    return np.stack([hist[j]/norm for j in js]),h0.real


def one_cut(n,dt,j,w,v,source):
    src,i,z,ii,zz,h,ops,qs=source
    def evolve(group,mapping,size,p):
        x=np.zeros((len(group),size),complex)
        x[:,mapping]=np.array([op@v for op in group])
        if j:
            step=make_step(n,n+p,n-p,dt)
            scale=np.exp(-dt*2*(2*n-1))
            for _ in range(j): x=step(x)*scale
        return x[:,mapping]
    x=evolve(ops,i,z,0)
    y=evolve(qs,ii,zz,1)
    a=x@w.conj()
    b=x.conj()@x.T
    u=x-a[:,None]*w
    c=u.conj()@u.T
    err=np.max(abs(c-b+a.conj()[:,None]*a))
    if not (err<1.e-10 and np.linalg.eigvalsh(c).min()>-1e-10):
        raise RuntimeError("connected projection")
    jm=np.sum(abs(y)**2,axis=1)
    return dict(one=a,late=a.conj(),two=b,conn=c,j=jm.mean(),jm=jm,proj_error=err)


def test_small():
    from validation import fock,singlet_ed
    from transfer.check_discrete import check_discrete
    diagnostics=check_discrete()
    if not diagnostics["passed"]:raise RuntimeError("reference slice check")
    for n in (2,3):
        source=system(n)
        src,i,z,ii,zz,h,ops,qs=source
        full,oo=fock.contact(n,(n,n),1.)
        e=[np.max(abs((x-y[i,:][:,i]).toarray())) for x,y in zip([h]+ops,[full]+oo)]
        for m,op in zip((-1,0,1),qs):
            y=next(mat for l,M,mat in fock.projected(n) if l==1 and M==m)
            ref=fock.bilinear(n,(n,n),np.kron(y,np.eye(2)),0,1)[ii,:][:,i]
            e.append(np.max(abs((op-ref).toarray())))
        dt=.04
        js=list(range(12))
        states,energy=outer(n,16,dt,js,source)
        data=[one_cut(n,dt,j,states[0],states[j],source) for j in js]
        ref=singlet_ed.reference(n,32,dt)["discrete"]
        e.extend([abs(energy-ref["energy"]),np.max(abs(np.array([x["one"] for x in data])-ref["one"][16:4:-1])),
                  np.max(abs(np.array([x["conn"] for x in data])-ref["connected"][:12])),
                  np.max(abs(np.array([x["two"] for x in data])-ref["two"][:12]))])
        if not np.isfinite(e).all() or max(e)>1e-9: raise RuntimeError("independent oracle mismatch")
        diagnostics[f"n{n}_matrix_max"]=float(max(e))
    return diagnostics


def run(root,action):
    t=time.monotonic()
    n=5; dt=.04
    js=list(range(12))
    if action=="test":
        result=test_small()
        (root/"small.json").write_text(json.dumps(result,allow_nan=False))
    elif action=="outer":
        v,e=outer(n,100,dt,js)
        np.savez(root/"outer.npz",states=v,energy=e)
    elif action=="merge":
        with np.load(root/"outer.npz") as f: energy=f["energy"]
        cuts=[]
        for j in js:
            with np.load(root/f"cut{j}.npz") as f: cuts.append(dict(f))
        merged={k:np.stack([x[k] for x in cuts]) for k in cuts[0]}
        if any(not np.isfinite(a).all() for a in merged.values()):raise RuntimeError("nonfinite")
        np.savez(root/"curve200.npz",energy=energy,**merged)
    else:
        j=int(action)
        with np.load(root/"outer.npz") as f: states=f["states"]
        np.savez(root/f"cut{j}.npz",**one_cut(n,dt,j,states[0],states[j],system(n)))
    rec=dict(wall_s=time.monotonic()-t,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    (root/(action+".status")).write_text(json.dumps(rec))


if __name__=="__main__": run(Path(sys.argv[1]),sys.argv[2])
