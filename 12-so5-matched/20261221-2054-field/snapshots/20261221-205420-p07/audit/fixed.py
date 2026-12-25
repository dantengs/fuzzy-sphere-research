"""Fixed-field comparison against explicit Fock insertions on a tiny selection.
Reconstruct selected fields by the recorded transitions. No new observations."""
import sys, json, tempfile, subprocess, hashlib
from pathlib import Path
from itertools import combinations
import numpy as np
from frontend import archive
from validation import path
from exact.basis import contact,current
from sampler import verify,log_prob,paths

def decide(trace,which):
    w=trace["weight"]
    def mean(v):return np.sum(w*v)/np.sum(w)
    def ic(t,idx):
        a=trace["one"][:,:,t,idx];b=trace["late"][:,:,t,idx]
        d=trace["two"][:,:,t,idx,idx]-mean(a)*b-mean(b)*a
        return abs(w*(d-mean(d)).real)
    def peak(v):
        return tuple(map(int,np.unravel_index(v.argmax(),v.shape)))
    if which==0:return 0,287
    if which==1:return peak(ic(10,0))
    if which==2:return peak(ic(6,1))
    if which==3:
        x=trace["j"][:,:,11]
        return peak(abs(w*(x-mean(x)).real))
    if which==4:
        a=ic(10,1)[19]+ic(10,2)[19]
        return 19,int(a.argmax())
    raise ValueError("not a registered path")

def states(nu,nd):
    def masks(n):
        return np.array([sum(1<<a for a in ix) for ix in combinations(range(10),n)])
    return (masks(nu)[:,None] | (masks(nd)[None,:]<<10)).ravel()

def slater(layers):
    dets=[]
    ii=np.array(list(combinations(range(10),5)))
    for spin in range(2):
        q=np.eye(10)[:,spin::2]
        for b in layers:q=np.linalg.qr(b@q)[0]
        dets.append(np.linalg.det(q[ii]))
    return np.outer(*dets).ravel()

def transfer(x,B,spin):
    left=path.exterior(B,5+spin)
    right=left if not spin else path.exterior(B,5-spin)
    return (left@x.reshape(len(x),len(left),len(right))@right.T).reshape(len(x),-1)

def insert(B):
    src=states(5,5);dst=states(6,4)
    h,o=contact(5,src,(0,2,4))
    qs=[current(5,src,dst,m) for m in (-1,0,1)]
    rows=[]
    for j in range(12):
        a=100-j;b=100+j
        r=slater(B[:a])
        ell=slater(B[b:][::-1].conj().transpose(0,2,1)).conj()
        buf=np.stack([r]+[v@r for v in o])
        jq=np.stack([q@r for q in qs])
        for start in range(a,b,6):
            middle=path.segment(B,start,min(start+6,b))
            buf=transfer(buf,middle,0)
            jq=transfer(jq,middle,1)
        left=np.stack([ell]+[v@ell for v in o])
        raw=left@buf.T
        denom=raw[0,0]
        rr=raw/denom
        curr=np.einsum("ka,ka->k",np.stack([q@ell for q in qs]),jq)/denom
        if j==0:energy=ell@(h@r)/denom
        rows.append(dict(one=rr[0,1:],late=rr[1:,0],two=rr[1:,1:],j=curr.mean(),jm=curr))
    return dict(energy=energy,**{k:np.stack([v[k] for v in rows]) for k in rows[0]})

def error(a,b):
    if np.shape(a)!=np.shape(b) or not np.isfinite(a).all():raise ValueError("invalid shape or value")
    return float(np.max(abs(a-b)/np.maximum(1.,np.maximum(abs(a),abs(b)))))

def check(root,out,which):
    with np.load(root/"mc01/trace.npz") as f:chain,t=decide(dict(f),which)
    folder=root/"pq01/chains"/str(chain)
    receipt,data=archive.generation(folder)
    source=json.loads((root/"mc01/meta.json").read_text())["resources"][chain]["source"]
    if source["checkpoint_sha256"]!=receipt["sha256"]:raise RuntimeError("changed source")
    with tempfile.TemporaryDirectory() as w:
        history={k:data[k] for k in ("accepted","collective_accept","slice_steps","collective_step","rng_words","field_sha256")}
        idx=np.arange(max(0,t-1),t+1,dtype="<i4")
        archive.atomic(Path(w)/"history",archive.pack(dict(history,indices=idx)))
        work=subprocess.check_output([root/"audit_fields",folder/"input.bin",Path(w)/"history","--stdout","-"])
        x=np.frombuffer(work,"<f8").reshape(len(idx),200,-1).copy()
    if hashlib.sha256(x[-1].tobytes()).digest()!=data["field_sha256"][t].tobytes():raise RuntimeError("field hash")
    diagnostics=verify(data,x[0],t,x[-1])
    y=paths(x[-1])
    target,weight=log_prob(y)
    steps=y[:,0]
    e=dict(logw=abs(target-data["target"][1025+2*t]),weight=abs(weight-data["weight"][t]))
    if "layers" in data:e["layers"]=error(steps,data["layers"][t])
    direct=insert(steps)
    old=dict(one=data["singlet_one"][t,11::-1],late=data["singlet_one"][t,11:],
             two=data["singlet_two"][t],j=data["spin"][t,:,3],jm=data["components"][t,:,9:12],energy=data["energy"][t])
    for k,v in direct.items():e[k]=error(v,old[k])
    report=dict(chain=chain,measurement=t,sha256=hashlib.sha256(x[-1].tobytes()).hexdigest(),weight=weight,
                condition=data["condition"][t],sweeps=diagnostics,errors=e,
                passed=max([diagnostics.get("target_err",0.)]+list(e.values()))<2e-8)
    with (out/f"r{which}.json").open("x") as f:json.dump(report,f,allow_nan=False,indent=2,default=lambda v:v.tolist())

if __name__=="__main__":check(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
