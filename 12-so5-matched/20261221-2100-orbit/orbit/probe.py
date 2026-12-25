from pathlib import Path
import numpy as np
import sys,subprocess,os,json,time
from frontend import archive

def evaluate(exe,run,blas,x,g,block):
    start=time.monotonic()
    data=subprocess.check_output([str(exe),str(run/"input.bin"),str(blas),str(g),str(block),str(len(x))],
                                  input=x.tobytes())
    table=np.frombuffer(data,dtype="<f8").reshape(len(x),g,-1)
    cfg=json.loads((run/"input.json").read_text())["config"]
    p=len(cfg["pairs"]); r=len(cfg["relatives"]);u=2*p-1
    packed=table[:,:,5:].copy().view("<c16")
    if packed.shape[-1]!=1+u*r+p*r*r+8*p or not np.isfinite(table).all():raise RuntimeError("invalid output")
    raw=dict(target=table[...,0],log0=table[...,1],condition=table[...,2],spread=table[...,3],dd=table[...,4])
    i=0
    for k,shape in [("energy",()),("singlet_one",(u,r)),("singlet_two",(p,r,r)),("spin",(p,8))]:
        size=int(np.prod(shape));raw[k]=packed[...,i:i+size].reshape((len(x),g)+shape)
        i+=size
    return raw,time.monotonic()-start

def sums(raw):
    log0=raw["log0"];target=raw["target"]
    den=np.logaddexp.reduce(target,axis=1)
    physical=np.logaddexp.reduce(log0,axis=1)
    p=np.exp(log0-physical[:,None])
    return dict(weight=np.exp(physical-den),
                **{k:np.einsum("ij,ij...->i...",p,raw[k]) for k in ("energy","singlet_one","singlet_two","spin")})

def peak(a,b):
    return float(np.max(abs(a-b)/(1+np.maximum(abs(a),abs(b)))))

def probe(exe,root,out,blas,sel):
    with np.load(root/f"geom01/w{sel}.npz") as a:
        x=a["fields"][None]
        run=Path(str(a["run"]));target=a["total"];physical=a["physical"]
    raw,t1=evaluate(exe,run,blas,x,200,6)
    ref,t2=evaluate(exe,run,blas,x,200,1)
    alt,t3=evaluate(exe,run,blas,np.roll(x,-17,axis=1),200,6)
    e=dict(weight=np.max(abs(raw["target"][0]-target)),log0=np.max(abs(raw["log0"][0]-physical)))
    fixed=sums(raw);shift=sums(alt)
    for k in ("energy","singlet_one","singlet_two","spin"):
        e[k]=peak(raw[k],ref[k])
        e["rotation_"+k]=peak(fixed[k],shift[k])
    e["rotation_ratio"]=peak(fixed["weight"],shift["weight"])
    a=np.exp(target-np.logaddexp.reduce(target))
    values=raw["singlet_two"][0]*np.exp(physical-target)[:,None,None,None]
    e["conditional_identity"]=peak(np.einsum("i,ijkm->jkm",a,values),fixed["weight"][0]*fixed["singlet_two"][0])
    res=dict(errors=e,passed=bool(max(e.values())<2e-8),blocked_s=t1,unblocked_s=t2,promotions=int(raw["dd"].sum()),
             max_condition=raw["condition"].max())
    (out/f"probe{sel}.json").write_text(json.dumps(res,allow_nan=False))
    np.savez(out/f"probe{sel}.npz",**raw)

if __name__=="__main__":
    probe(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4],int(sys.argv[5]))
