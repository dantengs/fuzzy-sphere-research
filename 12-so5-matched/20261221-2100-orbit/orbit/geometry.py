"""Exact conditional-probability check on a finite group of cyclic time shifts.
Uses five already audited paths, no new Markov transitions."""
import numpy as np
import json,sys,tempfile,subprocess,hashlib
from pathlib import Path
from frontend import archive
from validation import path
def fields(root,case):
    check=json.loads((root/f"audit01/r{case}.json").read_text())
    folder=root/"pq01/chains"/str(check["chain"])
    t=check["measurement"]
    _,data=archive.generation(folder)
    with tempfile.TemporaryDirectory() as w:
        hist={k:data[k] for k in ("accepted","collective_accept","slice_steps","collective_step","rng_words","field_sha256")}
        archive.atomic(Path(w)/"history",archive.pack(dict(hist,indices=np.array([t],"<i4"))))
        x=subprocess.check_output([root/"audit_fields",folder/"input.bin",Path(w)/"history","--stdout","-"])
    if hashlib.sha256(x).hexdigest()!=check["sha256"]:raise RuntimeError("wrong selection")
    return np.frombuffer(x,"<f8").reshape(200,-1),folder,data["target"][1025+t*2],data["weight"][t]

def weights(b,start=0):
    n=b.shape[-1]//2;m=len(b)//2
    cuts=(start+np.arange(len(b)))%len(b)
    def walk(left):
        q=np.broadcast_to(np.eye(2*n)[:,::2],(len(b),2*n,n))
        v=np.zeros(len(b))
        for i in range(m):
            step=(b[(cuts-i-1)%len(b)].conj().transpose(0,2,1) if left else b[(cuts+i)%len(b)])
            q,r=np.linalg.qr(step@q)
            v+=2*np.linalg.slogdet(r)[1]
        return q,v
    right,r=walk(False);left,l=walk(True)
    M=left.conj().transpose(0,2,1)[:,None]@np.asarray(path.bridges(n,.9))@right[:,None]
    logs=(l+r)[:,None]+2*np.linalg.slogdet(M)[1]
    return np.logaddexp.reduce(logs+np.log([1.,.125,.125]),axis=1),logs[:,0]

def assess(root,out,case):
    x,run,old,ratio=fields(root,case)
    b=path.layers(5,1.,.04,x)
    total,phys=weights(b)
    if max(abs(total[0]-old),abs(np.exp(phys[0]-total[0])-ratio))>1e-8:
        raise RuntimeError("weight disagreement")
    np.savez(out/f"w{case}.npz",fields=x,total=total,physical=phys,run=str(run))
    rows={}
    for size in (10,20,40,100,200):
        a=total[::200//size];v=phys[::200//size]
        w=np.exp(a-np.logaddexp.reduce(a));d=np.exp(v-np.logaddexp.reduce(v))
        rows[size]=dict(ess=float(1/(d@d)),wt_ess=float(1/(w@w)),keep=float(d[0]),peak=float(d.max()))
    (out/f"w{case}.json").write_text(json.dumps(rows,allow_nan=False))

if __name__=="__main__":assess(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
