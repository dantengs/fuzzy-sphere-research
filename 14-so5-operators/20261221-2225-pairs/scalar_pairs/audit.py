"""N=5 independent small-space audit only. The production kernel has no Fock basis."""
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from frontend import archive
from exact.basis import bit, mapping
import fixed
from validation.path import segment


def require(ok,msg):
    if not ok:
        raise RuntimeError(msg)


def ladder(k):
    # Highest weight annihilated by L_+, then descend with total L_-.
    # Unlike the kernel this never evaluates a Hahn polynomial.
    ell=4-k
    s=4+ell
    v=np.zeros((5,5))
    v[ell,4]=1.
    def raise_at(i):
        return sqrt((i+1)*(4-i))
    for i in range(ell+1,5):
        v[i,s-i]=-v[i-1,s-i+1]*raise_at(i-1)/raise_at(s-i)
    v/=np.linalg.norm(v)
    lower=np.diag([raise_at(i) for i in range(4)],1)
    for m in range(ell,-ell-1,-1):
        require(abs(np.linalg.norm(v)-1)<1e-12 and np.max(abs(v-(-1)**k*v.T))<1e-12,"reference CG")
        yield [(float(v[i,j]),int(i),int(j)) for i,j in zip(*v.nonzero())]
        if m>-ell:
            v=(lower@v+v@lower.T)/sqrt((ell+m)*(ell-m+1))


def action(vectors):
    # Resolve each pair annihilation on occupation bits, then apply its
    # transpose. Never materialize an operator on the full fixed-charge space.
    source=fixed.states(5,5)
    out=np.zeros((8,)+vectors.shape,dtype=complex)
    for k in range(5):
        for mode in ladder(k):
            def terms(f,h):
                return [(w,bit(5,a,f),bit(5,b,h)) for w,a,b in mode]
            def positive(x):
                p=mapping(5,source,x,one=False)
                return p.T@(p@vectors)
            for f,h in combinations(range(4),2):
                out[k+3]+=2*positive(terms(f,h))
            if k%2:
                for f in range(4):
                    out[k+3]+=positive(terms(f,f))
            else:
                out[k//2]+=positive(terms(0,3)+terms(1,2))
    return out


def direct(layers,offsets):
    vectors=[]
    for i in offsets:
        vectors.extend([fixed.slater(layers[:100-i]),
                        fixed.slater(layers[100+i:][::-1].conj().transpose(0,2,1)).conj()])
    vectors=np.stack(vectors,axis=1)
    extended=np.concatenate([vectors[None],action(vectors)],axis=0)
    result=[]
    for p,i in enumerate(offsets):
        right=extended[:,:,2*p]
        for a in range(100-i,100+i,6):
            right=fixed.transfer(right,segment(layers,a,min(a+6,100+i)),0)
        raw=extended[:,:,2*p+1]@right.T
        result.append(raw/raw[0,0])
    result=np.array(result)
    return dict(one=result[:,0,1:],late=result[:,1:,0],two=result[:,1:,1:])


def read_baseline(path):
    layout=dict(layers=(200,10,10),greens=(12,4,10,10),middle=(10,10),one=(23,3),two=(12,3,3),
                components=(12,22),spin=(12,8),spin_one=(23,8),structure=(3,),energy=(),m2=())
    with path.open("rb") as f:
        row={k:np.fromfile(f,"<c16",count=int(np.prod(shape))).reshape(shape) for k,shape in layout.items()}
        require(not f.read(),"baseline layout")
    return row


def run():
    plan=json.loads(Path(__file__).with_name("plan.json").read_text())
    job=Path("scalar_pairs")/("job-"+os.environ["SLURM_JOB_ID"])
    private=job/"sealed"
    exe,blas=sys.argv[1:]
    node=os.environ["SLURMD_NODENAME"]
    require(node==os.uname().nodename.split(".")[0],"host")
    ident=["example-node-384-0","example-node-384-1"].index(node)
    base=Path("pqmeasure")/("job-"+str(43240+ident))
    require(archive.digest(base/"seal")==plan["inputs"][ident],"fixed-source seal")
    subprocess.run(["sha256sum","-c","--quiet","seal"],cwd=base,check=True)
    folder=base/"sealed"/["ordinary","tail0"][ident]
    source=json.loads((folder/"source.json").read_text())
    config=Path("score/fresh01/chains")/str(source["target"]["chain"])/"input.bin"
    require(archive.digest(config)==source["receipt"]["input_sha256"] and
            archive.digest(blas)==source["receipt"]["blas_sha256"],"production input")
    field=archive.read(folder/"fixed.bin")["fields"]
    require(sha256(field.tobytes()).hexdigest()==source["field"],"field hash")
    old=read_baseline(folder/"ref.bin")
    pairs=np.array([[100-j,100+j] for j in range(12)],dtype="<i4")
    archive.atomic(private/"packed.bin",archive.pack(dict(greens=old["greens"],pairs=pairs)))
    timing={}
    for mode,args in [("greens",[private/"packed.bin"]),("field",[config,folder/"fixed.bin",blas])]:
        report=json.loads(subprocess.check_output([exe,mode,*args,private/(mode+".bin")]))
        require(report["peak_kib"]>0 and len(report["pair_us"])==12,"resource accounting")
        timing[mode]=report
    archive.write_json(job/"timing.json",timing)
    require(archive.digest(private/"greens.bin")==archive.digest(private/"field.bin"),"fixed-field disagreement")
    m=archive.read(private/"greens.bin")
    labels=[[0,i] for i in (0,2,4)]+[[1,i] for i in range(5)]
    require(np.array_equal(m["channels"],labels) and np.array_equal(m["pairs"],pairs),"channel order")
    a,b,c=m["one"],m["late"],m["two"]
    require(a.shape==b.shape==(12,8) and c.shape==(12,8,8),"output shapes")
    err=dict(one=fixed.error(a[:,:3],old["one"][11::-1]),late=fixed.error(b[:,:3],old["one"][11:]),
             two=fixed.error(c[:,:3,:3],old["two"]),energy=fixed.error(b[0,3]-b[0,0],old["energy"]),
             number_one=fixed.error(a[:,3:].sum(1),np.full(12,90.)),
             number_late=fixed.error(b[:,3:].sum(1),np.full(12,90.)),
             sum_late=fixed.error(c[:,3:,:].sum(1),90*a),sum_early=fixed.error(c[:,:,3:].sum(2),90*b))
    archive.write_json(job/"controls.json",err)
    require(max(err.values())<plan["cutoff"],"production or particle-number control")
    offsets=plan["half_offsets"]
    ref=direct(old["layers"],offsets)
    np.savez(private/"direct.npz",**ref)
    full={key:[fixed.error(m[key][i],v) for i,v in zip(offsets,values)] for key,values in ref.items()}
    archive.write_json(job/"independent.json",dict(half_offsets=offsets,errors=full))
    require(max(map(max,full.values()))<plan["cutoff"],"independent insertions")
    print("PASS",flush=True)


if __name__=="__main__":
    run()
