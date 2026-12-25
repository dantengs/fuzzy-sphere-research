"""Blind post-test comparison. No producer imports or external targets."""
from hashlib import sha256
from pathlib import Path
import json
import os
os.environ["OPENBLAS_CORETYPE"]="Haswell"
import numpy as np
from scipy.linalg import eigvalsh

CH=("even","odd","tensor")
R=np.longdouble


def canon(x):
    return json.dumps(x,sort_keys=True,allow_nan=False,separators=(",",":")).encode()


def h(b):
    return sha256(b).hexdigest()


def check(a,b):
    a,b=np.asarray(a),np.asarray(b)
    assert a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all()
    assert np.allclose(a,b,rtol=2.e-9,atol=2.e-9)


def coords(v):
    sig,eps,den=v[1:]-v[0]
    assert min(sig,eps,den)>0
    return np.r_[v,sig,eps,den,3*sig/den,3*eps/den]


def roots(blocks,d):
    out=[]
    for i,x in enumerate(blocks):
        g,b=x[:,:d,:d]
        assert np.linalg.cond(g)<1.e10
        out.append(eigvalsh(b,g,driver="gv",lower=False))
        assert len(out[i])>=1+(i==0)
    return coords(np.array([out[0][0],out[1][0],out[0][1],out[2][0]]))


def sectors(n,tr,ref):
    words=tr["keys"]
    assert words.dtype==np.uint64 and np.array_equal(words,ref["keys"])
    check(tr["matrix"],ref["H"])
    x=words.astype(int)
    spins=np.vstack([((x>>(2*i))&1)-((x>>(2*i+1))&1) for i in range(n)])
    f=np.all(spins!=0,axis=0).astype(float)
    z=f*spins.sum(axis=0)
    tensor=z*(((2*np.arange(n)-n+1)**2-(n*n-1)/3)@spins)
    trial=[]
    for name,seed,ell,flip in zip(CH,(f,z,tensor),(0,0,2),(1,-1,1)):
        y=tr[name+"_q"]
        rank=y.shape[1]
        assert 1<=rank<=6
        check(y.T@y,np.eye(rank))
        check(ref["L2"]@y,ell*(ell+1)*y)
        check(ref["X"]@y,flip*y)
        # Reconstruct every Krylov direction in reference coordinates.
        v=seed/np.linalg.norm(seed)
        for j in range(rank):
            check(y[:,j],v)
            a=y[:,:j+1]
            w=ref["H"]@y[:,j]
            w-=a@(a.T@w)
            norm=np.linalg.norm(w)
            if j+1<rank:
                assert norm>1.e-9
                v=w/norm
            elif rank<6:
                assert norm<=1.e-9
        trial.append(y)
    return trial


def resample(n,tr,ref,q):
    words=tr["keys"]
    classes=np.zeros(len(words),int)
    for i,w in enumerate(words):
        classes[i]=sum(((int(w)>>(2*j))%4)==3 for j in range(n))
    weights=np.zeros((len(words),128),dtype=R)
    want={"keys","matrix"}|{k+s for k in CH for s in ("_blocks","_q")}
    for level in sorted(set(classes)):
        mask=np.where(classes==level)[0]
        m=len(mask)
        parts=[]
        for y in q:
            mass=np.add.reduce(y[mask].astype(R)**2,axis=1)
            if mass.sum()>0:
                parts.append(mass/mass.sum())
        p=R(1)/(5*m)+R(4)*sum(parts)/(5*len(parts)) if parts else np.ones(m,R)/m
        edge=np.rint(np.cumsum(p,dtype=R)*(1<<52)).astype(np.uint64)
        edge[-1]=1<<52
        assert np.array_equal(edge,tr["edges"+str(level)])
        want.update(("edges"+str(level),"draws"+str(level)))
        freq=np.diff(np.r_[np.uint64(0),edge])
        assert np.all(freq>0) and freq.sum()==1<<52
        draws=tr["draws"+str(level)]
        assert draws.dtype==np.uint32 and draws.shape==(128,512)
        for j,idx in enumerate(draws):
            state=[(41907171,981629141)[j//64],n,int(level),j%64]
            rng=np.random.PCG64DXSM(np.random.SeedSequence(state))
            integers=rng.random_raw(512)>>np.uint64(12)
            assert np.all(idx<m)
            assert np.all(integers<edge[idx])
            assert np.all(integers>=np.r_[np.uint64(0),edge[:-1]][idx])
            np.add.at(weights[:,j],mask[idx],R(1<<43)/freq[idx].astype(R))
    assert set(tr)==want
    # Rebuild each block using a left action and a dense contraction.
    blocks,totals=[],[]
    for k,y in zip(CH,q):
        l=y.T@ref["H"]
        src=np.stack([y.T,l])
        def moment(w):
            prod=src@(w[:,None]*y)
            return (prod+prod.transpose(0,2,1))/2
        blocks.append(np.array([moment(w) for w in weights.T],float))
        check(blocks[-1],tr[k+"_blocks"])
        totals.append(moment(np.ones(len(words))))
    return blocks,totals


def replay(spec,blocks,depth,start,end):
    assert set(spec)=={"start","end","value","se","cov","bias","flags","deleted"}
    assert (spec["start"],spec["end"])==(start,end)
    size=end-start
    def at(drop=None):
        return roots([np.mean(np.delete(a[start:end],drop,0) if drop is not None
                              else a[start:end],axis=0) for a in blocks],depth)
    full=at()
    deleted=np.stack([at(i) for i in range(size)])
    check(spec["value"],full)
    check(spec["deleted"],deleted)
    # Use stored roots to distinguish archived arithmetic from an
    # independent generalized solve at a slightly different rounding.
    a=np.array(spec["deleted"],R)
    avg=a.mean(axis=0)
    cov=sum(np.outer(y-avg,y-avg) for y in a)*(size-1)/size
    errors=np.sqrt(cov.diagonal())
    bias=(size-1)*(avg-np.array(spec["value"],R))
    check(cov,spec["cov"])
    check(errors,spec["se"])
    check(bias,spec["bias"])
    check(np.sqrt((size-1)*np.var(deleted,axis=0)),spec["se"])
    flags=["LOW_DENOMINATOR"] if full[6]<=5*errors[6] else []
    for k in range(9):
        if abs(bias[k])>.5*errors[k]+1.e-9:
            flags.append("BIAS_"+str(k))
        if errors[k]<=1.e-9:
            flags.append("FLOOR_"+str(k))
    assert flags==spec["flags"]


def assess(n,trial,ref,entry):
    assert set(ref)=={"keys","energy","H","L2","X"}
    q=sectors(n,trial,ref)
    obs,tot=resample(n,trial,ref,q)
    ed=coords(ref["energy"])
    assert entry["n"]==n and [x["depth"] for x in entry["levels"]]==[3,6]
    result=[]
    for record in entry["levels"]:
        d=record["depth"]
        fullsum=roots(tot,d)
        assert np.all(fullsum[:4]>=ed[:4]-2.e-9)
        for name,l,r in [("pool",0,128),("first",0,64),("second",64,128)]:
            replay(record[name],obs,d,l,r)
        a,b=record["first"],record["second"]
        diff=abs(np.subtract(a["value"],b["value"]))
        limit=np.sqrt(np.square(a["se"])+np.square(b["se"]))*4+1e-9
        assert record["discord"]==np.flatnonzero(diff>limit).tolist()
        result.append(dict(depth=d,total=fullsum.tolist()))
    return dict(n=n,dimension=len(ref["keys"]),ranks=[a.shape[1] for a in q],
                ed=ed.tolist(),population=result,deletions=512,report_sha256=h(canon(entry)))


def run(label,inputs,out):
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes())
    assert __debug__ and case["sizes"]==[4,5,6] and set(inputs)==set(case["inputs"])
    hashes,measurements,data={}, {}, {}
    for k,root in inputs.items():
        raw=(root/"result.json").read_bytes()
        doc=json.loads(raw)
        assert doc["case"]==case["inputs"][k] and doc["label"]==k
        assert doc["schema"]=="ising/1" and set(doc)=={"schema","case","label","rows","measurements"}
        sha=h((root/"raw.npz").read_bytes())
        assert sha==doc["measurements"]
        hashes[k],measurements[k]=h(raw),sha
        mode=doc["case"]["kind"]
        if mode=="sample":
            entries=doc["rows"]
            assert [r["n"] for r in entries]==[4,5,6]
        else:
            assert not doc["rows"] and mode=="reference"
        with np.load(root/"raw.npz",allow_pickle=False) as a:
            assert all(x[:2] in ("4_","5_","6_") for x in a.files)
            data[mode]={n:{x[2:]:a[x] for x in a.files if int(x[0])==n} for n in case["sizes"]}
    rows=[assess(n,data["sample"][n],data["reference"][n],r)
          for n,r in zip(case["sizes"],entries)]
    audit=dict(schema="ising-audit/1",inputs=hashes,measurements=measurements,
               checks=case["checks"],sizes=case["sizes"],verified=True,
               calibration=h(canon(rows)),assessments=rows)
    with (out/"audit.json").open("xb") as fp:
        fp.write(canon(audit)+b"\n")
