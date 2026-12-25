"""Analytical states, sparse action and paired row sampling. No reference imports."""
from hashlib import sha256
from itertools import combinations
from math import comb, sqrt
from pathlib import Path
import json
import os
os.environ["OPENBLAS_CORETYPE"]="Haswell"
import numpy as np
from scipy.sparse import coo_matrix
from measure import distribution, pick, DRAWS, SCALE

SEEDS=(41907171,981629141)
CHANNELS=("even","odd","tensor")
DEPTHS=(3,6)


def basis(n):
    return sorted(sum(1<<i for i in a) for a in combinations(range(2*n),n)
                  if sum(i//2 for i in a)*2==n*(n-1))


def action(n,words):
    where={w:i for i,w in enumerate(words)}
    pairs={}
    for t in range(2*n-1):
        labels=[(i,t-i) for i in range(n) if 0<=t-i<n]
        y=np.array([sqrt(comb(n-1,i)*comb(n-1,j)) for i,j in labels])
        w=y*np.array([i-j for i,j in labels])
        u=9.5*np.outer(y,y)/(y@y)
        if w@w>0:
            u+=2*np.outer(w,w)/(w@w)
        for c,(i,j) in enumerate(labels):
            pairs[2*i,2*j+1]=[(2*b+1,2*a,u[r,c]) for r,(a,b) in enumerate(labels)]
    row,col,data=[],[],[]
    def insert(x,moves,a):
        # Rightmost operator acts first. Each step sees the updated word.
        for i,create in moves:
            if bool(x>>i & 1)==create:
                return
            if bin(x&((1<<i)-1)).count("1")%2:
                a=-a
            x^=1<<i
        row.append(where[x])
        col.append(j)
        data.append(a)
    for j,x in enumerate(words):
        for k in range(2*n):
            if x>>k & 1:
                insert(x,((k,False),(k^1,True)),-3.16)
        for (k,l),terms in pairs.items():
            if x>>k & 1 and x>>l & 1:
                for b,a,u in terms:
                    insert(x,((k,False),(l,False),(b,True),(a,True)),u)
    h=coo_matrix((data,(row,col)),shape=(len(words),)*2).tocsr()
    assert np.max(abs((h-h.T).data),initial=0)<1.e-12
    return h


def seeds(n,words):
    d=np.array([[(x>>(2*i)&1)-(x>>(2*i+1)&1) for i in range(n)] for x in words])
    f=np.prod(abs(d),axis=1)*2.**(-n/2)
    s=(n-1)/2
    z=f*d.sum(axis=1)
    return [f,z,z*(d@(3*(np.arange(n)-s)**2-s*(s+1)))]


def krylov(h,v):
    cols=[]
    for _ in range(6):
        for _ in range(2):
            for q in cols:
                v=v-q*(q@v)
        if np.linalg.norm(v)<=1.e-9:
            break
        cols.append(v/np.linalg.norm(v))
        v=h@cols[-1]
    a=np.column_stack(cols)
    assert np.max(abs(a.T@a-np.eye(a.shape[1])))<1.e-11
    return a


def measure(n):
    words=basis(n)
    h=action(n,words)
    q=[krylov(h,v) for v in seeds(n,words)]
    count=len(words)
    occ=np.array([sum((w>>(2*i))&3==3 for i in range(n)) for w in words])
    masses=[np.sum(a.astype(np.longdouble)**2,axis=1) for a in q]
    weight=np.zeros((128,count),np.longdouble)
    data={"keys":np.array(words,np.uint64),"matrix":h.toarray()}
    for layer in np.unique(occ):
        ix=np.flatnonzero(occ==layer)
        edge=distribution(masses,ix)
        draws=np.vstack([pick(n,int(layer),i,seed,edge) for seed in SEEDS for i in range(64)])
        p=np.diff(np.r_[np.uint64(0),edge]).astype(np.longdouble)/SCALE
        for k,row in enumerate(draws):
            weight[k,ix]=np.bincount(row,minlength=len(ix))/(p*DRAWS)
        data["edges"+str(layer)]=edge
        data["draws"+str(layer)]=draws.astype(np.uint32)
    for ch,a in zip(CHANNELS,q):
        data[ch+"_q"]=a
        b=h@a
        grams=a[:, :,None]*a[:,None,:]
        shifts=(b[:,:,None]*a[:,None,:]+a[:,:,None]*b[:,None,:])/2
        folded=np.stack([grams,shifts],axis=1)
        x=weight@folded.reshape(count,-1).astype(np.longdouble)
        data[ch+"_blocks"]=x.reshape(128,*folded.shape[1:]).astype(float)
    return data


def levels(means,d):
    roots=[]
    for k,x in enumerate(means):
        g,h=x[:,:d,:d]
        eig,u=np.linalg.eigh(g)
        assert len(eig)>=(2 if k==0 else 1) and eig[0]>1.e-10*eig[-1]>0
        w=u/np.sqrt(eig)
        y=w.T@h@w
        roots.append(np.linalg.eigvalsh((y+y.T)/2))
    a,e=roots[0][:2]
    b,t=roots[1][0],roots[2][0]
    gaps=np.array([b-a,e-a,t-a])
    assert min(gaps)>0
    return np.r_[a,b,e,t,gaps,3*gaps[:2]/gaps[2]]


def estimate(data,depth,start,end):
    blocks=[data[k+"_blocks"][start:end] for k in CHANNELS]
    m=end-start
    totals=[x.sum(axis=0) for x in blocks]
    central=levels([x/m for x in totals],depth)
    rows=np.vstack([levels([(s-x[i])/(m-1) for s,x in zip(totals,blocks)],depth)
                    for i in range(m)])
    avg=rows.mean(axis=0)
    diff=rows-avg
    cov=diff.T@diff*((m-1)/m)
    bias=(m-1)*(avg-central)
    se=np.sqrt(np.diag(cov))
    flags=[]
    if central[6]<=5*se[6]:
        flags.append("LOW_DENOMINATOR")
    for k in range(9):
        if abs(bias[k])>se[k]*.5+1.e-9:
            flags.append("BIAS_"+str(k))
        if se[k]<=1.e-9:
            flags.append("FLOOR_"+str(k))
    return dict(start=start,end=end,value=central.tolist(),deleted=rows.tolist(),
                se=se.tolist(),cov=cov.tolist(),bias=bias.tolist(),flags=flags)


def run(label,out):
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes())
    assert __debug__ and case=={"kind":"sample","sizes":[4,5,6]}
    assert SCALE==2**52 and DRAWS==512 and np.finfo(np.longdouble).nmant==63
    raw,rows={},[]
    for n in case["sizes"]:
        data=measure(n)
        raw.update({str(n)+"_"+k:v for k,v in data.items()})
        comparisons=[]
        for d in DEPTHS:
            pooled,a,b=[estimate(data,d,l,r) for l,r in ((0,128),(0,64),(64,128))]
            clash=[k for k in range(9) if abs(a["value"][k]-b["value"][k])>
                   4*np.hypot(a["se"][k],b["se"][k])+1.e-9]
            comparisons.append(dict(depth=d,pool=pooled,first=a,second=b,discord=clash))
        rows.append(dict(n=n,levels=comparisons))
    with (out/"raw.npz").open("xb") as fp:
        np.savez_compressed(fp,**raw)
    result=dict(schema="ising/1",case=case,label=label,rows=rows,
                measurements=sha256((out/"raw.npz").read_bytes()).hexdigest())
    with (out/"result.json").open("x") as fp:
        json.dump(result,fp,allow_nan=False,sort_keys=True,separators=(",",":"))
