"""Direct pattern contractions and finite-grid importance sampling."""
from contextlib import ExitStack
import ctypes as ct
from hashlib import sha256
from pathlib import Path

import numpy as np

from spectrum import sealed_library

R=np.longdouble
U64=np.uint64
SECTORS=("S","J")
SEEDS=(492017263,859133679)
GROUPS=64
DRAWS=512
SCALE=2**52
STRATA=(2,3,4)


def demand(ok):
    if not ok:
        raise ArithmeticError("paired sample integrity")


def packed(a):
    a=np.asarray(a,R)
    hi=a.astype(np.float64)
    lo=(a-hi.astype(R)).astype(np.float64)
    demand(np.all(np.isfinite(a)) and np.array_equal(hi.astype(R)+lo,a))
    return np.stack((hi,lo))


def unpacked(z):
    demand(z.dtype==np.float64 and z.shape[0]==2 and np.all(np.isfinite(z)))
    x=z[0].astype(R)+z[1]
    demand(np.array_equal(x.astype(np.float64),z[0]) and np.array_equal(x-z[0],z[1]))
    return x


def row_width(n,key):
    return 8*(max(1,(n+1)//2-1) if key=="S" else 1)


class Native:
    """Lifetime owner for one fixed-N, fixed-sector analytical basis."""
    def __init__(self,n,key,leg,lib):
        demand(type(n) is int and 3<=n<=12 and key in SECTORS and leg in (0,1))
        self.n,self.key,self.leg=n,key,leg
        self.lib=lib
        self.ptr=None

    def __enter__(self):
        shape=np.zeros(3,U64)
        P,I,Z=ct.c_void_p,ct.c_int,ct.c_size_t
        u=np.ctypeslib.ndpointer(dtype=U64,flags=("C_CONTIGUOUS","ALIGNED"))
        r=np.ctypeslib.ndpointer(dtype=R,flags=("C_CONTIGUOUS","ALIGNED"))
        for method,args,ret in (
            ("init",[I,I,I,u,Z],P),
            ("close",[P],None),
            ("profile",[P,u,u,r,r,Z,Z],I),
            ("collect",[P,u,Z,r,Z,r,Z,u,Z],I)):
            fn=getattr(self.lib,"paired_"+method)
            fn.argtypes=args
            fn.restype=ret
        self.ptr=self.lib.paired_init(self.n,SECTORS.index(self.key),self.leg,shape,3)
        demand(self.ptr)
        try:
            m,b,bits=map(int,shape)
            demand(1<=m<=5**self.n and b==row_width(self.n,self.key))
            demand(bits==np.finfo(R).nmant+1>=64 and ct.sizeof(ct.c_longdouble)==np.dtype(R).itemsize)
            self.keys=np.zeros(m,U64)
            self.counts=np.zeros(m,U64)
            self.mass=np.full(m,np.nan,dtype=R)
            self.norms=np.full(b,np.nan,dtype=R)
            demand(self.lib.paired_profile(self.ptr,self.keys,self.counts,self.mass,self.norms,m,b)==0)
            demand(np.all(self.keys[1:]>self.keys[:-1]) and self.keys[-1]<5**self.n)
            demand(np.all(self.counts>0) and np.all(self.mass>=0) and np.all(self.norms>=0))
            demand(abs(self.mass.sum()-np.sum(self.norms>R('1e-9')))<1.e-10)
            return self
        except BaseException:
            self.__exit__(None,None,None)
            raise

    def __exit__(self,*args):
        if self.ptr:
            self.lib.paired_close(self.ptr)
            self.ptr=None

    def collect(self,want):
        mask=np.ascontiguousarray(want,dtype=U64)
        demand(self.ptr and mask.shape==self.keys.shape and np.all(mask<=1))
        b=len(self.norms)
        count=int(mask.sum())
        out=np.empty((count,2,b,b),dtype=R)
        g=np.full((b,b),np.nan,dtype=R)
        meta=np.zeros(6,U64)
        rc=self.lib.paired_collect(self.ptr,mask,len(mask),out,out.size,g,g.size,meta,len(meta))
        demand(rc==0 and meta[0]==self.counts.sum() and meta[3]==count)
        demand(meta[4]==np.finfo(R).nmant+1 and meta[5]>meta[0])
        demand(np.isfinite(g).all())
        for i in range(0,count,128):
            v=out[i:i+128]
            demand(np.isfinite(v).all())
            m=v[:,0]
            demand(np.max(abs(m-m.swapaxes(-1,-2)))<1.e-11)
            eig=np.linalg.eigvalsh(m.astype(np.float64))
            demand(np.min(eig)>-1.e-10)
        return out,g,meta


def degree(n,keys):
    x=keys.astype(np.int64)
    h=np.zeros(len(keys),np.int64)
    size=h.copy()
    angular=h.copy()
    for i in range(n):
        wi=x%5
        h+=np.maximum(0,wi-2)
        angular+=wi*i
        size+=wi
        x//=5
    demand(not np.any(x) and np.all(size==2*n) and np.all(angular==n*(n-1)))
    demand(np.sum(h==0)==1 and np.all(np.isin(h,(0,*STRATA))))
    return h


def pick(n,level,group,seed,edge):
    # Power-of-two bins. Uniform integer keys live on [0, 2**52).
    seq=np.random.SeedSequence([seed,n,level,group])
    engine=np.random.Generator(np.random.PCG64DXSM(seq))
    x=engine.integers(SCALE,size=DRAWS,dtype=U64)
    return np.searchsorted(edge,x,side="right")


def distribution(masses,ix):
    good=[]
    for a in masses:
        v=a[ix]
        if v.sum()>0:
            good.append(v/v.sum())
    z=len(ix)
    density=R(1)/(5*z)+R(4)*sum(good)/(5*len(good)) if good else np.ones(z,R)/z
    demand(np.all(density>0) and abs(density.sum()-1)<1.e-13)
    edge=np.rint(np.cumsum(density,dtype=R)*SCALE).astype(U64)
    edge[-1]=SCALE
    demand(edge[0]>0 and np.all(edge[1:]>edge[:-1]))
    return edge


def draws(n,states):
    keys=np.union1d(states["S"].keys,states["J"].keys)
    d=degree(n,keys)
    masses=[]
    for key,x in states.items():
        row=np.zeros(len(keys),R)
        row[np.searchsorted(keys,x.keys)]=x.mass
        if key=="J":
            demand(not np.any(row[d>3]))
        masses.append(row)
    table={}
    hits={int(keys[d==0][0])}
    for level in STRATA:
        ix=np.flatnonzero(d==level)
        if not len(ix):
            continue
        edge=distribution(masses,ix)
        idx=np.stack([pick(n,level,i,seed,edge) for seed in SEEDS for i in range(GROUPS)])
        demand(np.max(idx)<len(ix))
        labels=keys[ix]
        hits.update(map(int,labels[np.unique(idx)]))
        table[level]=dict(keys=labels,edge=edge,samples=idx.astype(np.uint32))
    return int(keys[d==0][0]),np.array(sorted(hits),U64),table


def aggregate(keys,raw,core,table):
    groups=len(SEEDS)*GROUPS
    out=np.zeros((groups,2,*raw.shape[2:]),dtype=R)
    selected={int(k):i for i,k in enumerate(keys)}
    out[:]=raw[selected[core]]
    stratified=[]
    for d,tab in sorted(table.items()):
        values=np.zeros_like(out)
        p=np.diff(np.r_[np.uint64(0),tab["edge"]]).astype(R)/SCALE
        demand(np.all(p>0) and p.sum()==1)
        row=np.array([selected.get(int(x),-1) for x in tab["keys"]])
        for i,idx in enumerate(tab["samples"]):
            use,f=np.unique(idx,return_counts=True)
            have=row[use]>=0
            target=row[use[have]]
            # Keep zero contributions from unsupported patterns in DRAWS.
            factors=f[have].astype(R)/(DRAWS*p[use[have]])
            block=np.zeros_like(out[i])
            compensation=np.zeros_like(block)
            for j,w in zip(target,factors):
                inc=w*raw[j]-compensation
                tmp=block+inc
                compensation=(tmp-block)-inc
                block=tmp
            values[i]=block
        out+=values
        stratified.append(values)
    demand(stratified and np.isfinite(out).all())
    return out,np.stack(stratified)


def profile(x):
    return dict(keys=x.keys,counts=x.counts,mass=packed(x.mass),norms=packed(x.norms))


def measure(n,path,expected,leg):
    demand(type(leg) is int and leg in (0,1))
    lib=sealed_library(Path(path).resolve(strict=True),expected)
    data={}
    with ExitStack() as stack:
        states={k:stack.enter_context(Native(n,k,leg,lib)) for k in SECTORS}
        if not leg:
            core,requested,table=draws(n,states)
            for d,tab in table.items():
                for name,y in tab.items():
                    data["d"+str(d)+"_"+name]=y
        for k,x in states.items():
            want=np.ones(len(x.keys),bool) if leg else np.isin(x.keys,requested)
            raw,g,meta=x.collect(want)
            pref=k+"_"
            for name,y in profile(x).items():
                data[pref+name]=y
            data[pref+"exact"]=packed(g)
            data[pref+"meta"]=meta
            if leg:
                # Evaluation of the full sum is confined to a separate job.
                data[pref+"blocks"]=raw.astype(np.float64)
                data[pref+"total"]=packed(raw.sum(axis=0,dtype=R))
            else:
                keys=x.keys[want]
                avg,by=aggregate(keys,raw,core,table)
                data[pref+"drawn"]=keys
                data[pref+"blocks"]=packed(avg)
                data[pref+"layers"]=packed(by)
                data[pref+"core"]=packed(raw[np.searchsorted(keys,core)])
                del avg,by
            del raw
    return data


def identity(data):
    return {k:dict(dtype=v.dtype.str,shape=list(v.shape),sha=sha256(v.tobytes()).hexdigest())
            for k,v in sorted(data.items())}
