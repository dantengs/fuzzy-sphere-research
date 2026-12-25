"""Adversarial queue shapes and cache paths in the real Views and candidate."""
from hashlib import sha256
from pathlib import Path
import json
import struct

CAP = 1<<18


def cases():
    # name, panel columns, output columns, rectangular, sign, routes, cache test
    yield "batch",1,1,False,False,[0]*8193,None
    for c in (CAP-1,CAP,CAP+1):
        yield f"panel-{c}",c,1,False,False,[0],None
        yield f"out-{c}",1,c,False,False,[0],None
    yield "row-slice",1,CAP//2+1,True,False,[0],None
    yield "row-large",1,CAP+1,True,False,[0],None
    yield "negative",1,1,False,True,[0,0],None
    yield "cache-cross",1,1,False,False,[0,1,1,0],"cross"
    yield "spill-eviction",1,1,False,False,[0,1,1,2,1,2],"spill"


def check(base,native):
    """Independent expected route counts, analytic result and byte agreement."""
    def need(ok,name):
        if not ok:
            raise ValueError("boundary: "+name)
    need(set(base)==set(native)=={row[0] for row in cases()},"case selection")
    for name,v,y,rect,neg,routes,cache in cases():
        a,b=dict(base[name]),dict(native[name])
        large=int(max(v,y)>CAP)
        calls={"spill":[1,2,2],"cross":[1,1]}.get(cache,[1])
        flush=[] if large else [8192,1] if name=="batch" else [len(routes)]
        need(a.pop("via_views")==len(routes) and b.pop("via_views")==large,name+" dispatch")
        need(not a.pop("counts"),name+" baseline")
        stats=b.pop("counts")
        value=(-1 if neg else 1)*v*len(routes)
        expected=bytes(8*y if rect else 0)+struct.pack("<d",value)*y
        need(stats==dict(calls=1,rect=int(rect),blocks=1,misses=sum(calls),
                         spill_hits=int(bool(cache))),name+" callbacks")
        need(a==b and a["flush"]==flush and a["large"]==large and a["matrices"]==calls
             and a["cached"]==([0,0,0] if cache=="spill" else [1,0] if cache else [1])
             and a["tiles"]==sum(flush) and a["shape"]==[1,2 if rect else 1,y]
             and a["value"]==value and a["max_error"]==0 and a["digest"]==sha256(expected).hexdigest(),
             name+" result")


def run(mode):
    import numpy as np
    from env_batch.benchmark import Batch
    from spin_dmrg import environment,fastenv
    import bridge

    class Model:
        N=6

    class Edge:
        def __init__(self):
            self.coeff={}
            self.calls=0

        def matrix(self,bra,ket):
            self.calls+=1
            return np.ones((1,1))

    class Probe(Batch):
        def __init__(self):
            super().__init__()
            self.flushes=[]
            self.via=0

        def flush(self):
            if self.items:
                self.flushes.append(len(self.items))
            super().flush()

        def project(self,*args):
            self.via+=1
            super().project(*args)

    def grow(v,y,rect,neg,routes,cache):
        # Exercise the actual growth after preparing synthetic transfer tables.
        model=Model()
        a,b,e=(0,0,0,0),(1,0,0,0),(-1,0)
        n=int(neg)
        dim={a:2 if rect else 1,b:v}
        paths={a:{(a,n,0):slice(dim[a]-1,dim[a])},b:{(b,n,0):slice(0,v)}}
        block=environment.Block({a:1,b:v},{e:("unit",)},{(a,b):np.ones((1,1,v))})
        edges=[Edge() for _ in range(max(routes)+1)]
        links={e:[(0,edges[i]) for i in routes]}
        limit=fastenv._budget(model.N,1,neg,fastenv._BUDGET)
        used=[limit-(cache=="cross") if cache else 0]
        fastenv._CACHE[model]={(1,neg):(links,block.names,block.names,used)}
        batch=Probe()
        right=np.ones((v,y))
        opts=dict(inputs={b:right}) if rect else dict(frames={a:np.ones((1,1)),b:right})
        bridge.counts.clear()
        result=batch.grow(block,model,1,neg,paths,dim,**opts)
        if set(result.mat)!={(a,b)} or batch.items:
            raise ValueError("unexpected target or unfinished work")
        out=result.mat[a,b]
        value=(-1 if neg else 1)*v*len(routes)
        want=np.full((1,2 if rect else 1,y),float(value))
        if rect:
            want[0,0,:]=0
        return dict(flush=batch.flushes,large=batch.large,tiles=batch.tiles,
                    via_views=batch.via,counts=dict(bridge.counts),
                    matrices=[obj.calls for obj in edges],cached=[len(obj.coeff) for obj in edges],
                    retained=used[0],shape=list(out.shape),value=float(out[0,-1,0]),
                    max_error=float(np.max(abs(out-want))),digest=sha256(out.tobytes()).hexdigest())

    folder=Path("logs")/mode
    folder.mkdir()
    budget=fastenv._BUDGET
    data={}
    try:
        for name,v,y,rect,neg,routes,cache in cases():
            # One retained entry costs 392 bytes. A spill entry costs 456.
            fastenv._BUDGET=400 if cache=="spill" else budget
            data[name]=grow(v,y,rect,neg,routes,cache)
    finally:
        fastenv._BUDGET=budget
    with (folder/"edge.json").open("x") as stream:
        json.dump(data,stream,indent=1,allow_nan=False)
