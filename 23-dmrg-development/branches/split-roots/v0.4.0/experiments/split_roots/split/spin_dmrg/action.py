"""Contract renormalized environments through the v0.3 singlet executor."""
from collections import OrderedDict
from functools import lru_cache
from math import sqrt
from weakref import ref
import numpy as np
from fsdmrg.spin5 import _factor
from native_gemm import Plan
from .environment import partner, slots, delta
from .fusion import dim
from .channels import H,I


def dimension(a,b):
    return dim((a,b))


def _charged(kind,a,b):
    return _factor("G",kind,np.eye(4)[None,None],b,a,dimension)


def factors(fields,kind,a,b,*,charged=None):
    left = sorted({p for p,q in fields})
    right = sorted({q for p,q in fields})
    if kind:
        if len(fields)!=1:
            raise ArithmeticError("unexpected charged multiplicity")
        f = (charged or _charged)(kind,a,b)
        width = 4
    else:
        t = np.zeros((len(left),len(right),16,16))
        for (p,q),v in fields.items():
            t[left.index(p),right.index(q)] = v
        f = _factor("G",kind,t,b,a,dimension)
        width = 16
    if f is None:
        return None
    keys = []
    for names,indices in zip((left,right),f[0]):
        keys.append([(names[i//width],int(i%width)) for i in indices])
    return keys,f[1]


class Tables:
    """Factor and index maps for a single immutable model, never MPS values.

    Charged fields always use the same I4 table for given irrep pair and
    kind. Neutral factors include physical coefficients and stay per cut
    and model. Keep the actual channel labels in the slot-map key.
    """
    def __init__(self,model):
        self.owner = ref(model)
        self.charged = lru_cache(1024)(_charged)
        self.maps = OrderedDict()
        self.used = self.hits = self.misses = self.evictions = 0
        self.budget = 8<<20

    def get(self,k,d,a,b,fields,left,right):
        key = k,d,a,b,left,right
        if key in self.maps:
            self.hits += 1
            self.maps.move_to_end(key)
            return self.maps[key][0]
        self.misses += 1
        f = factors(fields,d[0],a,b,charged=self.charged)
        result = None
        cost = 1152
        if f is not None:
            result = []
            for rev,(names,kk,t) in enumerate(zip((left,right),*f)):
                idx = slots(names,a,b)
                if rev and d[0]:
                    t = t*np.array([-1 if i<2 else 1 for o,i in kk])
                    kk = [(o,i^2) for o,i in kk]
                ids = [idx[h] for h in kk]
                gather = slice(ids[0],ids[0]+1) if len(ids)==1 else np.array(ids,dtype=np.intp)
                result.append((gather,t))
                cost += 8*len(ids)+t.nbytes
        if cost<=self.budget:
            while self.used+cost>self.budget:
                _,(_,size) = self.maps.popitem(last=False)
                self.used -= size
                self.evictions += 1
            self.maps[key] = result,cost
            self.used += cost
        return result


def paths(model,k,L,R,sizes,rect=False):
    for side,block in enumerate((L,R)):
        if block.local_for is not None and (rect or block.local_for!=(k,side)):
            raise ValueError("incomplete block outside its local Hermitian action")
    cache = {}
    tables = getattr(model,"action_tables",None)
    if tables is not None and tables.owner() is not model:
        raise ValueError("action factor maps must not cross model boundaries")
    cut = model.cut(k)
    for q in sizes:
        if rect:
            r = partner(q,model.N)
            ll = slots(L.names[0,0],q[1:3],q[1:3])
            rr = slots(R.names[0,0],q[1:3],q[1:3])
            for u,v in ((H,I),(I,H)):
                if (u,0) in ll and (v,0) in rr:
                    yield q,q,L.mat[q,q][ll[u,0]][None],R.mat[r,r][rr[v,0]][None]
            continue
        for rev,B in enumerate((L,R)):
            p = partner(q,model.N) if rev else q
            idx = slots(B.names[0,0],p[1:3],p[1:3])
            z = B.mat[p,p]
            if not np.allclose(z[idx[I,0]],np.eye(B.dims[p]),atol=1e-10,rtol=1e-10):
                raise ArithmeticError(f"lost isometry at cut {k}, {q} {rev}")
            if (H,0) in idx:
                h = z[idx[H,0]]
                if np.max(abs(h-h.T))>1e-9:
                    raise ArithmeticError("non-Hermitian internal Hamiltonian")
                yield (q,q,None,h[None]) if rev else (q,q,h[None],None)
    for (q,p),m in L.mat.items():
        if p not in sizes or (not rect and q not in sizes):
            continue
        d = delta(q,p)
        if d not in cut or (not rect and (d<(0,0) or (d==(0,0) and q<p))):
            continue
        rq,rp = partner(q,model.N),partner(p,model.N)
        if (rq,rp) not in R.mat:
            continue
        a,b = q[1:3],p[1:3]
        key = d,a,b
        if key not in cache:
            cache[key] = (factors(cut[d],d[0],a,b) if tables is None else
                          tables.get(k,d,a,b,cut[d],L.names[d],R.names[-d[0],-d[1]]))
        if cache[key] is None:
            continue
        mats = []
        if tables is None:
            keys,trans = cache[key]
            for rev,(names,data,kk,t) in enumerate(zip((L.names[d],R.names[-d[0],-d[1]]),
                                                       (m,R.mat[rq,rp]),keys,trans)):
                idx = slots(names,a,b)
                if rev and d[0]:
                    t = t*np.array([-1 if i<2 else 1 for o,i in kk])
                    kk = [(o,i^2) for o,i in kk]
                v = data[[idx[h] for h in kk]]
                mats.append((t@v.reshape(len(v),-1)).reshape(-1,*v.shape[1:]))
        else:
            for data,(gather,t) in zip((m,R.mat[rq,rp]),cache[key]):
                v = data[gather]
                mats.append((t@v.reshape(len(v),-1)).reshape(-1,*v.shape[1:]))
        if d[0] and p[0]%2:
            mats[0] *= -1
        yield q,p,*mats
        if not rect and q!=p:
            yield p,q,*(u.transpose(0,2,1) for u in mats)


def prepare(model,k,L,R,threads):
    sizes = {q:(m,R.dims[partner(q,model.N)]) for q,m in sorted(L.dims.items())
             if partner(q,model.N) in R.dims}
    diag = {q:np.zeros(s) for q,s in sizes.items()}

    def recorded():
        for q,p,l,r in paths(model,k,L,R,sizes):
            if q==p:
                a = 1. if l is None else np.diagonal(l,axis1=1,axis2=2)[:,:,None]
                b = 1. if r is None else np.diagonal(r,axis1=1,axis2=2)[:,None,:]
                diag[q] += np.sum(a*b,axis=0)
            yield q,p,l,r
    plan = Plan(sizes,recorded(),threads)
    return plan,plan.pack(diag)

def image(model,k,L,R,cores):
    """Full two-site H image. The rightmost index of each factor is compressed."""
    nr = next(iter(cores.values())).shape[0] if cores else 2
    out = {q:np.zeros((nr,n,R.dims[partner(q,model.N)])) for q,n in L.dims.items()}
    for q,p,l,r in paths(model,k,L,R,cores,rect=True):
        a = cores[p]
        for i in range(len(l)):
            if l.shape[1]*a.shape[2] <= a.shape[1]*r.shape[1]:
                out[q] += (l[i]@a)@r[i].T
            else:
                out[q] += l[i]@(a@r[i].T)
    return out
