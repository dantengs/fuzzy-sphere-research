"""N=4 all-column audit without diagonalization."""
import numpy as np
from fsdmrg import ed,model
from native_action import full,restrict,hw,Plan,reduced_paths,partial,dimension,C2,AB,lift,flat
from native_oracle import _expand


def dense(group,lr):
    l,r = lr
    sizes = {q:(l[q][1].shape[1],r[q][1].shape[1]) for q in sorted(l)}
    paths = list(reduced_paths(4,.957361,group,l,r,partial(dimension,roots=C2 if group=="G" else AB)))
    plan = Plan(sizes,paths,2)
    x = np.eye(plan.size)
    y = np.stack([plan.apply(v) for v in x])
    raw = plan.unpack(x[0])
    z = plan.unpack(np.zeros_like(x[0]))
    for d,s,a,b in paths:
        z[d][:] += raw[s]@b[0].T if a is None else a[0]@raw[s] if b is None else (a@raw[s]@b.transpose(0,2,1)).sum(axis=0)
    print("gemm check",group,np.max(abs(plan.pack(z)-y[0])))
    return y,plan


def run():
    l,r = full(4)
    kl,sl = restrict(l)
    kr,sr = restrict(r)
    g,p = dense("G",(hw(l),hw(r)))
    k,u = dense("K",(kl,kr))
    st = ed.sector_states(4,(8,0,0,0))
    x = {q:np.stack([p.unpack(row)[q] for row in np.eye(p.size)]) for q in p.sizes}
    t = flat(lift(x,kl,kr,sl,sr))
    f = []
    for i in range(0,p.size,2):
        v = {q:y[i:i+2] for q,y in x.items()}
        f.append(_expand(4,st,l,r,v,v)[0][:,:2])
    f = np.hstack(f)
    ref = f.T@ed.apply_columns(model.hamiltonian(4,.957361),st,f)
    labels = [q for q,(a,b) in p.sizes.items() for i in range(a*b)]
    print("AB full",np.max(abs(t@k-ref@t)),"G full",np.max(abs(g-ref)))
    for i,j in zip(*np.nonzero(np.triu(abs(g-ref)>1e-11))):
        print(i,j,labels[i],labels[j],g[i,j],ref[i,j],(t@k@t.T)[i,j])
    if max(np.max(abs(t@k-ref@t)),np.max(abs(g-ref)))>1e-10:
        raise ValueError("full-column test failed")


if __name__=="__main__":
    run()
