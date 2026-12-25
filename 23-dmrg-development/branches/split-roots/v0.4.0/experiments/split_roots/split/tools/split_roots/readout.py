"""One- or two-root generalization of boundary.py and observe.spin_mean."""
import numpy as np
from spin_dmrg import channels,environment as env,sweep
from spin_dmrg.exclusion import overlap


def sites(n,state):
    rev,frames,x = state
    return sweep.end_sites(n,frames,x,not rev)


def mean(tensors,g,grow,penalty=0.):
    n = len(tensors)
    h = channels.Model(n,g,penalty)
    block = env.Block()
    for i,site in enumerate(tensors):
        widths = {q:m.shape[1] for (_,_,q,_),m in site.items()}
        paths,dims = env.layout(block.dims,i,n,widths)
        frames = {q:np.zeros((dims[q],width)) for q,width in widths.items()}
        for (p,occ,q,part),matrix in site.items():
            sl = paths[q][p,occ,part]
            frames[q][sl] = matrix
        block = grow(block,h,i,False,paths,dims,frames=frames)
    q = (2*n,0,0,0)
    idx = env.slots(block.names[0,0],q[1:3],q[1:3])
    z = block.mat[q,q]
    gram,ham = z[idx[channels.I,0]],z[idx[channels.H,0]]
    if np.max(abs(gram-np.eye(len(gram))))>1e-9 or np.max(abs(ham-ham.T))>1e-9:
        raise ArithmeticError("bad physical contraction")
    return np.diag(ham)/np.diag(gram)+h.shift


def measure(engine,physical_grow,excluded=None,check=False):
    n = engine.N
    k = n-1 if engine.rev else 1
    left,right = engine.blocks[k-1],engine.blocks[k+1]
    if len(left)!=2 or len(right)!=2 or left[0].dims!=left[1].dims or right[0].dims!=right[1].dims:
        raise ValueError("missing readout boundary")
    al,dl = env.layout(left[0].dims,k-1,n,set(engine.x))
    ar,dr = env.layout(right[0].dims,k,n,{env.partner(q,n) for q in engine.x})
    vals = []
    for model,l,r in zip(engine.models,left,right):
        l1 = sweep.grow(l,model,k-1,False,al,dl)
        r1 = sweep.grow(r,model,k,True,ar,dr)
        plan,_ = sweep.prepare(model,k,l1,r1,engine.threads)
        if set(plan.sizes)!=set(engine.x):
            raise ArithmeticError("boundary support")
        v = sweep.pack(plan,engine.x)
        gram = v@v.T
        matrix = v@np.stack([plan.apply(row) for row in v]).T
        if np.max(abs(gram-np.eye(len(v))))>1e-9 or np.max(abs(matrix-matrix.T))>1e-9:
            raise ArithmeticError("bad boundary state")
        vals.append(np.diag(matrix)/np.diag(gram)+model.shift)
    aux,energy = vals
    penalty = engine.models[0].penalty
    g = engine.models[0].g
    ell = (aux-energy)/penalty
    real = sites(n,engine.state())
    norm = overlap(real,real)
    gram_error = float(np.max(abs(norm-np.eye(len(v)))))
    cross = float(np.max(abs(overlap(sites(n,excluded),real)))) if excluded else gram_error
    density = mean(real,0.,physical_grow)
    slope = (energy-density)/g
    result = dict(aux=aux.tolist(),energy=energy.tolist(),slope=slope.tolist(),L2=ell.tolist(),
                  norm_error=gram_error,overlap=cross)
    if check:
        direct = mean(real,g,physical_grow)
        angular = (mean(real,0.,physical_grow,penalty)-density)/penalty
        result["direct_error"] = float(max(np.max(abs(direct-energy)),np.max(abs(angular-ell))))
        if not result["direct_error"]<1e-8:
            raise ArithmeticError("direct H or L2 check")
    if not max(cross,gram_error)<1e-9 or not np.isfinite([aux,energy,ell,slope]).all():
        raise ArithmeticError(f"full-state norm or overlap {result}")
    return result
