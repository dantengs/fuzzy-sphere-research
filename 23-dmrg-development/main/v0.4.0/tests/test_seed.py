"""Check the angular energy of the filled determinant projected to a singlet."""
import sys
import numpy as np
from spin_dmrg.seed import Filled
from spin_dmrg.sweep import initial
from spin_dmrg.channels import Model
from spin_dmrg.environment import Block, layout, partner
from spin_dmrg.fastenv import grow
from spin_dmrg.action import prepare
from spin_dmrg.fusion import fuse, theta, dim


def trial(N):
    frames = initial(N,64,123,True)
    models = [Model(N,.957361,g) for g in (0.,8.)]
    right = [Block(),Block()]
    pair = Filled(N)
    dims = right[0].dims
    for k in range(N-1,0,-1):
        paths,sizes = layout(dims,k,N,frames[k] if k>=2 else pair.labels(k))
        few = pair.add(k,paths,sizes)
        if k>=2:
            for q,col in few.items():
                np.testing.assert_allclose(col,frames[k][q][:,0],atol=1e-12,rtol=0)
            projected = frames[k]
        else:
            projected = {q:v[:,None] for q,v in few.items()}
        right = [grow(b,h,k,True,paths,sizes,frames=projected) for b,h in zip(right,models)]
        dims = right[0].dims
    lhs = Block()
    paths,sizes = layout(lhs.dims,0,N,{partner(q,N) for q in dims})
    x = {}
    for q in sizes:
        lam = q[1:3]
        t = fuse((0,0),2)[lam][0][0,1,:]
        x[q] = np.array([[t@theta(lam).T@pair.components[partner(q,N)]/np.sqrt(dim(lam))]])
    values = []
    for b,h in zip(right,models):
        left = grow(lhs,h,0,False,paths,sizes)
        plan,_ = prepare(h,1,left,b,1)
        v = plan.pack(x)
        values.append(v@plan.apply(v)/(v@v)+h.shift)
    print("filled",N,"weight",v@v,"energies",values,"L2",(values[1]-values[0])/8)
    assert abs(values[1]-values[0])<1e-8


if __name__=="__main__":
    trial(int(sys.argv[1]))
