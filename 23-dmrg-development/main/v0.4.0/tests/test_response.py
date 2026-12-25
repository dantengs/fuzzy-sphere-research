"""Compare the image norm with an independent unprojected H variance."""
import sys
import numpy as np
from spin_dmrg.seed import response
from spin_dmrg.sweep import end_sites, reachable, unpack
from spin_dmrg.channels import Model
from spin_dmrg.environment import Block, layout, partner
from spin_dmrg.fastenv import grow
from spin_dmrg.action import prepare
from spin_dmrg.fusion import fuse, theta, dim
from spin_dmrg.verify import verify


def trial(N,fill):
    if not 4<=N<=8:
        raise ValueError(N)
    g = .8903705662882018 if N==8 else .957361
    h = Model(N,g,0.)
    left = reachable(N)[0]
    frames,blocks,pair = response(h,512,left,1200702+10000*N if fill else None)
    B = blocks[2]
    paths,sizes = layout(B.dims,1,N,{partner(q,N) for q in left[1]})
    first = pair.add(1,paths,sizes)
    R = grow(B,h,1,True,paths,sizes)
    L = grow(Block(),h,0,False,*layout(Block().dims,0,N))
    plan,_ = prepare(h,1,L,R,2)
    x = {}
    for q,shape in plan.sizes.items():
        r,lam = partner(q,N),q[1:3]
        x[q] = np.zeros(shape)
        if r in first:
            t = fuse((0,0),2)[lam][0][0,1,:]
            x[q][0] = first[r]*(t@theta(lam).T@pair.components[r]/np.sqrt(dim(lam)))
    a = plan.pack(x)
    a /= np.linalg.norm(a)
    b = plan.apply(a)
    b -= a*(a@b)
    duration = np.linalg.norm(b)
    assert duration>1e-7
    sites = end_sites(N,frames,unpack(plan,np.stack((a,b/duration))),True)
    rows = verify(sites,g,2,streamed=True)
    print("N",N,"copies",[sum(f.shape[1] for f in block.values()) for block in frames.values()],
          "response norm",duration,"checks",rows)
    assert abs(duration-rows[0]['H_residual'])<1e-10
    assert max(r['L2_residual'] for r in rows)<1e-8


if __name__=='__main__':
    trial(int(sys.argv[1]),"--fill" in sys.argv)
