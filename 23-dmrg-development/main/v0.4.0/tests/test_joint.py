"""Verify every N=4,6 full outer basis against an independent H+8L² sweep."""
import sys
from time import monotonic
import numpy as np

from spin_dmrg.action import prepare
from spin_dmrg.environment import layout,partner
from spin_dmrg.fastenv import grow
from spin_dmrg.joint import constrained,gram_blocks,nullspace
from spin_dmrg.sweep import Sweeps,peak,reachable


def run(N):
    if N not in (4,6):
        raise ValueError(N)
    g = .957361
    args = N,g,2,1200702+10000*N,1024,0
    opts = dict(joint_full=True)
    joint = Sweeps(*args,**opts,joint=True)
    reference = Sweeps(*args,**opts)
    left,right = reachable(N)
    rng = np.random.default_rng(N+4558)
    roots = None
    for k in range(1,N):
        start = monotonic()
        valid = {q for q in left[k] if partner(q,N) in right[k]}
        # Fixed M=0 minus fixed M=1 multiplicities count the L=0 singlets.
        rank = sum(m*(right[k].get(partner(q,N),0)-
                      right[k].get((*partner(q,N)[:3],2-q[3]),0)) for q,m in left[k].items())
        def expand(scan):
            a,b = scan.blocks[k-1],scan.blocks[k+1]
            al = layout(a[0].dims,k-1,N,valid)
            ar = layout(b[0].dims,k,N,{partner(q,N) for q in valid})
            blocks = [(grow(l,h,k-1,False,*al),grow(r,h,k,True,*ar))
                      for l,r,h in zip(a,b,scan.models)]
            scan.blocks[k] = [l for l,r in blocks]
            return blocks
        angular,physical = expand(joint)
        aux, = expand(reference)
        h = joint.models[1]
        plan,d = prepare(h,k,*physical,2)
        base,_ = prepare(reference.models[0],k,*aux,2)
        assert plan._offset==base._offset
        def gram(x):
            return ((base.apply(x)+reference.models[0].shift*x)-(plan.apply(x)+h.shift*x))/8.
        a,b,starts,bound = gram_blocks(joint.models[0],k,*angular,plan)
        t = monotonic()
        widths = {n:len(m) for n,m in a.items()}
        def layer(n):
            return slice(starts[n],starts[n]+widths[n])
        probe = rng.standard_normal(plan.size)
        y = np.zeros_like(probe)
        for n,m in a.items():
            y[layer(n)] += m@probe[layer(n)]
        for n,m in b.items():
            y[layer(n)] += m@probe[layer(n-1)]
            y[layer(n-1)] += m.T@probe[layer(n)]
        err = float(np.linalg.norm(y-gram(probe)))
        assert err<1e-9,err
        z,stats = nullspace(a,b,starts,2*k)
        if rank!=stats["rank"]:
            raise ArithmeticError((rank,stats))
        leakage = max(np.linalg.norm(gram(v)) for v in z.T)
        assert leakage<1e-9,leakage
        values,x,info = constrained(plan,d,None,z,h.shift,1e-9,32)
        full = [np.linalg.norm(plan.apply(v)+(h.shift-e)*v) for v,e in zip(x,values)]
        if max(full)>1e-8:
            raise ArithmeticError(("physical H residual",full))
        if roots is None:
            roots = values
        np.testing.assert_allclose(values,roots,atol=1e-9,rtol=0)
        print("verified",N,k,plan.size,stats,"reference error",err,"L²",leakage,
              "physical",values,full,"build",t-start,"all",monotonic()-start,
              "peak KiB",peak(),flush=True)


if __name__=="__main__":
    run(int(sys.argv[1]))
