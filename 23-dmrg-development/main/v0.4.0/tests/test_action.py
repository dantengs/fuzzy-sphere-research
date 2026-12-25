"""Full small-N Fock verification of every cut, in both sweep directions."""
import sys
import numpy as np
from fsdmrg import ed, model
from spin_dmrg.channels import Model,orbit
from spin_dmrg.environment import VAC,Block,layout,partner
from spin_dmrg.fusion import fuse,theta,dim
from spin_dmrg.action import prepare,image


def spaces(N):
    allq = []
    for rev in (False,True):
        keys = {N if rev else 0:{VAC:1}}
        for s in (range(N-1,-1,-1) if rev else range(N)):
            keys[s+int(not rev)] = layout(keys[s+int(rev)],s,N)[1]
        allq.append(keys)
    return [{q for q in x if partner(q,N) in allq[1][k]}
            for k,x in allq[0].items()]


def expand(paths,sizes,old,site):
    data = {}
    for q,choices in paths.items():
        rows = {}
        for (p,n,h),sl in choices.items():
            cg = fuse(p[1:3],n)[q[1:3]][h]
            for pre,x in old[p].items():
                for j,num in enumerate(orbit(n)):
                    bits = pre | (num << (4*site))
                    z = x@cg[:,j]
                    if np.max(abs(z))>1e-13:
                        if bits not in rows:
                            rows[bits] = np.zeros((sizes[q],dim(q[1:3])))
                        rows[bits][sl] = z
        data[q] = rows
    return data


def check(N,penalty):
    if N not in (4,5,6):
        raise ValueError(N)
    g = .957361
    h = Model(N,g,penalty)
    op = model.hamiltonian(N,g)+model.l_squared(N).scaled(penalty)
    expected = spaces(N)
    bulk = []
    for rev in (False,True):
        history = {}
        B = Block()
        bits = {VAC:{0:np.ones((1,1))}}
        for i in (range(N-1,0,-1) if rev else range(N-1)):
            k = i+int(not rev)
            wanted = {partner(q,N) for q in expected[k]} if rev else expected[k]
            paths,dims = layout(B.dims,i,N,wanted)
            B = B.grow(h,i,rev,paths,dims)
            bits = expand(paths,dims,bits,i)
            history[k] = B,bits
        bulk.append(history)
    states = ed.sector_states(N,(2*N,0,0,0))
    for k in range(1,N):
        L,l = bulk[0][k]
        R,r = bulk[1][k]
        plan,diag = prepare(h,k,L,R,2)
        rng = np.random.default_rng(921+k)
        vec = rng.normal(size=(2,plan.size))
        if N==4:
            vec = np.eye(plan.size)
        y = np.array([plan.apply(x)+h.shift*x for x in vec])
        # Restrict both ket legs, never the bra. The output must equal H on
        # the entire enlarged space, including sectors absent in the input.
        short = {q:(rng.standard_normal((2,a,b))) for j,(q,(a,b)) in enumerate(plan.sizes.items()) if j%3}
        yr = image(h,k,L,R,short)
        for j in range(2):
            x0 = plan.pack({q:short[q][j] if q in short else np.zeros(s) for q,s in plan.sizes.items()})
            np.testing.assert_allclose(plan.pack({q:m[j] for q,m in yr.items()}),plan.apply(x0),rtol=1e-10,atol=2e-10)
        if N==4:
            np.testing.assert_allclose(np.diag(y),diag+h.shift,atol=1e-10)
        phys = np.zeros((len(states),2*len(vec)))
        for q,(a,b) in plan.sizes.items():
            p = partner(q,N)
            sl = plan._offset[q]
            mat = np.vstack((vec,y))[:,sl:sl+a*b].reshape(-1,a,b)
            cg = theta(q[1:3]).T/np.sqrt(dim(q[1:3]))
            for x,U in l[q].items():
                for z,V in r[p].items():
                    c = U @ cg @ V.T
                    if np.max(abs(c))<1e-12:
                        continue
                    j = np.searchsorted(states,x|z)
                    if states[j]!=x|z:
                        raise ArithmeticError("wrong full sector")
                    phys[j] += np.einsum("iab,ab->i",mat,c)
        u,v = np.hsplit(phys,2)
        ref = ed.apply_columns(op,states,u)
        err = np.linalg.norm(v-ref)/np.linalg.norm(ref)
        print("Fock",N,k,penalty,plan.size,err,"abs",np.max(abs(v-ref)),flush=True)
        np.testing.assert_allclose(u.T@u,vec@vec.T,atol=1e-9)
        assert err<1e-10


if __name__=="__main__":
    check(int(sys.argv[1]),0.)
    check(int(sys.argv[1]),8.)
