"""Local intertwiner, completeness and moving-center checks. No checkpoint."""
import argparse
from math import comb, sqrt

import numpy as np
from scipy.sparse import kron, eye

from fsdmrg.spin5 import _roots
from spin_dmrg.fusion import dim, theta, fuse, recouple, irreps, local


def check(sites):
    if not 1<=sites<=6:
        raise ValueError("unsupported test size")
    peak = {}
    def close(name,error):
        worst = float(np.max(abs(error)))
        peak[name] = max(peak.get(name,0.),worst)
        if not worst < 1e-10:
            raise ArithmeticError((name,worst,lam,n,out))

    lam,n,out = None,None,None
    t = np.diag([1.,1.,-1.,-1.])[[2,3,0,1]]
    close("fundamental",theta((1,0))-t)
    close("roots",irreps((1,0))[1]-np.array([r[-1] for r in _roots("G")]))
    for a in range(sites):
        for b in range(a+1):
            lam = a,b
            w,f = irreps(lam)
            close("highest",w[0]-np.array(lam))
            close("rotation",theta(lam)@theta(lam)-(-1)**(a+b)*np.eye(dim(lam)))
            close("invariant",f@theta(lam)+theta(lam)@f.transpose(0,2,1))
            for n in range(5):
                m,g = local(n)
                d = dim(lam)*comb(4,n)
                weights = (w[:,None,:]+m[None,:,:]).reshape(d,2)
                product = [kron(x,eye(len(m)),format="csr")+kron(eye(len(w)),y,format="csr")
                           for x,y in zip(f,g)]
                matrices = []
                for out,channels in fuse(lam,n).items():
                    v,h = irreps(out)
                    for u in channels:
                        c = u.reshape(d,-1)
                        matrices.append(c)
                        for j in range(2):
                            close("intertwine",product[j]@c-c@h[j])
                            close("weights", (weights[:,j,None]-v[None,:,j])*c)
                    r = recouple(lam,n,out)
                    close("recouple",r.T@r-np.eye(len(channels)))
                    rr = np.stack([(z@theta(lam)).transpose(2,1,0)/sqrt(dim(lam))
                                   for z in fuse(out,n)[lam]])
                    ll = np.stack([z@theta(out).T/sqrt(dim(out)) for z in channels])
                    close("transport",np.einsum("ab,aijk->bijk",r,rr)-ll)
                total = np.hstack(matrices)
                assert total.shape==(d,d)
                close("orthogonal",total.T@total-np.eye(d))
            print(lam,dim(lam),peak,flush=True)
    return peak


def test_fusion():
    check(3)


if __name__=="__main__":
    import resource
    parser = argparse.ArgumentParser()
    parser.add_argument("--sites",type=int,default=3)
    print(check(parser.parse_args().sites))
    print("peak_kib",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
