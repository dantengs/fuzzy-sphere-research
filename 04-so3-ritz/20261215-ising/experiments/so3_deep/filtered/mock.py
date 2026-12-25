"""Exercise both polynomial recurrences on artificial simultaneous eigenvectors."""
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp

from control_replay import filters_for, repaired
from filters import grids, LABELS, Projector
from test_filters import test_grid


def check():
    if np.finfo(np.longdouble).nmant<=np.finfo(float).nmant:
        raise ArithmeticError("extended precision")
    assert test_grid()==50
    cases = 0
    for n in range(3,8):
        l,c = grids(n)
        # Every label occurs in both eigenspaces of the swap.
        v = np.array([(a,b) for a in l for b in c for _ in (0,1)],dtype=float)
        d = len(v)
        swap = np.arange(d)^1
        mats = [sp.diags(np.sqrt(x),format="csr") for x in v.T]
        model = SimpleNamespace(n=n,parity=swap,angular=[mats[0]],spin=[mats[1]],
            squared=lambda modes,x: sum(m.T@(m@x) for m in modes))
        second = SimpleNamespace(n=n,basis=np.arange(d),l=mats[0],casimir=[(1.,mats[1])],
            ph=swap,actions=lambda x: (m.T@(m@x) for m in mats))
        x = np.column_stack((np.sin(1.+np.arange(d)),np.cos(2.*np.arange(d))))
        for tag,(a,b,p) in LABELS.items():
            truth = np.where(((v[:,0]==a)&(v[:,1]==b))[:,None],(x+p*x[swap])*.5,0.)
            forward = Projector(model,tag)(x)
            reverse = repaired(second,list(filters_for(second,tag)),p,x)
            assert np.linalg.norm(truth)>0
            assert np.max(abs(forward-truth))<1.e-10
            assert np.max(abs(reverse-truth))<1.e-10
            assert np.max(abs(forward-reverse))<1.e-10
            cases+=1
    return cases


if __name__=="__main__":
    print("SYNTHETIC JOINT PASS",check(),"LONG DOUBLE BITS",np.finfo(np.longdouble).nmant)
