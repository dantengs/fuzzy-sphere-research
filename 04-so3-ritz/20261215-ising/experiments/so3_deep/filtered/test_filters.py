"""Synthetic filters only. No Hamiltonian, many-body states or spectrum."""
import sys
from pathlib import Path
if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
sys.path.insert(0,str(Path(__file__).resolve().parent))
import math
import numpy as np
from filters import grids,coefficients,apply,LABELS


def test_grid():
    # Obtain allowed labels independently from occupation bounds and
    # Cartan integers (n0-n3 >= n1-n2 >= 0, equal parity).
    count = 0
    for n in range(3,13):
        lmax = sum(sorted([2*i+1-n for i in range(n)]*4)[-2*n:])//2
        g,c = grids(n)
        assert g==tuple(l*l+l for l in range(lmax+1))
        # Test the superset, including weights not realizable at half filling.
        values = {(u*u+v*v+4*u+2*v)//4 for u in range(2*n+1)
                  for v in range(u+1) if u+v<=2*n and (u-v)%2==0}
        assert c==tuple(sorted(values))
        for grid in (g,c):
            x = np.array(grid,dtype=float)
            z = 2.*x/x[-1]-1.
            for t in set(row[int(grid==c)] for row in LABELS.values()):
                a = coefficients(grid,t)
                test = np.column_stack([np.sin(x+1.),np.cos(x+1.)])
                y = test-apply(a,lambda v:z[:,None]*v,(x[:,None]-t)*test)
                truth = (x[:,None]==t)*test
                assert np.max(np.abs(y-truth))<1.e-10
                for xx,zz in zip(x,z):
                    s = math.fsum(v*math.cos(k*math.acos(zz)) for k,v in enumerate(a))
                    assert abs(1-(xx-t)*s-float(xx==t))<1.e-10
                count += 1
    return count


if __name__=="__main__":
    try:
        print("SYNTHETIC FILTERS PASS",test_grid())
    except BaseException as exc:
        tb = exc.__traceback__
        while tb.tb_next:
            tb=tb.tb_next
        print("BLOCKED",type(exc).__name__,tb.tb_lineno)
        sys.exit(1)
