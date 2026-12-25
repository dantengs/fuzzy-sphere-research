"""Opt-in two-root Hx via the same row-disjoint native queue as growth."""
import numpy as np

from env_reuse.views import Views
from spin_dmrg.action import paths
from spin_dmrg.environment import partner


class Images(Views):
    """The two roots are untouched operator channels with coefficient I_2.

    Feed each (q,p,i) as a projection with L=l[i].T, R=r[i].T, M=X[p].
    The projector then adds l[i] @ X[p] @ r[i].T to both outputs in order.
    Limit temporary factor references in addition to the native tile guard.
    """
    def image(self,model,k,left,right,cores):
        if self.items:
            raise RuntimeError("unfinished environment growth")
        out = {q:np.zeros((2,n,right.dims[partner(q,model.N)])) for q,n in left.dims.items()}
        coeff = np.eye(2)
        data = {q:np.ascontiguousarray(v) for q,v in cores.items()}
        held = 0
        try:
            for q,p,l,r in paths(model,k,left,right,data,rect=True):
                size = l.nbytes+r.nbytes
                if held+size>16<<20:
                    self.flush()
                    held = 0
                held += size
                for i in range(len(l)):
                    self.project(out[q],coeff,data[p],l[i].T,r[i].T)
            self.flush()
            return out
        finally:
            self.items.clear()
