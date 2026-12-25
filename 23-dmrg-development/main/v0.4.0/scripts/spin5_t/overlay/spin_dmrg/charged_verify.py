"""Read a J or T state via paired SU(2) path QR, reflecting left-ending T states."""
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from fsdmrg import ab, model, verify_reduced as qr
from .sweep import end_sites
from .verify import paths


def state(N,frames,x,boundary,*,reflect=False):
    """Select the normalized physical highest weight after spectator removal."""
    if boundary not in ((0,2,0,-2),(0,0,0,-4)) or any(m.shape[0]!=1 for m in x.values()):
        raise ValueError("expected one J or T state")
    target = (2*N,*boundary[1:3],boundary[-1] if reflect else -boundary[-1])
    sites = end_sites(N,frames,x,reflect,boundary=boundary)
    return paths(sites,target=target),target


def check(d,states,target,g,*,columns=qr._columns,pair=False):
    """Apply the original physical scalar MPOs without the spectator or a penalty."""
    n = target[0]//2
    result = {}
    operators = [("H",lambda:model.hamiltonian(n,g)),
                 ("L2",lambda:model.l_squared(n)),
                 ("C2",lambda:model.casimir_sp4(n))]
    if pair:
        operators.append(("P", lambda:model.pair_interaction(n)))
    for name,build in operators:
        t = perf_counter()
        op = qr._raw_mpo(d,name,build)
        x,y = columns(states,target,op,skip_wide=True)
        length = float(np.linalg.norm(x))
        if not abs(length-1.)<1.e-8:
            raise ArithmeticError(f"non-normal physical {name} state {length}")
        x,y = x/length,y/length
        mean = float(np.sum(x*y))
        residual = float(np.linalg.norm(y-mean*x))
        if not np.isfinite(mean+residual):
            raise ArithmeticError(f"non-finite {name} check")
        result.update({name:mean,name+"_residual":residual,name+"_norm":length,
                       name+"_seconds":perf_counter()-t})
        del x,y,op
    return result


def measure(solver,g,threads,*,columns=qr._columns):
    """Read the last rightward sweep. solver.rev indicates the NEXT direction."""
    if not solver.rev:
        raise ValueError("finish on the right before removing the boundary multiplet")
    n = solver.N
    boundary, = solver.blocks[n][0].dims
    states,target = state(n,solver.frames,solver.x,boundary)
    with TemporaryDirectory(prefix="charged-ab-") as scratch:
        d = ab.make_driver(n,*target[1:],scratch=scratch,n_threads=threads,
                           n_mkl_threads=1,stack_mem=1<<30)
        return check(d,states,target,g,columns=columns)
