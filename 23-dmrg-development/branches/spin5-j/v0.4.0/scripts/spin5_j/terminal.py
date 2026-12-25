"""Test the charged last site against explicit local tensors. No chain solve."""
from math import sqrt

# Reuse the benchmark guard that disables ED, including sector enumeration.
from bench import BOUNDARY, save, sweep
import numpy as np
from spin_dmrg.environment import VAC, layout, partner
from spin_dmrg.fusion import dim, fuse, theta


def probe(boundary):
    # One arbitrary isometry column per reachable prefix weight. Only
    # terminal couplings below are expanded in magnetic components.
    N = 6
    frames, dims = {}, {VAC:1}
    for i in range(N-2):
        _, sizes = layout(dims, i, N)
        frames[i+1] = {p:np.eye(n, 1) for p,n in sizes.items()}
        dims = {p:1 for p in sizes}
    _, rows = layout(dims, N-2, N)
    paths, widths = layout({boundary:1}, N-1, N)
    target = (2*N, *boundary[1:3], -boundary[3])
    out = boundary[1:3]
    results = []
    for r, width in sorted(widths.items()):
        q = partner(r,N)
        lam, n = q[1:3], r[0]
        if q not in rows or width != len(paths[r]):
            raise RuntimeError(f"untested terminal sector {r}")
        # R[copy, parent, orbital, dual] is already a total singlet.
        right = np.stack([(v @ theta(lam)).transpose(2,1,0)
                          for v in fuse(out,n)[lam]]) / sqrt(dim(lam))
        left = np.stack([v @ theta(out).T for v in fuse(lam,n)[out]]) / sqrt(dim(out))
        probes = list(np.eye(width))
        if width > 1:
            probes.extend((np.array([3.,-4.])/5, np.array([4.,3.])/5))
        errors = []
        for z in probes:
            a = np.zeros((1,rows[q],width))
            a[0,0,:] = z
            last = sweep.end_sites(N,frames,{q:a},False,boundary=boundary)[-1]
            if set(last)!={(q,n,target,h) for h in range(len(left))}:
                raise RuntimeError("wrong physical terminal couplings")
            coeff = np.column_stack([last[q,n,target,h][:,0] for h in range(len(left))])
            if np.any(coeff[1:]):
                raise RuntimeError("wrong terminal degeneracy index")
            direct = np.einsum("j,jabc->abc",z,right)
            got = np.einsum("h,habc->abc",coeff[0],left)
            errors.append(float(np.linalg.norm(direct-got)))
        if not max(errors)<1.e-11:
            raise ArithmeticError((boundary, r, errors))
        results.append(dict(n=n, lam=lam, width=width, errors=errors))
    return results


if __name__=="__main__":
    records = dict(J=probe(BOUNDARY), T=probe((0,0,0,-4)))
    if not any(r["width"]==2 and len(r["errors"])==4 for r in records["J"]):
        raise ArithmeticError("missing multiplicity-two control")
    save("terminal.json",records)
    for who,rows in records.items():
        errs = [e for r in rows for e in r["errors"]]
        print("TERMINAL", who, len(rows), len(errs), max(errs))
