"""Small-N Fock-space action check for two real Spin(5) singlet centers.

Both halves use the left sector label and the original local 4*m+f bit
order. The oracle packs four columns, never a dense embedding or Hamiltonian.
"""
from math import sqrt
from operator import index

import numpy as np

from fsdmrg import ed, model
from fsdmrg.ab import cg2
from multiplet_bounds import AB, C2, dimension
from spin5_budget import branches
from spin5_intertwine import _root


def _step(bits, mat, seg, j, k):
    """Step k from the highest weight, with j=2s and 1 <= k <= j."""
    n = (int(bits[-1]).bit_length()+3)//4
    targets = []
    for m in range(n):
        i = 4*m + seg
        mask = 5 << i
        targets.append(bits[(bits & mask) == (1 << i)] ^ mask)
    if not any(t.size for t in targets):
        raise ValueError("no allowed lowering transition")
    dst = np.unique(np.concatenate(targets))
    op = _root(n, bits, dst, ((seg+2, seg, 1),))
    return dst, (op @ mat) / sqrt(k*(j-k+1))


def lower(bits, mat, seg, j):
    """Apply S_- / sqrt(2s) to highest columns, seg=0 (A) or 1 (B).

    Output rows are the sorted reachable Fock configurations on this half.
    """
    bits, mat = np.asarray(bits, dtype=np.int64), np.asarray(mat)
    seg, j = index(seg), index(j)
    if (seg not in (0,1) or j < 1 or bits.ndim != 1 or not len(bits)
            or bits[0] < 0 or np.any(np.diff(bits) <= 0) or len(mat) != len(bits)):
        raise ValueError("expected sorted half-chain bits and positive doubled spin")
    return _step(bits, mat, seg, j, 1)


def _ladder(top, seg, j):
    yield j, top
    for k in range(1, j+1):
        top = _step(*top, seg, j, k)
        yield j-2*k, top


def _weights(top, a, b):
    return {(ma,mb):pair for ma,u in _ladder(top,0,a)
            for mb,pair in _ladder(u,1,b)}


def _expand(N, states, left, right, x, y):
    if not x or not (left.keys() == right.keys() == x.keys() == y.keys()):
        raise ValueError("expected common complete singlet supports")
    vectors = np.zeros((len(states),4))
    gram = np.zeros((4,4))
    for q in x:
        lam = q[1:3]
        labels = branches(*lam)
        if not (left[q].keys() == right[q].keys() == set(labels)):
            raise ValueError(f"incomplete branches at {q}")
        shape = (2, left[q][lam][1].shape[1], right[q][lam][1].shape[1])
        if any(z.shape != shape or np.iscomplexobj(z) for z in (x[q], y[q])):
            raise ValueError(f"expected two real center columns at {q}")
        block = np.concatenate((x[q],y[q]), axis=0).astype(float, copy=False)
        flat = block.reshape(4,-1)
        gram += flat @ flat.T
        for mu in labels:
            a,b = mu
            # Symplectic conjugation uses the product of A and B pi rotations
            # in the common real branch gauge of spin5_intertwine.
            amp = sqrt(dimension(a,b,AB) / dimension(*lam,C2))
            rhs = _weights(right[q][mu],a,b)
            for (ma,mb),(lb,L) in _weights(left[q][mu],a,b).items():
                rb,R = rhs[-ma,-mb]
                cg = cg2(a,ma,a,-ma,0,0) * cg2(b,mb,b,-mb,0,0)
                packed = lb[:,None] | (rb[None,:] << (2*N))
                rows = np.searchsorted(states, packed)
                if np.any(rows >= len(states)) or not np.array_equal(states[rows],packed):
                    raise ValueError(f"configuration outside the Fock sector at {q}")
                # Distinct pairs give distinct rows within this update.
                vectors[rows] += (amp*cg) * (L @ block @ R.T).transpose(1,2,0)
    return vectors, gram


def check(N, g, left, right, x, y):
    """Check y=Hx in the full small-N support without solving eigenvalues.

    relative is per input column. casimir is ||C2 v||/||v|| in x0,x1,y0,y1
    order. gram_error scales each discrepancy by the two column norms.
    """
    if N not in (4,6):
        raise ValueError("Fock action checks are limited to N=4,6")
    states = ed.sector_states(N,(2*N,0,0,0))
    vectors, gram = _expand(N,states,left,right,x,y)
    norms = np.sqrt(gram.diagonal())
    if not np.all(norms[:2] > 0):
        raise ValueError("empty input column")
    scale = np.where(norms > 0, norms, 1.0)
    gram_error = np.max(np.abs(vectors.T @ vectors - gram) / np.outer(scale,scale))
    c2 = ed.apply_columns(model.casimir_sp4(N), states, vectors)
    casimir = np.linalg.norm(c2, axis=0) / scale
    ref = ed.apply_columns(model.hamiltonian(N,g), states, vectors[:,:2])
    ref_norm = np.linalg.norm(ref, axis=0)
    absolute = np.linalg.norm(vectors[:,2:] - ref, axis=0)
    relative = absolute / np.where(ref_norm > 0, ref_norm, 1.0)
    info = dict(fock_dim=len(states), relative=relative.tolist(),
                max_relative=float(relative.max()), absolute=absolute.tolist(),
                ref_norm=ref_norm.tolist(), casimir=casimir.tolist(),
                gram_error=float(gram_error))
    if not np.all(np.r_[relative,casimir,gram_error] <= 1e-10):
        raise ValueError(f"Spin(5) Fock action check failed: {info}")
    return info
