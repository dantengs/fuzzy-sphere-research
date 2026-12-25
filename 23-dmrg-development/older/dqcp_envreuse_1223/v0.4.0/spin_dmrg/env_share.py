"""Opt-in reuse of physical and auxiliary channels on the advancing side.

Only the already-truncated square blocks are eligible. Nothing here is used
to evaluate the full-state observables. Units and signs follow channels.py.
"""
from collections import defaultdict
from time import perf_counter

import numpy as np

from .channels import I
from .environment import delta


def fields(model, site, reverse):
    """Group the *pruned* graph by child field, keeping actual local words."""
    outputs = defaultdict(dict)
    for (d,e),edges in model.edges(site,reverse).items():
        for (target,source),terms in edges.items():
            outputs[d,target][e,source] = terms
    return outputs


def match(physical, auxiliary, site, reverse, parents):
    """Induction from the vacuum. Matching names alone are insufficient.

    For a given orbital and direction the parity sign and the recoupling
    map are fixed by the parent charges, growth paths and fields. Match all
    sources recursively, preserving the numerical coefficients, local words,
    component masks, and multiplicities. A transfer d is reusable only when
    both graphs have the same entire set of matched fields in that group.
    """
    a = fields(physical, site, reverse)
    b = fields(auxiliary, site, reverse)
    common = {k for k,v in a.items() if b.get(k)==v and parents.issuperset(v)}
    all_keys = a.keys() | b.keys()
    safe = {d for d,_ in all_keys} - {d for d,_ in all_keys-common}
    return common, safe


class Advancing:
    """Own only per-site metadata. Do not keep previous numerical frames."""

    def __init__(self, auxiliary, physical, tol=1e-12):
        if auxiliary.N!=physical.N or auxiliary.g!=physical.g or physical.penalty!=0:
            raise ValueError("different models or nonphysical growth")
        self.auxiliary, self.physical = auxiliary, physical
        self.tol = tol
        self.groups = {}
        self.skipped = self.fallbacks = self.calls = 0
        self.local_labels = self.inherited_labels = 0
        self.shared_bytes = self.total_bytes = 0
        self.seconds = self.max_defect = 0.

    def transfers(self, site, reverse):
        if (site,reverse) not in self.groups:
            parents = {((0,0),I)}
            for s in (range(self.physical.N-1,site-1,-1) if reverse else range(site+1)):
                key = s,reverse
                if key not in self.groups:
                    self.groups[key] = match(self.physical,self.auxiliary,s,reverse,parents)
                parents = self.groups[key][0]
        return self.groups[site,reverse][1]

    def advance(self, grow, args, frames, basis, small, aux):
        t = perf_counter()
        parent,h,s,reverse,paths,_ = args
        if h is not self.physical:
            raise ValueError("wrong physical model")
        self.calls += 1
        # W and U(U^T W) may differ near a numerical rank boundary. Keep
        # the normal growth in that case. No matrix inversion or fit.
        defect = 0.
        direct = set()
        if basis is not None:
            for q,w in frames.items():
                error = float(np.max(np.abs(w-basis[q]@small[q])))
                if not np.isfinite(error):
                    raise ArithmeticError("nonfinite frame")
                defect = max(defect,error)
                if error>self.tol:
                    direct.add(q)
        self.max_defect = max(self.max_defect,defect)
        self.local_labels += len(direct)
        # Even exact local closure cannot repair an incompatible parent
        # gauge. Propagate distrust along every structurally possible path.
        prior = getattr(parent,"direct_labels",())
        if prior:
            inherited = {q for q in frames if any(p in prior for p,_,_ in paths[q])}
            self.inherited_labels += len(inherited-direct)
            direct.update(inherited)
        self.fallbacks += bool(direct)
        safe = self.transfers(s,reverse) if len(direct)<len(frames) else frozenset()
        out = grow(*args,frames=frames,exclude=safe,direct=direct)
        out.direct_labels = frozenset(direct)
        if out.dims!=aux.dims or any(out.names[d]!=aux.names[d] for d in safe):
            raise ArithmeticError("incompatible shared environment")
        fresh = sum(m.nbytes for m in out.mat.values())
        shared = 0
        for key,m in aux.mat.items():
            if delta(*key) in safe and key[0] not in direct and key[1] not in direct:
                if key in out.mat:
                    raise ArithmeticError("unexpected duplicate transfer")
                m.setflags(write=False)
                out.mat[key] = m
                shared += m.nbytes
        self.shared_bytes += shared
        self.total_bytes += shared+fresh
        self.seconds += perf_counter()-t
        return out
