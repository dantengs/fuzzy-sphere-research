"""Common physical Spin(5) supports at the complete central orbital cut.

Both dictionaries use LEFT labels (n,a,b,2Lz). The bits on each side start
at the lowest orbital of that half in model Fock order. Each AB branch
contains bare orthonormal highest components, without singlet CG factors.
"""
from collections import Counter, defaultdict
from operator import index

import numpy as np
from scipy.linalg import svd

from multiplet_bounds import summarize
from spin5_budget import _ranked, branches
from spin5_density import patterns_of
from spin5_intertwine import intertwiners
from spin5_singlet import projected


def _select(blocks, cap, right, ab_cap):
    """One global ranking by multiplet probability in the equal mixture."""
    vectors, weights = {}, {}
    for q, x in blocks.items():
        y = x.transpose(0,2,1) if right else x
        u, s, vh = svd(np.hstack(y), full_matrices=False)
        vectors[q] = u
        weights[q] = np.array([np.sum(v*v, axis=1)*s**2 for v in np.hsplit(vh,2)])
    ranked, _ = _ranked({q:p.mean(axis=0) for q,p in weights.items()})
    kept = Counter()
    ab_size = 0
    for _,q in ranked[:cap]:
        cost = len(branches(*q[1:3]))
        if ab_cap is not None and ab_size+cost > ab_cap:
            break
        kept[q] += 1
        ab_size += cost
    loss = sum(p[:,kept[q]:].sum(axis=1) for q,p in weights.items())
    mass = {q:weights[q][:,:m].sum(axis=1) for q,m in kept.items()}
    return {q:vectors[q][:,:m].copy() for q,m in kept.items()}, loss, mass, ab_size


def _check(parts):
    # Check even distinct parents sharing an AB label and magnetic weight.
    bits = np.unique(np.concatenate([p for p,_ in parts]))
    cols = sum(x.shape[1] for _,x in parts)
    u = np.zeros((len(bits),cols))
    j = 0
    for p,x in parts:
        k = j+x.shape[1]
        u[np.searchsorted(bits,p),j:k] = x
        j = k
    if not np.max(np.abs(u.T @ u - np.eye(cols))) < 1e-10:
        raise ValueError("non-isometric physical support")


def _half(N, right, selected=None):
    orbitals = range(1,N,2) if right else range(1-N,0,2)
    wanted = None if selected is None else {(n,z) for n,_,_,z in selected}
    out = {}
    for (n,z), patterns in patterns_of(orbitals).items():
        if right:
            n,z = 2*N-n,-z
        if wanted is not None and (n,z) not in wanted:
            continue
        # Same occupation and copy order as spin5_density.channels.
        pieces = defaultdict(list)
        for t in patterns:
            bits, isos = intertwiners(t)
            for (a,b), basis in isos.items():
                q = (n,a,b,z)
                if selected is None or q in selected:
                    pieces[q].append((bits, basis))
        check = defaultdict(list)
        for q, entries in pieces.items():
            lam = q[1:3]
            offsets = np.cumsum([0]+[u[lam].shape[1] for _,u in entries])
            w = np.eye(offsets[-1]) if selected is None else selected[q]
            if w.shape[0] != offsets[-1]:
                raise ValueError("occupation multiplicity mismatch")
            out[q] = {}
            for mu in branches(*lam):
                labels = np.concatenate([p[mu] for p,_ in entries])
                order = np.argsort(labels)
                labels = labels[order]
                if np.any(np.diff(labels)<=0):
                    raise ValueError("duplicate Fock configurations")
                mat = np.vstack([u[mu] @ w[offsets[i]:offsets[i+1]]
                                 for i,(_,u) in enumerate(entries)])[order]
                out[q][mu] = labels, mat
                check[mu].append((labels,mat))
        for parts in check.values():
            _check(parts)
    if selected is not None and out.keys() != selected.keys():
        raise ValueError("missing physical support")
    return out


def full(N):
    """Return (left,right) for the entire small-N, internal-singlet space."""
    if N not in (4,6):
        raise ValueError("full supports are only for N=4,6")
    left, right = _half(N,False), _half(N,True)
    keys = sorted(left.keys() & right.keys())
    size = sum(left[q][q[1:3]][1].shape[1]*right[q][q[1:3]][1].shape[1] for q in keys)
    ref = next(r for r in summarize(N)["rows"] if r["group"]=="Spin5" and r["target"]=="pair")
    if size != ref["global_dim"]:
        raise ValueError("incomplete singlet space")
    return tuple({q:side[q] for q in keys} for side in (left,right))


def build(states, target, coeff, cap=6000, ab_cap=None):
    """Project, orthonormalize, select once per side and contract both sides.

    centers[q] has shape (2,kL,kR) and is NOT renormalized after truncation.
    selected and side_loss refer to independent [left,right] rankings. Stop
    each prefix before exceeding cap Spin(5) copies or ab_cap AB branches.
    active counts only matched sectors, without refilling slots. loss is the
    squared error per orthonormalized projected root after both truncations.
    total_loss includes singlet projection in the original root coordinates.
    """
    N = len(states[0])//2
    cap = index(cap)
    ab_cap = None if ab_cap is None else index(ab_cap)
    coeff = np.asarray(coeff)
    if (N not in (4,6,10) or len(states)!=2 or any(len(s)!=2*N for s in states)
            or target != (2*N,0,0,0) or coeff.shape!=(2,2) or np.iscomplexobj(coeff)
            or cap < 1 or (ab_cap is not None and ab_cap < 1)):
        raise ValueError("expected a real AB singlet pair and positive caps")
    gram, blocks = projected(states,target,coeff)
    left, dl, ml, al = _select(blocks,cap,False,ab_cap)
    right, dr, mr, ar = _select(blocks,cap,True,ab_cap)
    sides = (left,right)
    selected = [sum(u.shape[1] for u in side.values()) for side in sides]
    common = left.keys() & right.keys()
    if not common:
        raise ValueError("no common sectors at this cap")
    active_loss = np.array([dl,dr])
    for i,mass in enumerate((ml,mr)):
        for q,p in mass.items():
            if q not in common:
                active_loss[i] += p
    centers = {}
    discarded = np.zeros((2,2))
    for q,x in blocks.items():
        if q in common:
            u,v = left[q],right[q]
            centers[q] = u.T @ x @ v
            x = x - u @ centers[q] @ v.T
        r = x.reshape(2,-1)
        discarded += r @ r.T
    center_gram = sum(x.reshape(2,-1) @ x.reshape(2,-1).T for x in centers.values())
    loss = discarded.diagonal()
    if (not np.max(np.abs(center_gram+discarded-np.eye(2)))<1e-10
            or np.any(loss+1e-10 < active_loss) or np.any(loss > dl+dr+1e-10)):
        raise ValueError("joint projection loss mismatch")
    active = [sum(side[q].shape[1] for q in common) for side in sides]
    active_ab = [sum(side[q].shape[1]*len(branches(*q[1:3])) for q in common) for side in sides]
    # Undo the symmetric orthogonalization for the original pair's loss.
    # The discarded singlet vectors are orthogonal to every nonsinglet.
    w,u = np.linalg.eigh(gram)
    root = (u*np.sqrt(w)) @ u.T
    projection = 1-gram.diagonal()
    total = projection + (root @ discarded @ root).diagonal()
    info = dict(cap=cap, ab_cap=ab_cap, gram=gram.tolist(), projection_loss=projection.tolist(),
                selected=selected, selected_ab=[al,ar], active=active, active_ab=active_ab,
                blocks=len(common), active_side_loss=active_loss.tolist(), total_loss=total.tolist(),
                vector_scalars=sum(x.size//2 for x in centers.values()),
                side_loss=[dl.tolist(),dr.tolist()], loss=loss.tolist(),
                center_gram=center_gram.tolist())
    l,r = (_half(N,i,{q:side[q] for q in common}) for i,side in enumerate(sides))
    return l,r,centers,info
