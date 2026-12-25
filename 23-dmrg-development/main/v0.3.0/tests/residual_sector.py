"""Independent physical-basis check of the identified extremal N=8 block.

At each cut 6..10 the left eight particles have 2Lz=-46, one step
above a filled pair of orbitals. Its two SU(2)xSU(2) singlets are the
flavour traces of the 1->2 particle-hole excitation, one for each doublet.
The right half is the reflected 6->5 excitation. Sites 6..9 stay empty.
"""
import numpy as np

from fsdmrg import ed, model, paired, verify_state
from residual_spaces import CUTS, parts

Q = (8, 0, 0, -46)


def basis():
    closed = np.array([0xff0000ff], dtype=np.int64)
    states, vectors = [], []
    for f in range(4):
        a, s, ok = ed._annihilate(closed, 1., 4+f)
        a, s, ok2 = ed._create(a, s, 8+f)
        for g in range(4):
            b, t, ok3 = ed._annihilate(a, s, 24+g)
            b, t, ok4 = ed._create(b, t, 20+g)
            if not (ok and ok2 and ok3 and ok4):
                raise ValueError("bad shell")
            states.append(b.item())
            vec = np.zeros(4)
            vec[2*(f%2)+g%2] = t.item()/2
            vectors.append(vec)
    w = np.stack(vectors)
    if not np.array_equal(w.T @ w, np.eye(4)):
        raise ValueError("singlets not orthonormal")
    return np.array(states), w


def neighborhood(bits, ops):
    # Invert each monomial by XOR. Selection by charge only enlarges the
    # one-step set. ed.apply_columns enforces occupancies and signs.
    masks = {0}
    for op in ops.values():
        for term in (*op.one, *op.two):
            masks.add(int(np.bitwise_xor.reduce([1 << i for i in term])))
    candidates = np.unique(bits[:, None] ^ np.array(sorted(masks)))
    occ = (candidates[:, None] >> np.arange(32)) & 1
    return candidates[np.all(occ @ np.array(model.charges(8)).T == [16, 0, 0, 0], axis=1)]


def check(d, kets, rec, g, ranks):
    build = paired.op_builders(8, g)
    ops = {k:build[k]() for k in ("H", "L2", "C2")}
    seed, w = basis()
    st = neighborhood(seed, ops)
    idx = np.searchsorted(st, seed)
    if not np.array_equal(st[idx], seed):
        raise ValueError("missing original row")
    x = np.column_stack([verify_state._expand(d, ket, f"SP{r}", st, (16, 0, 0, 0))
                         for r, ket in enumerate(kets)]) @ np.asarray(rec["coeff"])

    def block(v):
        return (w.T @ v[idx]).T.reshape(2, 2, 2)

    psi = block(x)
    u, sl, _ = np.linalg.svd(np.hstack(psi), full_matrices=False)
    v, sr, _ = np.linalg.svd(np.hstack(psi.transpose(0, 2, 1)), full_matrices=False)
    ds = {c:ranks[c].get(Q, 0) for c in CUTS}
    if min(ds.values()) < 1 or max(ds.values()) > 2:
        raise ValueError("inconsistent saved dimension")
    out = dict(configs=len(st), q=Q, right_dims=ds, state=psi.tolist(),
               sigma_L=sl.tolist(), sigma_R=sr.tolist(), operators={})
    # Use whole-state Rayleigh quotients; a restricted subvector must
    # never be separately normalized or used for an energy estimate.
    r = {k:block(ed.apply_columns(op, st, x))-psi*np.asarray(
        rec["energies" if k=="H" else k])[:, None, None] for k, op in ops.items()}
    r["aux"] = r["H"] + 8*(r["L2"] + r["C2"])
    for k, y in r.items():
        row = dict(residual=y.tolist(), norm=np.linalg.norm(y, axis=(1, 2)).tolist())
        for rank in sorted(set(ds.values())):
            if sr[rank-1] < 1e-14 or (rank < 2 and sr[rank] > 1e-13):
                continue  # rank alone cannot identify an unpopulated direction
            z = parts(y, u[:, :1], v[:, :rank])
            row[f"outside_R{rank}"] = np.sqrt(z[:, 2:].sum(axis=1)).tolist()
        out["operators"][k] = row
    return out
