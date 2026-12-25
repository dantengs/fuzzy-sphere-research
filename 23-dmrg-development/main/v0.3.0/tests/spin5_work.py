"""N=10 complete-orbital shape estimates for the released checkpoints.

compare: dense-path cost of one physical H action, vacuum/S singlets only.
Generic contact coupling (here g=0.9437),
minimal exact orbital channels on the unscreened Fock space. See the project
Spin5 fixed-precision notes §§9–10 and recoupling notes C4–C10.
local_dims: two complete active orbitals, vector sizes including J.
Neither estimates block2's two-site queue, the penalized auxiliary operator
or sweep time.
"""
from collections import Counter
from functools import lru_cache
from operator import index

from multiplet_bounds import AB, C2, current_channels, dimension
from spin5_budget import branches


def _restrict(g):
    """Restrict the proposed invariant support, merging repeated K labels."""
    out = Counter()
    for (n, a, b, z), m in g.items():
        for i, j in branches(a, b):
            out[n, i, j, z] += m
    return out


@lru_cache(None)
def _fusion(a, b, op, group):
    """Output multiplicities for a single irreducible orbital channel."""
    if group == AB:
        u, v = op
        return {(i, j): 1 for i in range(abs(a-u), a+u+1, 2)
                for j in range(abs(b-v), b+v+1, 2)}
    if op == (2, 0):
        return current_channels(a, b, C2)
    if op == (0, 0):
        return {(a, b): 1}
    # Sp(4) orthogonal coordinates. The spinor is minuscule. For the
    # vector the zero-weight copy cancels on the a=b Weyl boundary.
    shifts = (((1, 0), (-1, 0), (0, 1), (0, -1)) if op == (1, 0)
              else ((1, 1), (1, -1), (-1, 1), (-1, -1)))
    out = {(a+i, b+j): 1 for i, j in shifts if a+i >= b+j >= 0}
    if op == (1, 1) and a > b:
        out[a, b] = 1
    if sum(dimension(*q, C2) for q in out) != dimension(a, b, C2)*dimension(*op, C2):
        raise ValueError("Spin(5) fusion dimension mismatch")
    return out


def _channels(cut, group):
    h = cut // 2
    width = min(h, 10-h)
    # Neutral 4* x 4 gives 1 + 5 + 10. At transfer t the rectangular
    # orbital Gram matrix has rank width-|t|. A charged channel couples
    # one fermion at orbital i to three on the other side, and vice versa.
    ops = Counter()
    for t in range(1-width, width):
        for op in ((0, 0), (1, 1), (2, 0)):
            for k in branches(*op) if group == AB else (op,):
                ops[0, 2*t, k] += width-abs(t)
    for i in range(max(0, 2*h-9), min(10, 2*h-1)):
        for dn in (-1, 1):
            for k in branches(1, 0) if group == AB else ((1, 0),):
                ops[dn, dn*(2*i-9), k] += 1
    return ops


def _work(left, right, cut, group):
    ops = _channels(cut, group)
    active = left.keys() & right.keys()
    vector = local = paths = mix = neutral = charged = 0
    for q in active:
        n, u, v, z = q
        a, b = left[q], right[q]
        vector += a*b
        local += a*b*(a+b)  # H_L X and X H_R^T, skip identity multiplies
        for (dn, dz, k), copies in ops.items():
            for (i, j), r in _fusion(u, v, k, group).items():
                dst = n+dn, i, j, z+dz
                if dst not in active:
                    continue
                c, d = left[dst], right[dst]
                # tests/perf_reuse.h: two GEMMs, cheaper order for this
                # group. Each intermediate is formed once per outer copy.
                cost, temp = min((c*b*(a+d), c*b), (a*d*(b+c), a*d))
                paths += copies*r
                if dn:
                    charged += copies*r*cost
                else:
                    neutral += copies*r*cost
                # A 1x1 coupling factor can be absorbed into the GEMM.
                if r > 1:
                    mix += copies*r*r*temp
    fma = local + neutral + charged
    return dict(left=sum(left.values()), right=sum(right.values()),
                active_blocks=len(active), vector_scalars=vector,
                operator_families=sum(ops.values())+2, paths=paths,
                local_fma=local, neutral_fma=neutral, charged_fma=charged,
                fma=fma, flops=2*fma, mix_upper=mix)


def _dimension(side, group):
    return sum(m*dimension(a, b, group) for (_, a, b, _), m in side.items())


def _sides(ab_left, ab_right, g_left, g_right):
    ab_left, ab_right, g_left, g_right = (
        {tuple(map(index, q)): index(m) for q, m in counts.items() if m}
        for counts in (ab_left, ab_right, g_left, g_right))
    for side in (ab_left, ab_right, g_left, g_right):
        if any(m < 0 for m in side.values()):
            raise ValueError("negative multiplicity")
    k_left, k_right = _restrict(g_left), _restrict(g_right)
    for g, k in ((g_left, k_left), (g_right, k_right)):
        if _dimension(g, C2) != _dimension(k, AB):
            raise ValueError("restriction did not preserve state count")
    return (ab_left, g_left, k_left), (ab_right, g_right, k_right)


def compare(ab_left, ab_right, g_left, g_right, cut=10):
    """Pass retained AB and Spin(5) multiplicities for both sides.

    All dictionaries use LEFT (particles, a, b, 2Lz) labels, including
    complemented right labels. Only restricted_K/ideal_G compares exactly
    the same proposed support. measured_AB/ideal_G is a conditional estimate
    at a matching spectral budget. It gives no bound on the energy error.
    """
    if cut not in (8, 10, 12):
        raise ValueError("expected an N=10 central complete-orbital cut")
    (ab_left, g_left, k_left), (ab_right, g_right, k_right) = _sides(
        ab_left, ab_right, g_left, g_right)
    ab = _work(ab_left, ab_right, cut, AB)
    g = _work(g_left, g_right, cut, C2)
    k = _work(k_left, k_right, cut, AB)
    return dict(cut=cut, model="N10_singlet_physical_H_per_vector",
                measured_AB=ab, ideal_G=g, restricted_K=k,
                ab_over_g=ab["fma"]/g["fma"] if g["fma"] else None,
                k_over_g=k["fma"]/g["fma"] if g["fma"] else None)


def _grow(side, two_m, group):
    # Exterior powers of the 4: 1, 4, 1+5, 4, 1. Restriction includes
    # two copies of the AB scalar at occupation two.
    orbital = {(n, a, b, n*two_m): 1 for n, a, b in (
        (0, 0, 0), (1, 1, 0), (2, 0, 0), (2, 1, 1), (3, 1, 0), (4, 0, 0))}
    if group == AB:
        orbital = _restrict(orbital)
    out = Counter()
    for (n, a, b, z), m in side.items():
        for (dn, u, v, dz), copies in orbital.items():
            for (x, y), r in _fusion(a, b, (u, v), group).items():
                out[n+dn, x, y, z+dz] += m*copies*r
    if _dimension(out, group) != 16*_dimension(side, group):
        raise ValueError("orbital extension dimension mismatch")
    return out


def _center(left, right, target, group):
    # Self-dual irreps: multiplicity of T in L x R equals that of R in L x T.
    nt, a, b, zt = target
    return sum(m*r*right.get((nt-n, i, j, zt-z), 0)
               for (n, u, v, z), m in left.items()
               for (i, j), r in _fusion(u, v, (a, b), group).items())


def local_dims(ab_left, ab_right, g_left, g_right, target):
    """Reduced coefficients per vector with active block2 sites 8 through 11.

    Pass physical side labels (particles, a, b, 2Lz) outside cuts 8 and 12.
    The right side MUST be the raw suffix, unlike compare. Both active
    orbitals vary at once, so these sizes cannot be compared directly to
    one old two-site update or to the sum of the three overlapping updates.

    For J, G counts reduced copies of the entire Spin(5) adjoint (2,0).
    AB and K select the A triplet (2,0). Magnetic degeneracies are removed
    in all three counts. K restricts the same outer support as G.
    """
    target = tuple(map(index, target))
    if target not in ((20, 0, 0, 0), (20, 2, 0, 2)):
        raise ValueError("expected the N=10 singlet or J target")

    def extend(sides, two_m):
        ab, g, k = sides
        g = _grow(g, two_m, C2)
        k = _grow(k, two_m, AB)
        if _restrict(g) != k:
            raise ValueError("restriction disagrees with orbital fusion")
        return _grow(ab, two_m, AB), g, k

    left, right = _sides(ab_left, ab_right, g_left, g_right)
    ab, g, k = (_center(l, r, target, group) for l, r, group in
                zip(extend(left, -1), extend(right, 1), (AB, C2, AB)))
    if g > k:
        raise ValueError("missing target branch in restricted space")
    return dict(target=target, model="N10_two_orbital_reduced_vector",
                measured_AB=ab, ideal_G=g, restricted_K=k,
                ab_over_g=ab/g if g else None, k_over_g=k/g if g else None)
