"""Small-n full action in the explicitly projected determinant representation.

Adapted from so3_deep/validation/explicit.py at 0fad80e. The last contraction
retains the full H images to obtain every entry of K, not the squared projection.
No eigenstates, calibration values, or diagonalization are used.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, lcm, prod
from operator import index

__all__ = ["explicit"]

_FLAVORS = tuple(combinations(range(4), 2))
_P = ((0, 3), (1, 2))


def _clean(v):
    return {d: a for d, a in v.items() if a}


def _add(v, w, factor):
    """Return v + factor*w for integer-coordinate vectors."""
    out = v.copy()
    for d, a in w.items():
        out[d] = out.get(d, 0) + factor * a
    return _clean(out)


def _shell(n):
    """Construct the Spin(5) average of the filled 03 determinant.

    The six local amplitudes in order 03,12,01,23,02,13 are
        (1+x, 1-x, u, -conj(u), v, conj(v))/2,
    where (x, Re u, Im u, Re v, Im v) is uniform on S^4.

    Spherical moments follow from pair contractions. A product of 2h
    coordinates has denominator 5*7*...*(5+2h-2). The complex pairs
    contribute (-2)^k k! and 2^l l! after phase balance. The remaining
    x factors have (2j-1)!! possible pairings.

    This evaluates the complete shell directly in integer coordinates.
    """
    local = tuple(
        (1 << a) | (1 << b)
        for a, b in ((0, 3), (1, 2), (0, 1), (2, 3), (0, 2), (1, 3))
    )
    m03, m12, m01, m23, m02, m13 = local

    sphere = [1]
    pairings = [1]
    for h in range(1, n // 2 + 1):
        sphere.append(sphere[-1] * (2 * h + 3))
        pairings.append(pairings[-1] * (2 * h - 1))

    common = sphere[-1]

    @lru_cache(maxsize=None)
    def coefficient(p, q, k, ell):
        total = 0
        for i in range(p + 1):
            for j in range(i % 2, q + 1, 2):
                h = (i + j) // 2
                total += (
                    (-1) ** j
                    * comb(p, i)
                    * comb(q, j)
                    * pairings[h]
                    * (common // sphere[h + k + ell])
                )
        return (
            (-2) ** k
            * 2 ** ell
            * factorial(k)
            * factorial(ell)
            * total
        )

    out = {}
    for word in product(local, repeat=n):
        k = word.count(m01)
        if word.count(m23) != k:
            continue
        ell = word.count(m02)
        if word.count(m13) != ell:
            continue

        a = coefficient(word.count(m03), word.count(m12), k, ell)
        if a:
            # The orbital blocks are already in canonical CAR order.
            det = sum(mask << (4 * i) for i, mask in enumerate(word))
            out[det] = a

    return out, (1 << n) * common


def _tables(n, b):
    """Return parity and determinant metric lookup functions.

    A coordinate v[d] represents the physical amplitude

        sqrt(prod_{occupied ia} b_i) * v[d] / prod_i b_i.

    Each lookup splits the 4n bits into two 2n-bit tables. This also
    works on Python 3.9, which lacks int.bit_count().
    """
    width = 2 * n
    mask = (1 << width) - 1

    signs = [1]
    lower = [1]
    upper = [1]

    for k in range(width):
        signs += [-s for s in signs]
        lower += [w * b[k // 4] for w in lower]
        upper += [w * b[(k + width) // 4] for w in upper]

    def parity(bits):
        return signs[bits & mask] * signs[bits >> width]

    def metric(det):
        return lower[det & mask] * upper[det >> width]

    return parity, metric


def _multiply(a, b):
    cols = tuple(zip(*b))
    return [
        [sum(x * y for x, y in zip(row, col)) for col in cols]
        for row in a
    ]


def _casimir(n, t):
    """Pair L^2 in the binomial gauge at fixed orbital sum t.

    The single-particle ladder coefficients in this gauge are
        L+ |i) = (i+1) |i+1),
        L- |i) = (n-i) |i-1).

    Construct L^2 = L- L+ + M(M+1) directly on the ordered pair
    space. Both exchange parities are present.
    """
    m = n - 1
    pairs = tuple(
        (i, t - i)
        for i in range(max(0, t - m), min(t, m) + 1)
    )
    size = len(pairs)
    c = [[0] * size for _ in range(size)]
    magnetic = t - m

    for k, (i, j) in enumerate(pairs):
        c[k][k] = (
            magnetic * (magnetic + 1)
            + (i + 1) * (m - i)
            + (j + 1) * (m - j)
        )
        if i < m and j > 0:
            c[k + 1][k] = (i + 1) * (m - j + 1)
        if i > 0 and j < m:
            c[k - 1][k] = (j + 1) * (m - i + 1)

    return pairs, c


def _projector(c, spin, n):
    """Exact spectral projector from the complete pair-spin polynomial.

    Every L=0,...,n-1 other than the target enters the product, including
    spins of opposite exchange parity and spins absent from this M block.
    """
    size = len(c)
    p = [[int(i == j) for j in range(size)] for i in range(size)]
    target = spin * (spin + 1)
    den = 1

    for ell in range(n):
        if ell == spin:
            continue
        value = ell * (ell + 1)
        cp = _multiply(c, p)
        p = [
            [x - value * y for x, y in zip(row, old)]
            for row, old in zip(cp, p)
        ]
        den *= target - value

    if _multiply(p, p) != [[den * x for x in row] for row in p]:
        raise ArithmeticError("pair projector idempotence failure")

    if _multiply(c, p) != [[target * x for x in row] for row in p]:
        raise ArithmeticError("pair Casimir eigenvalue failure")

    return tuple(
        tuple(Fraction(x, den) for x in row)
        for row in p
    )


def _kernels(n, b):
    """Build all even-r orbital projectors and a common integer scale."""
    m = n - 1
    kernels = {r: [] for r in range(0, n, 2)}
    scale = 1

    for t in range(2 * m + 1):
        pairs, c = _casimir(n, t)
        size = len(pairs)
        weights = tuple(b[i] * b[j] for i, j in pairs)
        z = comb(2 * m, t)
        scale = lcm(scale, z)

        if sum(weights) != z:
            raise ArithmeticError("contact normalization failure")

        symmetric = [[Fraction(0) for _ in pairs] for _ in pairs]

        for r, blocks in kernels.items():
            spin = m - r
            p = _projector(c, spin, n)

            if sum(p[i][i] for i in range(size)) != int(abs(t - m) <= spin):
                raise ArithmeticError("pair projector rank failure")

            for i in range(size):
                for j in range(size):
                    x = p[i][j]
                    scale = lcm(scale, x.denominator)

                    if weights[i] * x != weights[j] * p[j][i]:
                        raise ArithmeticError("pair metric adjoint failure")

                    if x != p[size - 1 - i][j]:
                        raise ArithmeticError("pair exchange symmetry failure")

                    # Independent contact formula in the same gauge.
                    if r == 0 and x != Fraction(weights[j], z):
                        raise ArithmeticError("contact projector mismatch")

                    symmetric[i][j] += x

            blocks.append((pairs, p))

        # Resolution of the symmetric ordered-pair subspace.
        for i in range(size):
            for j in range(size):
                expected = Fraction(
                    int(i == j) + int(i + j == size - 1), 2
                )
                if symmetric[i][j] != expected:
                    raise ArithmeticError("symmetric pair completeness failure")

    return kernels, scale


def _pair_bits(i, j, flavor):
    """Compile an ordered pair into occupation, parity, and orientation.

    For c_q c_p on occupied sites, or c_p^dagger c_q^dagger on empty
    sites, the CAR sign is the orientation times the parity of occupied
    sites strictly between p and q.
    """
    a, b = flavor
    p = 1 << (4 * i + a)
    q = 1 << (4 * j + b)

    if p < q:
        return p | q, q - 2 * p, 1
    return p | q, p - 2 * q, -1


def _compile(blocks, scale, channels, weights=None, reverse=False):
    """Compile an integer two-pair operator grouped by its first pair.

    channels contains (creation flavor, annihilation flavor, coupling).
    A projector entry already includes the binomial gauge conversion.

    For reverse=True the creation pair acts first, implementing P P^dagger
    with the same physical orbital coefficients as P^dagger P.
    """
    grouped = {}

    for t, (pairs, p) in enumerate(blocks):
        wt = 1 if weights is None else weights[t]
        if not wt:
            continue

        modes = {
            f: tuple(_pair_bits(i, j, f) for i, j in pairs)
            for f in _FLAVORS
        }

        for row, values in enumerate(p):
            for col, x in enumerate(values):
                if not x:
                    continue
                orbital = wt * x.numerator * (scale // x.denominator)

                for target, source, coupling in channels:
                    cm, cg, cs = modes[target][row]
                    am, ag, ass = modes[source][col]

                    first, last = (cm, am) if reverse else (am, cm)
                    required_last = last if reverse else 0

                    # Both parities can be evaluated on the common
                    # intermediate determinant. Their product is the
                    # parity of the symmetric difference of the gaps.
                    grouped.setdefault(first, []).append(
                        (
                            last,
                            required_last,
                            cg ^ ag,
                            orbital * coupling * cs * ass,
                        )
                    )

    return tuple(
        (first, 0 if reverse else first, tuple(paths))
        for first, paths in grouped.items()
    )


def _act(v, operator, parity):
    """Apply compiled CAR transitions, pruning blocked pairs first."""
    out = {}
    get = out.get

    for det, amp in v.items():
        for first, required, paths in operator:
            if det & first != required:
                continue

            middle = det ^ first
            for last, occupied, gap, coefficient in paths:
                if middle & last != occupied:
                    continue

                dest = middle ^ last
                value = amp * coefficient * parity(middle & gap)
                out[dest] = get(dest, 0) + value

    return _clean(out)


def _literal_modes(n, b, scale):
    """Construct literal H directly from normalized contact pair waves.

    Each mode omits its common 1/sqrt(Z_t). Removal contributes b_i b_j
    and creation contributes one. The product carries scale/Z_t.

    Keep the six diagonal modes and the combined 03+12 mode separate.
    """
    m = n - 1

    for t in range(2 * m + 1):
        z = comb(2 * m, t)
        if scale % z:
            raise ArithmeticError("nonintegral contact scale")

        factor = scale // z
        modes = {}

        for a, f in _FLAVORS:
            mode = tuple(
                (
                    1 << (4 * i + a),
                    1 << (4 * (t - i) + f),
                    b[i] * b[t - i],
                )
                for i in range(max(0, t - m), min(t, m) + 1)
            )
            modes[a, f] = mode
            yield 2 * factor, mode

        yield -factor, modes[0, 3] + modes[1, 2]


def _pair_step(v, mode, create, parity):
    """Apply one pair using sequential single-site CAR operations.

    This path computes each prefix sign on the updated determinant,
    independently of the interval-mask implementation in _act.
    """
    out = {}
    get = out.get

    for p, q, weight in mode:
        if create:
            first, second, factor = q, p, 1
        else:
            first, second, factor = p, q, weight

        mask = p | q
        required = 0 if create else mask
        prefix1 = first - 1
        prefix2 = second - 1

        for det, amp in v.items():
            if det & mask != required:
                continue

            middle = det ^ first
            dest = middle ^ second
            sign = parity((det & prefix1) ^ (middle & prefix2))
            out[dest] = get(dest, 0) + amp * factor * sign

    return _clean(out)


def _literal_h(v, modes, parity, metric):
    """Apply scale*H and check its quadratic form through pair norms."""
    out = {}
    energy = 0

    for factor, mode in modes:
        holes = _pair_step(v, mode, False, parity)
        if not holes:
            continue

        energy += factor * sum(
            a * a * metric(d) for d, a in holes.items()
        )

        restored = _pair_step(holes, mode, True, parity)
        for d, a in restored.items():
            out[d] = out.get(d, 0) + factor * a

    out = _clean(out)

    direct = sum(
        a * out.get(d, 0) * metric(d)
        for d, a in v.items()
    )
    if direct != energy:
        raise ArithmeticError("literal Hamiltonian pair-norm failure")

    return out


def _check_norm(v, b, metric):
    """Verify the determinant metric independently by orbital occupation."""
    pop4 = tuple(bin(i).count("1") for i in range(16))
    direct = 0
    lookup = 0

    for det, amp in v.items():
        occupied_weight = prod(
            bi ** pop4[(det >> (4 * i)) & 15]
            for i, bi in enumerate(b)
        )
        direct += amp * amp * occupied_weight
        lookup += amp * amp * metric(det)

    if direct != lookup or (v and direct <= 0):
        raise ArithmeticError("physical determinant norm failure")

    return direct


def _matrices(columns, hcolumns, b, metric):
    """Contract every ordered pair of columns in the physical metric."""
    denominator = prod(b) ** 2
    gram = []
    hamiltonian = []

    for left, left_den in columns:
        bra = {d: a * metric(d) for d, a in left.items()}

        def contract(right):
            ket, right_den = right
            if len(bra) <= len(ket):
                numerator = sum(
                    a * ket.get(d, 0) for d, a in bra.items()
                )
            else:
                numerator = sum(
                    a * bra.get(d, 0) for d, a in ket.items()
                )
            return Fraction(
                numerator, denominator * left_den * right_den
            )

        gram.append([contract(right) for right in columns])
        hamiltonian.append([contract(right) for right in hcolumns])

    for i, (v, den) in enumerate(columns):
        norm = _check_norm(v, b, metric)
        if gram[i][i] != Fraction(norm, denominator * den * den):
            raise ArithmeticError("Gram diagonal normalization failure")

        for j in range(len(columns)):
            if gram[i][j] != gram[j][i]:
                raise ArithmeticError("Gram symmetry failure")
            if hamiltonian[i][j] != hamiltonian[j][i]:
                raise ArithmeticError("Hamiltonian symmetry failure")

    return gram, hamiltonian


def explicit(n):
    """Return raw exact G, B and K for A, all even-r Xr, and D images.

    D = H - (2*n-1)*I.

    Each internal vector is a pair (integer amplitude dictionary,
    positive common denominator). No vector normalization, rank pruning,
    or symmetry-based assignment of matrix entries is performed.

    The full determinant construction is intended for small n. Its
    storage and operation counts grow exponentially.
    """
    n = index(n)
    if n < 2:
        raise ValueError("n must be at least two")

    u = 2 * n - 1
    b = tuple(comb(n - 1, i) for i in range(n))
    parity, metric = _tables(n, b)

    a, a_den = _shell(n)
    kernels, scale = _kernels(n, b)

    # Orthogonal projection implies <A|A> = <F|A>.
    # Check this using the constructed shell, without an analytic norm.
    filled = sum(
        ((1 << 0) | (1 << 3)) << (4 * i)
        for i in range(n)
    )
    a_norm = _check_norm(a, b, metric)
    if a_norm != a.get(filled, 0) * a_den * prod(b) ** 2:
        raise ArithmeticError("Spin(5) shell projection failure")

    singlet_channels = tuple(
        (target, source, 1)
        for target in _P
        for source in _P
    )

    names = ["A"]
    seeds = [(a, a_den)]

    # V_r is a normalized orbital projector. Its flavor realization uses
    # the unnormalized sum P_{r,t} = A_{03,r,t} + A_{12,r,t}.
    # The identity Xr = (mathcal V_r - d_r I) A fixes the raw scale.
    for r in range(0, n, 2):
        operator = _compile(kernels[r], scale, singlet_channels)
        va = _act(a, operator, parity)
        d_r = 2 * (n - 1 - r) + 1
        xr = _add(va, a, -d_r * scale)

        names.append("X" + str(r))
        seeds.append((xr, a_den * scale))

    # Apply both orders of the complete anticommutator on the shell.
    # The reverse path creates the pair before annihilating it.
    q = tuple(
        3 * (t - n + 1) ** 2 - n * (n - 1)
        for t in range(u)
    )
    forward = _compile(
        kernels[0], scale, singlet_channels, weights=q
    )
    reverse = _compile(
        kernels[0], scale, singlet_channels, weights=q, reverse=True
    )

    pd_p = _act(a, forward, parity)
    p_pd = _act(a, reverse, parity)

    # The shell has exactly two particles in every orbital, so its
    # contact-pair commutator vanishes. Check after computing both paths.
    if pd_p != p_pd:
        raise ArithmeticError("shell contact commutator failure")

    stress = _add(pd_p, p_pd, 1)
    names.append("T")
    seeds.append((stress, a_den * scale * 2 * n * (n - 1)))

    # Independent Hamiltonian constructions:
    #   1. Expanded directed flavor transitions using the Casimir kernel.
    #   2. Literal 2 sum A^dagger A - P^dagger P using contact modes.
    h_channels = []
    for target in _FLAVORS:
        for source in _FLAVORS:
            coupling = (
                2 * int(target == source)
                - int(target in _P and source in _P)
            )
            if coupling:
                h_channels.append((target, source, coupling))

    expanded_h = _compile(kernels[0], scale, tuple(h_channels))
    literal_modes = tuple(_literal_modes(n, b, scale))

    def checked_h(column):
        v, den = column
        literal = _literal_h(v, literal_modes, parity, metric)
        expanded = _act(v, expanded_h, parity)

        if literal != expanded:
            raise ArithmeticError("Hamiltonian determinant image mismatch")

        return literal, den * scale

    hseeds = [checked_h(column) for column in seeds]
    images = []

    for (v, den), (hv, hden) in zip(seeds, hseeds):
        if hden != den * scale:
            raise ArithmeticError("Hamiltonian denominator failure")

        dv = _add(hv, v, -u * scale)
        images.append((dv, hden))

    # Independent determinant-level consequence of the filled shell
    # and the literal contact Hamiltonian: DA = -X0.
    da, da_den = images[0]
    x0, x0_den = seeds[1]
    if da_den != x0_den or da != {d: -a0 for d, a0 in x0.items()}:
        raise ArithmeticError("contact crossed-state identity failure")

    columns = seeds + images
    hcolumns = hseeds + [checked_h(column) for column in images]

    gram, hamiltonian = _matrices(columns, hcolumns, b, metric)

    # Check the D-image identity against independently contracted H.
    # This includes scalar/stress cross terms and every image norm.
    count = len(seeds)
    for i in range(2 * count):
        for j in range(count):
            if hamiltonian[i][j] != gram[i][count + j] + u * gram[i][j]:
                raise ArithmeticError("shifted Hamiltonian identity failure")

    # For these columns Q has already been applied. Build the exact D image
    # in the determinant basis before taking any inner products.
    shifted = []
    for (v, den), (hv, hden) in zip(columns, hcolumns):
        if hden != den * scale:
            raise ArithmeticError("inconsistent shift")
        shifted.append((_add(hv, v, -u*scale), hden))
    keep = [i for i in range(2*count) if i%count != count-1]
    full = [shifted[i] for i in keep]
    square, _ = _matrices(full, full, b, metric)
    return dict(n=n,
                G=[[str(gram[i][j]) for j in keep] for i in keep],
                B=[[str(hamiltonian[i][j]-u*gram[i][j]) for j in keep] for i in keep],
                K=[list(map(str,row)) for row in square])
