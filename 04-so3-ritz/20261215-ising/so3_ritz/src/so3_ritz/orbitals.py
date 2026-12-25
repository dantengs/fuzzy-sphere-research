"""Exact orbital contractions for the projected SO(3) Ritz moments.

Conventions
    L = n - 1, B[i] = binom(L, i), D[t] = binom(2L, t).
    Each contact is the maximal-spin projector on two spin-L/2 legs.
    Each directed orbital edge contributes B[i] after its two square
    roots are combined. A collapsed chain of p current vertices adds
    (2*i - L)**p, with the factors of two restored at the public boundary.

Exact reduction
    Resolve one contact into its spin-L components M = t - L. Its
    contracted contribution F(t) is a polynomial of degree at most

        number of J insertions + 2 * number of T insertions.

    To see this, open that contact and couple both pairs of exposed
    legs to spin L. The remaining network is an operator on spin L.
    All ordinary contacts and index contractions are SU(2) intertwiners.
    Each current contributes tensor rank at most one and each stress
    insertion contributes rank at most two.

    In End(V_L), rank k occurs once. Its highest component is L_+**k.
    Taking k commutators with L_- gives the zero component and preserves
    the polynomial degree bound k. On the diagonal, balanced raising
    and lowering factors reduce to polynomials in L_z of this degree.
    Thus the diagonal matrix element is polynomial in M. If the opened
    vertex is T, its own quadratic weight supplies the remaining degree.

    Newton's forward-difference identity therefore sums F(t) over the
    entire contact range exactly using the weights in _trace_weights.
    No fitted cutoff or approximate quadrature is involved.

Scaling
    For the specified words there are at most three contacts and a
    bounded polynomial degree. The bundle convolutions and self-loop
    contractions take O(n**2) integer operations and O(n) working
    storage. The remaining conservation sum takes O(n) operations at
    fixed degree. These bounds exclude arbitrary-precision bit costs.
"""

from fractions import Fraction
from functools import lru_cache
from math import comb, lcm


def _trace_weights(size: int, degree: int) -> tuple[int, ...]:
    """Weights for the exact sum of a polynomial on range(size).

    Sum_t f(t) = Sum_k binom(size, k+1) * Delta**k f(0).
    Expand each forward difference in the original function values.
    """
    if degree >= size - 1:
        return (1,) * size

    return tuple(
        sum(
            (-1) ** (k - t) * comb(k, t) * comb(size, k + 1)
            for k in range(t, degree + 1)
        )
        for t in range(degree + 1)
    )


@lru_cache()
def _bundle(n: int, powers: tuple[int, ...]) -> tuple[int, ...]:
    """Sum parallel directed edges by their total orbital index.

    An empty bundle has only total zero. Convolution counts ordered
    assignments to distinct parallel edges, including identical labels.
    """
    result = (1,)
    for p in powers:
        edge = tuple(
            comb(n - 1, i) * (2 * i - n + 1) ** p
            for i in range(n)
        )
        merged = [0] * (len(result) + n - 1)
        for i, x in enumerate(result):
            for j, y in enumerate(edge):
                merged[i + j] += x * y
        result = tuple(merged)
    return result


@lru_cache()
def _contact(
    n: int,
    kind: str,
    loops: tuple[int, ...],
    degree: int,
) -> tuple[tuple[int, ...], int]:
    """Return integer contact weights and their common denominator.

    The returned index s excludes self-loops. A loop bundle with total
    u contributes once to both sides, so the contact index is s + u.
    """
    L = n - 1
    weights = _trace_weights(2 * L + 1, degree)
    divisors = tuple(comb(2 * L, t) for t in range(len(weights)))
    scale = lcm(*divisors)
    stress_scale = n * L

    raw = []
    for t, (weight, divisor) in enumerate(zip(weights, divisors)):
        value = weight * (scale // divisor)
        if kind == "T":
            value *= 3 * (t - L) ** 2 - stress_scale
        raw.append(value)

    if kind == "T":
        scale *= stress_scale

    kernel = tuple(
        sum(
            loops[u] * raw[s + u]
            for u in range(min(len(loops), len(raw) - s))
        )
        for s in range(len(raw))
    )
    return kernel, scale


def _splits(total: int, left: tuple[int, ...], right: tuple[int, ...]):
    """Enumerate admissible splits of two bundle totals."""
    lower = max(0, total - len(right) + 1)
    upper = min(total + 1, len(left))
    for i in range(lower, upper):
        yield i, left[i] * right[total - i]


@lru_cache()
def _contract(
    n: int,
    kinds: str,
    arcs: tuple[tuple[int, int, int], ...],
) -> Fraction:
    """Contract the contact graph with doubled current weights."""
    if not kinds:
        return Fraction(1)

    # Pad to three vertices with empty bundles and identity kernels.
    # Each arc records its source, destination and current multiplicity.
    bundles = {
        (i, j): _bundle(
            n, tuple(p for a, b, p in arcs if a == i and b == j)
        )
        for i in range(3)
        for j in range(3)
    }

    degree = 2 * kinds.count("T") + sum(p for _, _, p in arcs)
    kernels = [(1,)] * 3
    denominator = 1

    for i, kind in enumerate(kinds):
        # Apply the exact polynomial trace at vertex zero only.
        bound = degree if i == 0 else 2 * n - 2
        kernels[i], scale = _contact(n, kind, bundles[i, i], bound)
        denominator *= scale

    k0, k1, k2 = kernels
    f12 = bundles[1, 2]
    f21 = bundles[2, 1]
    numerator = 0

    # Exclude self-loops from the following bundle totals.
    #
    # At vertex zero let the outgoing totals be a and s-a,
    # and the incoming totals be b and s-b.
    # Set v = total(2 -> 1). Conservation at vertex one fixes
    # total(1 -> 2) = v + a - b. Vertex two then conserves
    # automatically. Its outgoing total is s-b+v.
    for s, w0 in enumerate(k0):
        if not w0:
            continue

        for a, outgoing in _splits(s, bundles[0, 1], bundles[0, 2]):
            if not outgoing:
                continue

            for b, incoming in _splits(s, bundles[1, 0], bundles[2, 0]):
                if not incoming:
                    continue

                delta = a - b
                lower = max(0, -delta)
                upper = min(len(f21), len(f12) - delta)

                inner = sum(
                    f21[v]
                    * f12[v + delta]
                    * k1[a + v]
                    * k2[s - b + v]
                    for v in range(lower, upper)
                )
                numerator += w0 * outgoing * incoming * inner

    return Fraction(numerator, denominator)


def orbital(
    n: int,
    word: str,
    edges: tuple[tuple[int, int], ...],
) -> Fraction:
    """Return the exact orbital sum of a directed Wick multigraph.

    Vertices are numbered from zero in word order. An edge (a, b)
    connects a creation leg of a to an annihilation leg of b.

    H contributes the contact kernel. T contributes the same kernel
    multiplied by q_t / (n*(n-1)). J contributes orbital m times the
    identity on orbital indices.

    Flavor coefficients, Wick signs, Hamiltonian shifts and orientation
    integrals belong to the caller.
    """
    if type(n) is not int:
        raise TypeError("n must be an integer")
    if n < 2:
        raise ValueError("n must be at least two")
    if not isinstance(word, str):
        raise TypeError("word must be a string")
    if any(kind not in "HTJ" for kind in word):
        raise ValueError("unknown vertex type")

    contacts = [i for i, kind in enumerate(word) if kind != "J"]
    if len(contacts) > 3:
        raise ValueError("at most three contact vertices are supported")

    outgoing = [[] for _ in word]
    indegree = [0] * len(word)

    for a, b in edges:
        if type(a) is not int or type(b) is not int:
            raise TypeError("vertex indices must be integers")
        if not (0 <= a < len(word) and 0 <= b < len(word)):
            raise ValueError("vertex index outside word")
        outgoing[a].append(b)
        indegree[b] += 1

    for i, kind in enumerate(word):
        expected = 1 if kind == "J" else 2
        if indegree[i] != expected or len(outgoing[i]) != expected:
            raise ValueError("incorrect incoming or outgoing degree")

    # A current identifies its two orbital indices. Every current lies
    # on exactly one contact-to-contact chain or a current-only cycle.
    index = {vertex: i for i, vertex in enumerate(contacts)}
    remaining = {i for i, kind in enumerate(word) if kind == "J"}
    arcs = []

    for source in contacts:
        for target in outgoing[source]:
            power = 0
            while word[target] == "J":
                remaining.remove(target)
                power += 1
                target = outgoing[target][0]
            arcs.append((index[source], index[target], power))

    # A current-only cycle has a single free orbital index and no B
    # factor. Different cycles have independent orbital sums.
    trace = 1
    while remaining:
        vertex = next(iter(remaining))
        power = 0
        while vertex in remaining:
            remaining.remove(vertex)
            power += 1
            vertex = outgoing[vertex][0]
        trace *= sum((2 * i - n + 1) ** power for i in range(n))

    kinds = "".join(word[i] for i in contacts)
    doubled = _contract(n, kinds, tuple(sorted(arcs)))
    return doubled * Fraction(trace, 2 ** word.count("J"))
