"""validation/shell.py — independent, exhaustive small-N shell reference.

Conventions
* The shell integral uses the original six local pair amplitudes.
* H = 2 sum A_fg^dagger A_fg - P^dagger P, summed over t.
* P = A_03 + A_12, without a further flavor normalization.
* Both orders of the stress anticommutator act on the complete shell.
* Independent factored and expanded Hamiltonian applications check K02=K11.
* Arithmetic is rational through the final reduction.
"""

from bisect import bisect_left
from fractions import Fraction
from itertools import combinations, product
from math import comb, factorial, prod
from operator import index

__all__ = ["shell_moments"]

_SINGLET = ((0, 3), (1, 2))


def _shell(n):
    """Integrate each occupied-shell coefficient over the uniform S^4.

    Put y=(1+x)/2 and r=|a|^2/(1-x^2). Their independent densities
    are 6y(1-y) and 1 on [0,1]. The two complex phases are uniform.
    Phase balance requires equal counts of 01/23 and of 02/13.

    For counts p,q,k,k,l,l in order 03,12,01,23,02,13, the integrand
    after phase averaging is
        (-1)^k y^(p+k+l) (1-y)^(q+k+l) r^k (1-r)^l.
    Both remaining integrals are elementary beta integrals.
    """
    vac, phi, current = {}, {}, {}
    fact = factorial
    for word in product(combinations(range(4), 2), repeat=n):
        k = word.count((0, 1))
        l = word.count((0, 2))
        if k != word.count((2, 3)) or l != word.count((1, 3)):
            continue

        p, q = word.count((0, 3)), word.count((1, 2))
        h = k + l
        amp = Fraction(
            6 * (-1)**k * fact(k) * fact(l)
            * fact(p + h + 1) * fact(q + h + 1),
            fact(h + 1) * fact(n + 3),
        )
        det = tuple(4*j + f for j, pair in enumerate(word) for f in pair)
        vac[det] = amp

        charge = sum((1, -1, -1, 1)[i % 4] for i in det)
        twice_j = sum(
            (2*(i // 4) - n + 1) * (1, 1, -1, -1)[i % 4]
            for i in det
        )
        if charge:
            phi[det] = amp * charge
        if twice_j:
            current[det] = amp * twice_j / 2

    return vac, phi, current


def _contacts(b):
    """Construct normalized orbital contact modes in rational coordinates.

    Write b_a=binom(n-1,a), Z_t=binom(2n-2,t). The physical CG is
        u_ab = sqrt(b_a b_b / Z_t),  a+b=t.

    Represent a physical determinant coefficient by D(det)*v[det], with
        D(det) = sqrt(prod_{i in det} b_{i//4}) / prod_a b_a.
    D is one on the initial shell. In these coordinates each removal
    has weight b_a b_b/sqrt(Z_t) and each creation 1/sqrt(Z_t).
    Each two-pair product therefore has a common denominator Z_t.
    The physical inner product restores D(det)^2.
    """
    m = len(b) - 1
    for t in range(2*m + 1):
        z = comb(2*m, t)
        orbital = tuple(
            (a, t-a, b[a] * b[t-a])
            for a in range(max(0, t-m), min(m, t) + 1)
        )
        if sum(w for _, _, w in orbital) != z:
            raise ArithmeticError("contact normalization failure")

        modes = {
            (f, g): tuple((4*a + f, 4*c + g, w) for a, c, w in orbital)
            for f, g in combinations(range(4), 2)
        }
        singlet = modes[0, 3] + modes[1, 2]
        yield z, modes, singlet


def _pair(v, mode, create):
    """Apply a pair, omitting its common 1/sqrt(Z_t).

    Determinants are increasing tuples of canonical orbital-flavor indices.
    Every elementary CAR operation uses the updated occupation list.
    """
    out = {}
    for i, j, weight in mode:
        order = (j, i) if create else (i, j)
        for det, amp in v.items():
            occupied = list(det)
            factor = 1 if create else weight
            for site in order:
                pos = bisect_left(occupied, site)
                present = pos < len(occupied) and occupied[pos] == site
                if present == create:
                    break
                if pos % 2:
                    factor = -factor
                if create:
                    occupied.insert(pos, site)
                else:
                    occupied.pop(pos)
            else:
                key = tuple(occupied)
                out[key] = out.get(key, 0) + factor * amp
    return {d: a for d, a in out.items() if a}


def _add_product(out, v, first, second, coefficient, create_first=False):
    """Accumulate a two-pair action in chronological application order."""
    intermediate = _pair(v, first, create_first)
    image = _pair(intermediate, second, not create_first)
    for det, amp in image.items():
        out[det] = out.get(det, 0) + coefficient * amp


def _stress(v, contacts, n):
    out = {}
    for t, (z, _, p) in enumerate(contacts):
        q = 3*(t - n + 1)**2 - n*(n - 1)
        scale = Fraction(q, 2*n*(n - 1)*z)
        _add_product(out, v, p, p, scale, create_first=False)  # P† P
        _add_product(out, v, p, p, scale, create_first=True)   # P P†
    return {d: a for d, a in out.items() if a}


def _c(v, contacts, expanded=False):
    """Apply C=H/(2n-1)-I, retaining all reachable determinants."""
    out = {d: -a for d, a in v.items()}
    u = len(contacts)
    for z, modes, p in contacts:
        scale = Fraction(1, u*z)
        if expanded:
            # Directed flavor transitions, independently of P†P grouping.
            for f, source in modes.items():
                for h, target in modes.items():
                    coupling = 2 * int(f == h)
                    if f in _SINGLET and h in _SINGLET:
                        coupling -= 1
                    if coupling:
                        _add_product(out, v, source, target, coupling * scale)
        else:
            # Density and singlet operators acting separately.
            for mode in modes.values():
                _add_product(out, v, mode, mode, 2 * scale)
            _add_product(out, v, p, p, -scale)
    return {d: a for d, a in out.items() if a}


def shell_moments(n: int) -> dict[str, tuple[Fraction, ...]]:
    """Return unnormalized physical moments for small n >= 2.

    vac, phi, J are ordered (K00, K01, K02, K11, K12).
    T is ordered (K00, K01). Shell enumeration costs 6**n.
    """
    n = index(n)
    if n < 2:
        raise ValueError("n must be at least two")

    b = tuple(comb(n - 1, a) for a in range(n))
    contacts = tuple(_contacts(b))
    denominator = prod(b)**2

    def inner(left, right):
        total = Fraction(0)
        for det, amp in left.items():
            if det in right:
                metric = prod(b[i // 4] for i in det)
                total += amp * right[det] * metric
        return total / denominator

    vac, phi, current = _shell(n)
    seeds = {
        "vac": vac,
        "phi": phi,
        "J": current,
        "T": _stress(vac, contacts, n),
    }

    result = {}
    for name, v in seeds.items():
        cv = _c(v, contacts)
        values = (inner(v, v), inner(v, cv))

        if name != "T":
            c2v = _c(cv, contacts)
            alternate = _c(v, contacts, expanded=True)
            k02 = inner(v, c2v)
            k11 = inner(alternate, alternate)
            if alternate != cv:
                raise ArithmeticError("Hamiltonian expansion mismatch")
            if k02 != k11:
                raise ArithmeticError("K02/K11 insertion identity failure")
            values += (k02, k11, inner(alternate, c2v))

        result[name] = values

    return result
