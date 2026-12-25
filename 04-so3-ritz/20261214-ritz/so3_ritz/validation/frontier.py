"""frontier.py — deterministic first-layer SO(3) projected moments.

Mathematical conventions
    Half filling, g = V0 = 1, U = 2*n-1, C = H/U-I.
    The determinant gauge removes all contact square roots. With
    w[j] = binom(n-1,j), define R(x)^2 = product_j w[j]^occupation_j(x).
    Store amplitudes multiplied by R(F)/R(x). A contact i,j -> k,l
    then has orbital coefficient w[i]*w[j]/binom(2*n-2,i+j).
    R(x) is constant within each rotation block. Restore its squared
    ratio during contraction. All arithmetic through the final reduction
    is exact integer arithmetic, including the two insertion orders.

Resource estimates
    O(n^8) worst-case elementary operations and O(n^5) stored records,
    excluding integer bit complexity. Only one compatible second-layer
    block is materialized at a time.
"""

from fractions import Fraction
from itertools import combinations
from math import comb, factorial, lcm, prod


__all__ = ["frontier"]


def _pop(x):
    return bin(x).count("1")


def _block(x, lanes):
    """Two base-four occupation digits per orbital, for (0,2) and (3,1)."""
    a = (x & lanes) + ((x >> 2) & lanes)
    b = ((x >> 1) & lanes) + ((x >> 3) & lanes)
    return a + (b << 2)


def _rule(a, b, c, d, h, stress):
    """Compile the ordered CAR action a, b, d, c into masks and signs."""
    toggle = parity = constant = 0
    for bit in (a, b, d, c):
        prefix = bit - 1
        parity ^= prefix
        constant ^= toggle & prefix
        toggle ^= bit

    if _pop(constant) & 1:
        h = -h
        stress = -stress

    removed = a | b
    required = removed | c | d
    return required, removed, toggle, parity, h, stress


def _contacts(n, lanes, weights, denominators, common):
    """Group directed contact terms by their exact occupation change.

    The common orbital denominator is removed from both coefficients.
    The remaining divisors are U for H/U and n*(n-1) for TF.
    """
    special = ((0, 3), (1, 2))
    rules = {}

    for t, denominator in enumerate(denominators):
        orbital_factor = common // denominator
        q = 3 * (t - n + 1) ** 2 - n * (n - 1)
        indices = range(max(0, t - n + 1), min(n, t + 1))
        pairs = {}

        for f, g in combinations(range(4), 2):
            modes = []
            for i in indices:
                j = t - i
                a = 1 << (4 * i + f)
                b = 1 << (4 * j + g)
                mass = weights[i] * weights[j] * orbital_factor
                modes.append((a, b, _block(a | b, lanes), mass))
            pairs[f, g] = modes

        for incoming, sources in pairs.items():
            outgoing = special if incoming in special else (incoming,)
            for target in outgoing:
                coupling = 2 * int(target == incoming) - int(incoming in special)

                for a, b, before, mass in sources:
                    h = coupling * mass
                    stress = q * mass if incoming != target else 0

                    for c, d, after, _ in pairs[target]:
                        step = after - before
                        rule = _rule(a, b, c, d, h, stress)
                        rules.setdefault(step, []).append(rule)

    return rules


def _hits(x, rules):
    """Yield legal replacements, including diagonal and overlapping pairs."""
    for required, removed, toggle, parity, h, stress in rules:
        # Removal sites must be occupied. Creation-only sites must be empty.
        if (x & required) != removed:
            continue

        if bin(x & parity).count("1") & 1:
            yield x ^ toggle, -h, -stress
        else:
            yield x ^ toggle, h, stress


def _first(n, lanes, rules, cden, current):
    """Return exact left support grouped by rotation block.

    Rows contain the numerators of seed, C seed, and TF.
    The current seed has a common additional denominator of two.
    """
    pole = 9 * lanes
    seeds = {pole: 1}

    if current:
        seeds = {}
        for j in range(n):
            twice_m = 2 * j - n + 1
            if twice_m:
                for swap in (5, 10):
                    seeds[pole ^ (swap << (4 * j))] = twice_m

    home = _block(pole, lanes)
    blocks = {}

    # All seeds have the same occupation block. Each step therefore
    # determines a unique destination block for this first action.
    for step, terms in rules.items():
        rows = {}

        if step == 0:
            rows = {x: [a, -cden * a, 0] for x, a in seeds.items()}

        for x, a in seeds.items():
            for y, h, stress in _hits(x, terms):
                row = rows.setdefault(y, [0, 0, 0])
                row[1] += a * h

                if not current:
                    # The pole's diagonal stress sum vanishes exactly.
                    # Crossed pair replacements include both orders of
                    # the anticommutator in their normalized coefficient.
                    row[2] += a * stress

        support = {x: row for x, row in rows.items() if any(row)}
        if support:
            blocks[home + step] = support

    return blocks


def _second(target, blocks, rules, cden):
    """Construct every right peer in one retained occupation block.

    Rows contain seed, C seed, C² seed, TF, and CTF numerators.
    The last two columns vanish for the current family.
    """
    right = {
        x: [a, b, -cden * b, t, -cden * t]
        for x, (a, b, t) in blocks[target].items()
    }

    # Reverse the occupation change to find every possible source.
    # A missing source block has identically zero first-layer amplitude.
    # No restriction is placed on the destination determinant itself.
    for step, terms in rules.items():
        parents = blocks.get(target - step)
        if parents is None:
            continue

        for x, (_, b, t) in parents.items():
            if not (b or t):
                continue

            for y, h, _ in _hits(x, terms):
                row = right.get(y)
                if row is None:
                    row = [0, 0, 0, 0, 0]
                    right[y] = row

                row[2] += h * b
                row[4] += h * t

    return right


def _rotation(x, n, lanes, block, current):
    """Return the single-doublet word, axial charge, and local phase."""
    spin = _pop(x & (3 * lanes)) - n

    if (
        _pop(x) != 2 * n
        or _pop(x & (5 * lanes)) != n
        or abs(spin) != int(current)
        or _block(x, lanes) != block
    ):
        raise ArithmeticError("invalid determinant sector or rotation block")

    # Second members of the singly occupied bases (0,-2) and (3,1).
    z0 = (x >> 2) & ~x & lanes
    z1 = x & ~(x >> 2) & (lanes << 1)
    z = z0 | z1

    # Exchange 1 and 2 to obtain fermion order 0213, then apply
    # the minus sign of the |2> single.
    exchanges = (x >> 1) & (x >> 2) & lanes
    phase = _pop(exchanges) + _pop(z0)

    # For equal-parity words, the right-only population has parity
    # h + floor(pop(z_left)/2) + floor(pop(z_right)/2).
    # The angular table supplies the remaining (-1)^h.
    phase += _pop(z) // 2
    return z, spin, 1 - 2 * (phase & 1)


def _angular(m, scale):
    """Integer beta integrals for m = n - number of double occupancies.

    Columns are the 1 and x weights, then the current weights for
    opposite and equal axial charges. The phi and current normalization
    factors are applied after summation.
    """
    table = []
    factor = 6 * (scale // factorial(m + 4))

    for h in range(m + 1):
        base = factor * factorial(m - h + 1) * factorial(h + 1)
        w = base * (m + 4)
        wx = base * (m - 2 * h)
        table.append((w, wx, 3 * wx - w, 3 * wx + w))
        factor = -factor

    return table


def _add_five(out, a, b, r0, r1, r2):
    """Accumulate K00, K01, K02, K11, K12 independently."""
    out[0] += a * r0
    out[1] += a * r1
    out[2] += a * r2
    out[3] += b * r1
    out[4] += b * r2


def _contract(n, lanes, block, current, kernel, left, right):
    """Contract the sparse left columns against every compatible right row."""
    bra = []

    for x, (a, b, t) in left.items():
        z, spin, phase = _rotation(x, n, lanes, block, current)
        bra.append((z, spin, phase * a, phase * b, phase * t))

    main = [0] * 5
    phi = [0] * 5
    stress = [0, 0]

    for x, (r0, r1, r2, rt, rct) in right.items():
        zr, sr, phase = _rotation(x, n, lanes, block, current)

        # Sum the projected bra coefficients first. Integer arithmetic
        # permits exact reassociation of the bilinear contraction.
        a0 = a1 = p0 = p1 = t0 = 0

        for zl, sl, a, b, t in bra:
            distance = bin(zl ^ zr).count("1")
            h = distance // 2

            if distance & 1 or h >= len(kernel):
                raise ArithmeticError("invalid rotation distance")

            row = kernel[h]

            if current:
                w = row[2 + (sl == sr)]
            else:
                w = row[0]
                wx = row[1]
                p0 += a * wx
                p1 += b * wx
                t0 += t * w

            a0 += a * w
            a1 += b * w

        r0 *= phase
        r1 *= phase
        r2 *= phase
        _add_five(main, a0, a1, r0, r1, r2)

        if not current:
            _add_five(phi, p0, p1, r0, r1, r2)
            stress[0] += t0 * phase * rt
            stress[1] += t0 * phase * rct

    if current:
        return {"J": main}

    return {"vac": main, "phi": phi, "T": stress}


def _metric(block, weights):
    """Recover R(x)^2 from the two occupation digits at each orbital."""
    result = 1

    for weight in weights:
        occupation = (block & 3) + ((block >> 2) & 3)
        result *= weight ** occupation
        block >>= 4

    return result


def _finish(raw, denominator, cden, multiplier=1):
    """Check independently accumulated insertions before exact reduction."""
    if len(raw) == 5:
        if raw[2] != raw[3]:
            raise ArithmeticError("exact insertion identity failed")
        powers = (0, 1, 2, 2, 3)
    elif len(raw) == 2:
        powers = (0, 1)
    else:
        raise ArithmeticError("invalid moment layout")

    return tuple(
        Fraction(multiplier * value, denominator * cden ** power)
        for value, power in zip(raw, powers)
    )


def frontier(n: int) -> dict[str, tuple[Fraction, ...]]:
    """Compute deterministic first-layer projected moments for integer n >= 2.

    vac, phi, J return (K00, K01, K02, K11, K12).
    T returns (K00, K01).
    """
    if type(n) is not int:
        raise TypeError("n must be an integer")
    if n < 2:
        raise ValueError("n must be at least two")

    lanes = ((1 << (4 * n)) - 1) // 15
    weights = tuple(comb(n - 1, j) for j in range(n))
    unit = 2 * n - 1
    denominators = tuple(comb(2 * n - 2, t) for t in range(unit))
    common = lcm(*denominators)

    cden = common * unit
    tden = common * n * (n - 1)
    angular_scale = factorial(n + 4)
    normalization = angular_scale * prod(weights) ** 2

    rules = _contacts(n, lanes, weights, denominators, common)
    kernels = {}

    totals = {
        "vac": [0] * 5,
        "phi": [0] * 5,
        "J": [0] * 5,
        "T": [0] * 2,
    }

    for current in (False, True):
        blocks = _first(n, lanes, rules, cden, current)

        for block, left in blocks.items():
            # In a base-four occupation digit, the high bit marks a double.
            doubles = _pop(block & (10 * lanes))
            m = n - doubles

            if m not in kernels:
                kernels[m] = _angular(m, angular_scale)

            right = _second(block, blocks, rules, cden)
            partial = _contract(
                n, lanes, block, current, kernels[m], left, right
            )
            del right

            metric = _metric(block, weights)
            for name, values in partial.items():
                accumulator = totals[name]
                for i, value in enumerate(values):
                    accumulator[i] += metric * value

        del blocks

    # The current denominator combines the generator average 1/10
    # and the two factors of 1/2 in the stored axial seed.
    return {
        "vac": _finish(totals["vac"], normalization, cden),
        "phi": _finish(
            totals["phi"], 5 * normalization, cden, 4 * (n + 4) ** 2
        ),
        "J": _finish(totals["J"], 40 * normalization, cden),
        "T": _finish(totals["T"], normalization * tden ** 2, cden),
    }
