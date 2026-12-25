from fractions import Fraction
from functools import cache, lru_cache
from itertools import combinations
from math import comb, factorial, lcm, prod


def tcheck(n: int) -> tuple[Fraction, Fraction, Fraction, Fraction]:
    """
    Return the unnormalized moments
    (<T|T>, <T|D|T>, <DT|DT>, <DT|H|DT>).

    Independent pole contraction using exact integer arithmetic.
    H has V0 = g = 1 and D = H - (2*n - 1)*I.

    Source-only implementation. Execution, resource consumption and
    independent raw outcome verification remain untested.
    """
    if type(n) is not int or n < 2:
        raise ValueError("n must be an integer >= 2")

    m = n - 1
    U = 2 * n - 1
    B = tuple(comb(m, i) for i in range(n))
    norm = tuple(comb(2 * m, t) for t in range(U))
    common = lcm(*norm)

    def pop(x):
        return bin(x).count("1")

    # Ascending Fock order within each orbital:
    # (c0^dagger, -i*c2^dagger, c3^dagger, i*c1^dagger).
    # Both doublets have rotation off-diagonals -i*sin(theta/2).
    # The phases cancel in both 03 and 12 pair operators.
    position = (0, 3, 1, 2)
    low = ((1 << (4 * n)) - 1) // 3
    pole = low

    channels = tuple(combinations(range(4), 2))
    p03 = (0, 3)
    p12 = (1, 2)

    # A stored coefficient v[x] represents physical amplitude
    #
    #       v[x] * prod(B) / sqrt(prod_occupied B_i).
    #
    # Consequently a pair transition carries the orbital weight
    # B_i*B_j of the CREATED pair, divided by norm[t].

    @cache
    def pair_rows(t, ab):
        a, b = ab
        rows = []
        for i in range(max(0, t - m), min(m, t) + 1):
            j = t - i
            p = 1 << (4 * i + position[a])
            q = 1 << (4 * j + position[b])
            lower, upper = (p, q) if p < q else (q, p)

            # The same sign applies to creation on the residual
            # determinant and adjoint removal from the occupied one.
            between = upper - 2 * lower
            orientation = 1 if p < q else -1
            rows.append((p | q, between, orientation, B[i] * B[j]))
        return tuple(rows)

    def make_rules(factors, transfer=False):
        """Compile ordered pair removals followed by pair creations."""
        rules = []
        for t, factor in enumerate(factors):
            if not factor:
                continue
            for source in ((p03,) if transfer else channels):
                if transfer:
                    targets = ((p12, 1),)
                elif source == p03:
                    targets = ((p03, 1), (p12, -1))
                elif source == p12:
                    targets = ((p12, 1), (p03, -1))
                else:
                    targets = ((source, 2),)

                additions = tuple(
                    (bits, gap, factor * coupling * sign * weight)
                    for target, coupling in targets
                    for bits, gap, sign, weight in pair_rows(t, target)
                )
                for bits, gap, sign, _ in pair_rows(t, source):
                    rules.append((bits, gap, sign, additions))
        return tuple(rules)

    def accumulate(dst, x, amplitude, rules):
        if not amplitude:
            return
        for take, gap, orientation, additions in rules:
            if (x & take) != take:
                continue
            residual = x ^ take
            a = amplitude * orientation
            if pop(residual & gap) & 1:
                a = -a

            for put, span, coefficient in additions:
                if residual & put:
                    continue
                y = residual | put
                value = a * coefficient
                if pop(residual & span) & 1:
                    value = -value
                dst[y] = dst.get(y, 0) + value

    # The seed and its D image remain unprojected throughout.
    h_factors = tuple(common // d for d in norm)
    seed_factors = tuple(
        (3 * (t - m) ** 2 - n * m) * h_factors[t]
        for t in range(U)
    )

    seed_den = n * m * common
    image_den = seed_den * common

    seed = {}
    accumulate(seed, pole, 1, make_rules(seed_factors, transfer=True))
    seed = {x: a for x, a in seed.items() if a}

    full_h = make_rules(h_factors)
    image = {x: -U * common * a for x, a in seed.items()}
    for x, a in seed.items():
        accumulate(image, x, a, full_h)
    del full_h

    image = {x: a for x, a in image.items() if a}

    # Only the outer H insertion uses the angular-momentum trace.
    # The diagonal matrix element is quadratic in M^2 for ell = 2.
    grid = tuple((t - m) ** 2 for t in range(U))
    nodes = grid[:min(n, 3)]
    trace = []
    for i, point in enumerate(nodes):
        others = nodes[:i] + nodes[i + 1:]
        numerator = sum(
            prod(x - q for q in others) for x in grid
        )
        denominator = prod(point - q for q in others)
        trace.append(Fraction(numerator, denominator))

    for degree in range(len(nodes)):
        if sum(w * x ** degree for w, x in zip(trace, nodes)) != sum(
            x ** degree for x in grid
        ):
            raise ArithmeticError("Invalid angular trace quadrature")

    outer_factors = tuple(w / norm[t] for t, w in enumerate(trace))
    outer_den = lcm(*(w.denominator for w in outer_factors))
    outer_rules = make_rules(tuple(
        w.numerator * (outer_den // w.denominator)
        for w in outer_factors
    ))

    # Each adjacent bit pair is one doublet slot.
    # Its signature digit is the occupation 0, 1 or 2.
    # Its word digit records the second member of a single slot.
    def signature(x):
        return (x & low) + ((x >> 1) & low)

    def word(x):
        return ((x >> 1) & low) & ~x

    # For compatible determinants the inverse gauge metric is
    # prod_empty B_i / prod_double B_i.
    metric_den = prod(B) ** 2

    def slot_product(mask):
        value = 1
        while mask:
            bit = mask & -mask
            value *= B[(bit.bit_length() - 1) // 4]
            mask ^= bit
        return value

    def metric(g):
        singles = g & low
        doubles = (g >> 1) & low
        empty = low ^ (singles | doubles)
        divisor = slot_product(doubles)
        quotient, remainder = divmod(metric_den, divisor)
        if remainder:
            raise ArithmeticError("Nonintegral scaled occupation metric")
        return quotient * slot_product(empty)

    # With 2*k single slots and distance 2*h, the rotation
    # contributes (-1)^h y^(k-h) (1-y)^h.
    # Integrate against 6*y*(1-y) dy using one common denominator.
    fact = tuple(factorial(i) for i in range(n + 4))
    angle_den = fact[n + 3]
    angular = tuple(
        tuple(
            (-1) ** h * 6 * fact[k - h + 1] * fact[h + 1]
            * (angle_den // fact[k + 3])
            for h in range(k + 1)
        )
        for k in range(n + 1)
    )
    gram_den = metric_den * angle_den

    @cache
    def differences(k, left_width, right_width):
        # Newton expansion in the intersection size j:
        # f(j) = sum_r binom(j,r) Delta^r f(0).
        if (left_width + right_width) & 1:
            raise ArithmeticError("Incompatible rotation parity")
        half = (left_width + right_width) // 2
        values = [
            angular[k][half - j] if half - j <= k else 0
            for j in range(min(left_width, right_width) + 1)
        ]
        coefficients = []
        while values:
            coefficients.append(values[0])
            values = [b - a for a, b in zip(values, values[1:])]
        return tuple(coefficients)

    def make_block(g, peers):
        count = pop(g & low)
        if count & 1:
            raise ArithmeticError("Odd number of singly occupied slots")
        k = count // 2
        weight = metric(g)
        kernel = angular[k]

        if len(peers) == 1:
            z, a = peers[0]
            scale = weight * a

            def singleton(w):
                return scale * kernel[pop(w ^ z) // 2]

            return singleton

        if len(peers) <= 48:
            def direct(w):
                total = 0
                for z, a in peers:
                    total += a * kernel[pop(w ^ z) // 2]
                return weight * total

            return direct

        # Dense blocks retain every compatible right word.
        # For each right width, accumulate amplitudes over supersets
        # of every subset of a right word.
        layers = {}
        for z, a in peers:
            layer = layers.setdefault(pop(z), {})
            subset = z
            while True:
                layer[subset] = layer.get(subset, 0) + a
                if not subset:
                    break
                subset = (subset - 1) & z

        layers = tuple(layers.items())

        @lru_cache(maxsize=512)
        def dense(w):
            width = pop(w)
            total = 0
            for right_width, layer in layers:
                delta = differences(k, width, right_width)
                subset = w
                while True:
                    a = layer.get(subset)
                    if a:
                        total += a * delta[pop(subset)]
                    if not subset:
                        break
                    subset = (subset - 1) & w
            return weight * total

        return dense

    def projector(vector):
        blocks = {}
        for x, a in vector.items():
            if a:
                g = signature(x)
                blocks.setdefault(g, []).append((word(x), a))
        for g, peers in blocks.items():
            blocks[g] = make_block(g, peers)
        return blocks

    q_seed = projector(seed)
    q_image = projector(image)

    # All modes touched by the outer trace belong to the lowest
    # len(nodes) orbitals. Ordered pair operators have even parity,
    # so their action is independent of the remaining high bits.
    local_mask = (1 << (4 * len(nodes))) - 1

    @cache
    def local_h(local_x):
        output = {}
        accumulate(output, local_x, 1, outer_rules)
        return tuple(
            (signature(y), word(y), a)
            for y, a in output.items() if a
        )

    tt = 0
    td = 0
    dt_reverse = 0
    dd = 0
    dhd = 0

    for x, a in seed.items():
        g = signature(x)
        z = word(x)
        tt += a * q_seed[g](z)
        block = q_image.get(g)
        if block is not None:
            td += a * block(z)

    for x, a in image.items():
        g = signature(x)
        z = word(x)
        dd += a * q_image[g](z)

        block = q_seed.get(g)
        if block is not None:
            dt_reverse += a * block(z)

        high_g = g & ~local_mask
        high_z = z & ~local_mask
        row = 0

        # Apply the insertion on the left and contract against the
        # complete right block. The resulting word need not occur
        # in the uninserted image and may have additional flips.
        for local_g, local_z, coefficient in local_h(x & local_mask):
            block = q_image.get(high_g | local_g)
            if block is not None:
                row += coefficient * block(high_z | local_z)
        dhd += a * row

    if td != dt_reverse:
        raise ArithmeticError("Mixed Gram contractions disagree")
    if tt < 0 or dd < 0 or td * td > tt * dd:
        raise ArithmeticError("Gram positivity violation")

    return (
        Fraction(tt, gram_den * seed_den ** 2),
        Fraction(td, gram_den * seed_den * image_den),
        Fraction(dd, gram_den * image_den ** 2),
        Fraction(dhd, gram_den * image_den ** 2 * outer_den),
    )
