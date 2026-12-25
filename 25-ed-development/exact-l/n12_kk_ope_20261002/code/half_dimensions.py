#!/usr/bin/env python3
"""Independent occupation-character count for SO(5) half/half L blocks."""

from collections import Counter
from math import comb


def single_flavor(n):
    # Orbital weights use 2*m.  A coefficient counts a selected orbital subset.
    counts = [Counter() for _ in range(n + 1)]
    counts[0][0] = 1
    for two_m in range(-(n - 1), n, 2):
        for k in range(n, 0, -1):
            for total, multiplicity in list(counts[k - 1].items()):
                counts[k][total + two_m] += multiplicity
    assert all(sum(row.values()) == comb(n, k) for k, row in enumerate(counts))
    return counts


def weight_count(single, ne, two_sz, two_lz):
    if (ne + two_sz) % 2:
        return 0
    up = (ne + two_sz) // 2
    down = (ne - two_sz) // 2
    if not (0 <= up < len(single) and 0 <= down < len(single)):
        return 0
    return sum(mult * single[down][two_lz - m]
               for m, mult in single[up].items())


def segment_multiplicities(n):
    single = single_flavor(n)
    out = {}
    for ne in range(1, 2 * n, 2):
        row = {}
        for two_ell in range((n - 1) % 2, 2 * n * n + 1, 2):
            at_l = weight_count(single, ne, 1, two_ell) - weight_count(single, ne, 3, two_ell)
            above_l = weight_count(single, ne, 1, two_ell + 2) - weight_count(single, ne, 3, two_ell + 2)
            multiplicity = at_l - above_l
            assert multiplicity >= 0, (n, ne, two_ell, multiplicity)
            if multiplicity:
                row[two_ell] = multiplicity
        out[ne] = row
    return out


def composite_dims(n):
    seg = segment_multiplicities(n)
    dims = []
    for target_l in (0, 1, 2):
        dimension = 0
        for ne, left in seg.items():
            right = seg[2 * n - ne]
            for la, ma in left.items():
                for lb, mb in right.items():
                    if abs(la - lb) <= 2 * target_l <= la + lb:
                        dimension += ma * mb
        dims.append(dimension)
    return dims


def composite_dims_direct_character(n):
    """Count two-segment orbital characters before SU(2) L projection."""
    single = single_flavor(n)
    weight_rows = {}
    for ne in range(1, 2 * n, 2):
        weighted = Counter()
        for up, down, sign in (((ne + 1) // 2, (ne - 1) // 2, 1),
                               ((ne + 3) // 2, (ne - 3) // 2, -1)):
            if not (0 <= up <= n and 0 <= down <= n):
                continue
            for ma, na in single[up].items():
                for mb, nb in single[down].items():
                    weighted[ma + mb] += sign * na * nb
        assert all(value >= 0 for value in weighted.values())
        weight_rows[ne] = weighted

    # Projection to exact total L can be done on the composite character
    # without resolving either segment into L irreps first.
    total = Counter()
    for ne, left in weight_rows.items():
        right = weight_rows[2 * n - ne]
        for ma, na in left.items():
            for mb, nb in right.items():
                total[ma + mb] += na * nb
    return [total[2 * ell] - total[2 * (ell + 1)] for ell in (0, 1, 2)]


if __name__ == "__main__":
    for n in (4, 6, 10, 11, 12):
        via_irreps = composite_dims(n)
        via_character = composite_dims_direct_character(n)
        assert via_irreps == via_character, (n, via_irreps, via_character)
        print(n, *via_irreps)
