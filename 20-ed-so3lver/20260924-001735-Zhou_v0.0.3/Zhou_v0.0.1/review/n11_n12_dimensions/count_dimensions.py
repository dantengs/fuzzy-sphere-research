"""Exact fermion-character counts for SU(2)_A x SU(2)_B x SO(3) blocks."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


def gaussian_binomials(n_orbitals: int) -> list[np.ndarray]:
    """Return [n_orbitals choose k]_q coefficient arrays, k=0..n_orbitals."""
    row = [np.array([1], dtype=np.int64)]
    for m in range(1, n_orbitals + 1):
        nxt = []
        for k in range(m + 1):
            size = k * (m - k) + 1
            out = np.zeros(size, dtype=np.int64)
            if k < m:
                old = row[k]
                out[: len(old)] += old
            if k:
                old = row[k - 1]
                shift = m - k
                out[shift : shift + len(old)] += old
            nxt.append(out)
        row = nxt
    return row


def weight_count(n_orbitals: int, a: int, b: int, ell: int,
                 polynomials: list[np.ndarray]) -> int:
    """Count F(2s_A^z=a,2s_B^z=b,L^z=ell) at 2N particles."""
    total = 0
    n_particles = 2 * n_orbitals
    # n_A+n_B=2N; n_A and n_B are summed, not separately fixed.
    for n_a in range(0, 2 * n_orbitals + 1):
        n_b = n_particles - n_a
        if (n_a - a) % 2 or (n_b - b) % 2:
            continue
        occupations = ((n_a + a) // 2, (n_a - a) // 2,
                       (n_b + b) // 2, (n_b - b) // 2)
        if any(k < 0 or k > n_orbitals for k in occupations):
            continue
        # The q-binomial exponent e describes doubled orbital weight
        # q_2 = -sum_k k(N-k) + 2e. Fermion parity makes q_2 even here.
        width = sum(k * (n_orbitals - k) for k in occupations)
        target_q2 = 2 * ell
        index = (width + target_q2) // 2
        if (width + target_q2) % 2:
            continue
        poly = np.array([1], dtype=np.int64)
        for k in occupations:
            poly = np.convolve(poly, polynomials[k])
        if 0 <= index < len(poly):
            total += int(poly[index])
    return total


def block_dimensions(n_orbitals: int) -> dict[str, list[int]]:
    poly = gaussian_binomials(n_orbitals)
    # Inversion of the three SU(2) character sums; differences in 2s_z
    # are by 2, differences in orbital L_z are by 1.
    weights = {(a, b, ell): weight_count(n_orbitals, a, b, ell, poly)
               for a in range(0, 6, 2) for b in range(0, 6, 2)
               for ell in range(4)}

    def spin_reduced(a: int, b: int, ell: int) -> int:
        return (weights[(a, b, ell)] - weights[(a + 2, b, ell)]
                - weights[(a, b + 2, ell)]
                + weights[(a + 2, b + 2, ell)])

    # Need the spin weight 6 for s=2 finite differences.
    for a in range(0, 8, 2):
        for b in range(0, 8, 2):
            if a > 4 or b > 4:
                for ell in range(4):
                    weights[(a, b, ell)] = weight_count(n_orbitals, a, b, ell, poly)
    result = {}
    for s_a in range(3):
        for s_b in range(s_a, 3):
            a, b = 2 * s_a, 2 * s_b
            result[f"({s_a},{s_b})"] = [spin_reduced(a, b, ell)
                                           - spin_reduced(a, b, ell + 1)
                                           for ell in range(3)]
    return result


if __name__ == "__main__":
    tables = {str(n): block_dimensions(n) for n in (10, 11, 12)}
    expected_n10 = {
        "(0,0)": [160916, 469958, 773826],
        "(0,1)": [249896, 748172, 1218926],
        "(0,2)": [112765, 331527, 543294],
        "(1,1)": [399844, 1182756, 1934848],
        "(1,2)": [177899, 530023, 863114],
        "(2,2)": [81121, 239006, 390172],
    }
    assert tables["10"] == expected_n10, (tables["10"], expected_n10)
    out = Path(__file__).with_name("dimensions.json")
    out.write_text(json.dumps(tables, ensure_ascii=False, indent=2) + "\n",
                   encoding="utf-8")
    print(json.dumps(tables, ensure_ascii=False, indent=2))
