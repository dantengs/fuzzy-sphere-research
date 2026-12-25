"""Independent Python-integer occupation DP check of count_dimensions.py."""

from __future__ import annotations

from collections import defaultdict
import json
from pathlib import Path


def one_flavor(n_orbitals: int) -> list[dict[int, int]]:
    # DP directly over the N orbital occupation bits. Keys are doubled L_z.
    dp = [{0: 1}] + [{} for _ in range(n_orbitals)]
    for i in range(n_orbitals):
        orbital_2m = 2 * i - (n_orbitals - 1)
        for n in range(i + 1, 0, -1):
            for q2, count in dp[n - 1].items():
                q2_new = q2 + orbital_2m
                dp[n][q2_new] = dp[n].get(q2_new, 0) + count
    return dp


def convolve(x: dict[int, int], y: dict[int, int]) -> dict[int, int]:
    out: dict[int, int] = defaultdict(int)
    for qx, cx in x.items():
        for qy, cy in y.items():
            out[qx + qy] += cx * cy
    return dict(out)


def all_dimensions(n_orbitals: int) -> dict[str, list[int]]:
    flavor = one_flavor(n_orbitals)
    segments = {}
    for spin_weight in (0, 2, 4, 6):
        for population in range(2 * n_orbitals + 1):
            if (population - spin_weight) % 2:
                continue
            up = (population + spin_weight) // 2
            down = (population - spin_weight) // 2
            if min(up, down) < 0 or max(up, down) > n_orbitals:
                continue
            segments[(population, spin_weight)] = convolve(flavor[up], flavor[down])

    weights = {}
    for a in (0, 2, 4, 6):
        for b in (0, 2, 4, 6):
            for ell in range(4):
                total = 0
                for n_a in range(2 * n_orbitals + 1):
                    n_b = 2 * n_orbitals - n_a
                    x = segments.get((n_a, a))
                    y = segments.get((n_b, b))
                    if x is None or y is None:
                        continue
                    total += sum(cx * y.get(2 * ell - qx, 0)
                                 for qx, cx in x.items())
                weights[(a, b, ell)] = total

    def reduced(a: int, b: int, ell: int) -> int:
        return (weights[a, b, ell] - weights[a + 2, b, ell]
                - weights[a, b + 2, ell] + weights[a + 2, b + 2, ell])

    result = {}
    for sa in range(3):
        for sb in range(sa, 3):
            a, b = 2 * sa, 2 * sb
            result[f"({sa},{sb})"] = [reduced(a, b, ell) - reduced(a, b, ell + 1)
                                       for ell in range(3)]
    return result


if __name__ == "__main__":
    expected = json.loads(Path(__file__).with_name("dimensions.json").read_text())
    for n in (10, 11, 12):
        observed = all_dimensions(n)
        assert observed == expected[str(n)], (n, observed, expected[str(n)])
        print(f"N={n}: all 18 blocks match by independent Python-integer DP")
