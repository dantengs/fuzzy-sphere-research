#!/usr/bin/env python3
"""Count Lz=0, flavour-neutral two-flavour segment configurations."""

from collections import Counter
from itertools import combinations
from math import comb


for n in (6, 7, 8, 9, 10):
    doubled_m = [-(n - 1) + 2 * i for i in range(n)]
    sectors = []
    for k in range(n + 1):
        m_counts = Counter(sum(occupied) for occupied in combinations(doubled_m, k))
        dim = sum(count * m_counts[-m] for m, count in m_counts.items())
        sectors.append((2 * k, dim, comb(n, k) ** 2))
    largest = max(dim for _, dim, _ in sectors)
    half_filling_pair_bound = sum(sectors[k][1] * sectors[n - k][1] for k in range(n + 1))
    print(f"N={n}: (segment Ne, Lz=0 flav=0 confs, all-m confs) = {sectors}")
    print(f"  maximum one dense Float64 sector matrix = {largest**2 * 8 / 2**20:.2f} MiB")
    print(f"  neutral half-filling tensor-product dimension upper bound = {half_filling_pair_bound:,}")
