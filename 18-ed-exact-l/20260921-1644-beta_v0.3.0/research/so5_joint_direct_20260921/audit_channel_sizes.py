"""Exact character-only cost audit. Does not construct a basis or Hamiltonian."""
import csv
import json
from pathlib import Path

def schur_principal(shape, n, cutoff):
    poly = [1] + [0] * cutoff
    shift = sum(i * length for i, length in enumerate(shape))
    for i, length in enumerate(shape):
        for j in range(length):
            height = sum(row > j for row in shape)
            hook = length - j + height - i - 1
            numerator = n + j - i
            for k in range(cutoff, numerator - 1, -1):
                poly[k] -= poly[k - numerator]
            for k in range(hook, cutoff + 1):
                poly[k] += poly[k - hook]
    return [0] * shift + poly[:cutoff + 1 - shift]

def multiplicities(n, pairs):
    cutoff = 2 * pairs * (n - 1)
    character = [0] * (cutoff + 2)
    for a in range(max(0, pairs - n), pairs // 2 + 1):
        shape = [4] * a + [2] * (pairs - 2 * a)
        for k, value in enumerate(schur_principal(shape, n, cutoff)):
            character[k] += value
    center = pairs * (n - 1)
    result = {l: character[center + l] - character[center + l + 1]
              for l in range(center + 1)}
    assert all(v >= 0 for v in result.values())
    return {l: v for l, v in result.items() if v}

def audit(n):
    previous = {0: 1}
    rows = []
    for pairs in range(1, n + 1):
        current = multiplicities(n, pairs)
        candidates = {l: sum(m for j, m in previous.items()
                             for ell in range((n-1) % 2, n, 2)
                             if abs(j-ell) <= l <= j+ell)
                      for l in current}
        rows.append(dict(pairs=pairs, total_multiplicities=sum(current.values()),
                         max_multiplicity=max(current.values()),
                         max_candidate_block=max(candidates.values()),
                         L2_multiplicity=current.get(2, 0),
                         L2_candidates=candidates.get(2, 0),
                         L2_dense_Gram_GiB=8*candidates.get(2, 0)**2/2**30,
                         L2_C_plus_target={4:4,6:43,8:991,10:38579,11:273866,12:2073455}.get(n) if pairs==n else None))
        previous = current
    return dict(N=n, scope="All-L parent pair-channel count, before C and Pauli reduction; no implementation timing", layers=rows)

if __name__ == '__main__':
    assert multiplicities(2, 2) == {0: 1, 2: 1}
    assert multiplicities(3, 3) == {0: 2, 2: 2, 3: 1, 4: 1}
    assert multiplicities(8, 2)[2] == 7
    reference = Path(__file__).parent.parent / 'all_so_blocks_N9_N12_20260921' / 'all_blocks.csv'
    with reference.open(encoding='utf-8-sig') as stream:
        for row in csv.DictReader(stream):
            if int(row['N']) >= 10 and row['highest_weight_a'] == row['highest_weight_b'] == '0':
                n, l = int(row['N']), int(row['L'])
                assert multiplicities(n, n).get(l, 0) == int(row['SO_only_matrix_dimension'])
    results = [audit(n) for n in (4, 6, 8, 10, 11, 12)]
    (Path(__file__).parent / 'channel_sizes.json').write_text(json.dumps(results, indent=2), encoding='utf-8')
    for item in results:
        print(item['N'], item['layers'][-1])
