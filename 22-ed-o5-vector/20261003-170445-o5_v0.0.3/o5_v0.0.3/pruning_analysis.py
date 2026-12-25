"""Read-only integer-character diagnostics for proposed v2 local pruning.

No Julia, eigenvectors, Hamiltonian, or kernel changes. This script writes only
pruning_analysis.json beside itself. Multiplet/payload counts are NOT RSS or
timing predictions; the v2 benchmark remains unchanged.
"""
from collections import defaultdict
from math import comb
from pathlib import Path
import json
import time


def one_flavour_weights(n):
    dp = [defaultdict(int) for _ in range(n + 1)]
    dp[0][0] = 1
    for used, m2 in enumerate(range(1-n, n, 2)):
        for k in range(used, -1, -1):
            for mz, count in dp[k].items():
                dp[k+1][mz+m2] += count
    assert all(sum(dp[k].values()) == comb(n, k) for k in range(n+1))
    return dp


def convolution(left, right):
    out = defaultdict(int)
    for a, va in left.items():
        for b, vb in right.items():
            out[a+b] += va*vb
    return out


def local_character(n, k, part, weights):
    if part == 'A':
        if k % 2:
            return {}
        return convolution(weights[k//2], weights[k//2])
    result = defaultdict(int)
    for nz in range(0, k+1, 2):
        for m, count in convolution(weights[nz], weights[k-nz]).items():
            result[m] += count
    return result


def analyse(n):
    began = time.perf_counter()
    weights = one_flavour_weights(n)
    rows = {'A': [], 'C': []}
    for part in rows:
        for k in range(n+1):
            w = local_character(n, k, part, weights)
            if not w:
                continue
            representative_m2 = ((n-1)*k) % 2
            multiplets = {j2: w.get(j2, 0)-w.get(j2+2, 0)
                          for j2 in range(representative_m2, max(w)+1, 2)}
            assert all(v >= 0 for v in multiplets.values())
            multiplets = {j: v for j, v in multiplets.items() if v}
            parent_dim = w.get(representative_m2, 0)
            assert sum(multiplets.values()) == parent_dim
            assert sum((j+1)*v for j, v in multiplets.items()) == sum(w.values())
            parity_reachable = part == 'A' or k % 2 == n % 2
            cutoff2 = (n-k)*(n-1) # L=0 => l_segment <= (n-k)*s
            retained = sum(v for j, v in multiplets.items() if j <= cutoff2) if parity_reachable else 0
            auxiliary_rows = w.get(2, 0) if representative_m2 == 0 else 0
            rows[part].append(dict(
                Ne=k, representative_M2=representative_m2,
                parent_fixed_M_dimension=parent_dim,
                multiplets_before=parent_dim,
                reachable_by_total_Ne_parity=parity_reachable,
                local_L2_upper_bound=cutoff2,
                multiplets_after_parity=parent_dim if parity_reachable else 0,
                multiplets_after_parity_and_L_bound=retained,
                L2_multiplicities=multiplets,
                auxiliary_M1_parent_rows=auxiliary_rows,
                theoretical_sts_and_sts1_elements_before=(parent_dim+auxiliary_rows)*parent_dim,
                theoretical_sts_and_sts1_elements_after_column_pruning=(parent_dim+auxiliary_rows)*retained))

    maps = {part: {r['Ne']: r for r in data} for part, data in rows.items()}
    participants = {part: set() for part in ('A','B','C')}
    full_dimension = pruned_dimension = 0
    channels = 0
    for ka, a in maps['A'].items():
        for kb, b in maps['A'].items():
            kc = n-ka-kb
            if kc not in maps['C']:
                continue
            c = maps['C'][kc]
            for la, da in a['L2_multiplicities'].items():
                for lb, db in b['L2_multiplicities'].items():
                    for lc, dc in c['L2_multiplicities'].items():
                        if not abs(la-lb) <= lc <= la+lb or (la+lb+lc) % 2:
                            continue
                        contribution = da*db*dc
                        full_dimension += contribution
                        channels += 1
                        participants['A'].add((ka,la)); participants['B'].add((kb,lb))
                        participants['C'].add((kc,lc))
                        if (a['reachable_by_total_Ne_parity'] and b['reachable_by_total_Ne_parity']
                            and c['reachable_by_total_Ne_parity']
                            and la <= a['local_L2_upper_bound'] and lb <= b['local_L2_upper_bound']
                            and lc <= c['local_L2_upper_bound']):
                            pruned_dimension += contribution
    assert full_dimension == pruned_dimension
    assert full_dimension == {8:10442,10:619436}[n]
    assert participants['A'] == participants['B']
    summaries = {}
    for part, data in rows.items():
        for row in data:
            row['multiplets_in_exact_composite_channel_support'] = sum(
                d for l,d in row['L2_multiplicities'].items() if (row['Ne'],l) in participants[part])
            row['twice_L_missing_despite_simple_bound'] = [
                l for l in row['L2_multiplicities']
                if row['reachable_by_total_Ne_parity'] and l <= row['local_L2_upper_bound']
                and (row['Ne'],l) not in participants[part]]
        summaries[part] = {key: sum(row[key] for row in data) for key in (
            'multiplets_before', 'multiplets_after_parity', 'multiplets_after_parity_and_L_bound',
            'multiplets_in_exact_composite_channel_support',
            'theoretical_sts_and_sts1_elements_before',
            'theoretical_sts_and_sts1_elements_after_column_pruning')}
        summaries[part]['discarded_particle_numbers'] = [r['Ne'] for r in data if not r['reachable_by_total_Ne_parity']]
    return dict(Norb=n, total_Ne=n, L=0,Q1=0,Q2=0,Nv_parity=0,
                composite_dimension_before=full_dimension, composite_dimension_after=pruned_dimension,
                composite_angular_channels=channels, segment_summaries=summaries,
                A_and_B_share_the_same_SegSpace_in_v2=True,
                distinct_A_C_multiplets_before=sum(s['multiplets_before'] for s in summaries.values()),
                distinct_A_C_multiplets_after=sum(s['multiplets_after_parity_and_L_bound'] for s in summaries.values()),
                segment_rows=rows, seconds=time.perf_counter()-began)


if __name__ == '__main__':
    cases = [analyse(n) for n in (8,10)]
    result = dict(status='exact_integer_counts_passed', implementation_changed=False,
                  scope='Potential exact pruning only; unchanged v2 is the measured baseline',
                  angular_label_convention='L2 fields mean twice orbital L, NOT the L(L+1) Casimir',
                  formulas=dict(C_Ne_parity='N_C = n-Q1-Q2 (mod 2)',
                                C_vector_parity='N_z = Pv-Q1-Q2 (mod 2)',
                                orbital_bound='2*l_segment <= (n-k)*(n-1) for target L=0',
                                general_L_bound='l_segment <= L_target + (n-k)*s'),
                  caveats=[
                      'Multiplet ratios are not measured time or RSS ratios.',
                      'Column pruning retains full local fixed-M Fock rows; initial L2 diagonalization can still need full parent matrices.',
                      'Current direct local operator matrix elements need no resolution through discarded multiplets.',
                      'Do not replace P E^dagger E P by P E^dagger P E P when E changes target angular momentum.',
                      'Prune all local metadata/column arrays consistently before building segment operators.',
                      'A tighter exact rule is to retain only segment (sector,l) labels present in the target CompSpace channels.'
                  ],cases=cases)
    output = Path(__file__).with_suffix('.json')
    output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(json.dumps([{'Norb':c['Norb'],'dimension':c['composite_dimension_before'],
                       'segments':c['segment_summaries'],'seconds':c['seconds']} for c in cases],indent=2))
