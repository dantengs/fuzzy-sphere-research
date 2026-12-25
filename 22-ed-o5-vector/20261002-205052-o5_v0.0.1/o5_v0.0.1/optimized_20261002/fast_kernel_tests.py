"""Owned independent tiny-Fock and baseline tests for FastPairKernel."""
import json
from pathlib import Path
import time
import numpy as np
from contractions.pair_kernel import PairKernel
from optimized_20261002.fast_kernel import FastPairKernel


def fock_product(matrices):
    state = {0: 1 + 0j}
    for matrix in matrices:
        out = {}
        for mask, coefficient in state.items():
            for i in range(len(matrix)):
                if mask >> i & 1:
                    continue
                for j in range(i + 1, len(matrix)):
                    if mask >> j & 1 or matrix[i, j] == 0:
                        continue
                    parity = ((mask & ((1 << i) - 1)).bit_count()
                              + (mask & ((1 << j) - 1)).bit_count()) % 2
                    dest = mask | (1 << i) | (1 << j)
                    out[dest] = out.get(dest, 0j) + coefficient * matrix[i, j] * (-1 if parity else 1)
        state = out
    return state


def run():
    rng = np.random.default_rng(20261002)
    baseline = PairKernel(cache_bytes=2 * 1024**2)
    fast = FastPairKernel(cache_bytes=2 * 1024**2)
    uncached = FastPairKernel(cache_bytes=0)
    kernels = (baseline, fast, uncached)
    arrays = []
    def random(dim):
        return rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
    for i in range(8):
        k, f = random(2), random(6)
        k, f = (k + k.T, f - f.T) if i % 2 else (k - k.T, f + f.T)
        k /= np.linalg.norm(k)
        f *= np.sqrt(2) / np.linalg.norm(f)
        for kernel in kernels:
            assert kernel.register(k, f) == i
        arrays.append(np.kron(k, f))
    for pair in range(3):
        k, f = fast.factors(pair)[0]
        o, g = random(2), random(6)
        o /= np.linalg.norm(o); g /= np.linalg.norm(g)
        terms = ((o @ k, g @ f), (k @ o.T, f @ g.T))
        for kernel in kernels:
            assert kernel.register_terms(terms) == len(arrays)
        arrays.append(sum(np.kron(k, f) for k, f in terms))
    errors = []; timings = [0., 0., 0.]
    for r in range(5):
        for trial in range(18 if r < 4 else 4):
            bra = tuple(int(x) for x in rng.integers(len(arrays), size=r))
            ket = bra if trial % 5 == 0 else tuple(int(x) for x in rng.integers(len(arrays), size=r))
            left, right = fock_product([arrays[i] for i in bra]), fock_product([arrays[i] for i in ket])
            oracle = sum(v.conjugate() * right.get(k, 0j) for k, v in left.items())
            for index, kernel in enumerate(kernels):
                started = time.perf_counter()
                value = kernel.overlap(bra, ket)
                timings[index] += time.perf_counter() - started
                error = abs(value - oracle)
                assert error < 2e-11 * max(1, abs(oracle)), (r, index, value, oracle)
                errors.append(error)
                assert abs(value.conjugate() - kernel.overlap(ket, bra)) < 2e-13
    # Same pair twice includes factorial 2 in the ket; single occupied plane
    # cannot appear twice. These also test the cancellation in the closed O2.
    special = FastPairKernel(cache_bytes=1600)
    f = np.zeros((4, 4)); f[0, 1] = 1; f[1, 0] = -1
    a = special.register([[1]], f)
    assert abs(special.overlap((a, a), (a, a))) < 1e-14
    f[2, 3] = 1; f[3, 2] = -1
    b = special.register([[1]], f)
    assert abs(special.overlap((b, b), (b, b)) - 4) < 1e-14
    assert abs(special.overlap((b, b, b), (b, b, b))) < 1e-13
    for kernel in (fast, uncached, special):
        stats = kernel.stats()
        assert stats['cache_accounted_bytes'] <= stats['cache_budget_bytes']
    assert uncached.stats()['cache_entries'] == 0
    assert special.stats()['cache_evictions'] > 0
    structural = FastPairKernel(cache_bytes=32768)
    structural_matrices = []
    for mode in ('scalar', 'scalar', 'vector', 'vector'):
        k = random(4); k = k-k.T; k /= np.linalg.norm(k)
        f = np.zeros((3, 3), complex)
        if mode == 'scalar':
            f[2, 2] = 1
        else:
            f[:2, :2] = random(2); f = f + f.T
            f /= np.linalg.norm(f)
        identifier = structural.register(k, f)
        structural_matrices.append(np.kron(k, f))
    for bra, ket in (((0,2,3),(1,2,3)), ((0,2),(1,3)), ((0,2),(2,3))):
        left = fock_product([structural_matrices[i] for i in bra])
        right = fock_product([structural_matrices[i] for i in ket])
        expected = sum(v.conjugate()*right.get(k,0j) for k,v in left.items())
        assert abs(structural.overlap(bra,ket)-expected) < 2e-13
    assert structural.stats()['pure_sector_factorizations'] > 0
    # Four pairs with scalar/vector support split BEFORE the r4 fallback.
    bra,ket = (0,1,2,3),(0,1,2,2)
    left = fock_product([structural_matrices[i] for i in bra])
    right = fock_product([structural_matrices[i] for i in ket])
    expected = sum(v.conjugate()*right.get(k,0j) for k,v in left.items())
    before = structural.stats()['fallback_r4_calls']
    assert abs(structural.overlap(bra,ket)-expected) < 2e-13
    assert structural.stats()['fallback_r4_calls'] == before
    # A vector-only four-pair product still uses the independently checked
    # generic recurrence; eight available vector modes allow a nonzero ket.
    bra = (2,3,2,3)
    state = fock_product([structural_matrices[i] for i in bra])
    expected = sum(abs(v)**2 for v in state.values())
    assert abs(structural.overlap(bra,bra)-expected) < 2e-13
    assert structural.stats()['fallback_r4_calls'] > before
    k,f = structural.factors(0)[0]; o = random(4)
    merged = structural.register_terms(((o@k,f),(k@o.T,f)))
    assert len(structural.factors(merged)) == 1
    actual = sum(np.kron(a,b) for a,b in structural.factors(merged))
    expected = np.kron(o@k,f)+np.kron(k@o.T,f)
    assert np.linalg.norm(actual-expected) < 1e-13
    cancelled = structural.register_terms(((k,f),(-k,f)))
    assert structural.overlap((cancelled,),(cancelled,)) == 0
    return dict(status='passed', random_complex_cases=76,
                pair_counts=[0,1,2,3,4], composite_pairs=3,
                max_absolute_error=max(errors),
                timed_seconds=dict(baseline=timings[0], fast=timings[1], uncached_fast=timings[2]),
                baseline_stats=baseline.stats(), fast_stats=fast.stats(),
                uncached_stats=uncached.stats(), repeated_pairs='passed', Pauli_null='passed',
                exact_factor_coalescing='passed', pure_mode_sector_factorization='passed',
                mixed_r4_factorization='passed', pure_vector_r4_fallback='passed',
                exact_cancellation='passed')


if __name__ == '__main__':
    result = run()
    Path(__file__).with_name('fast_kernel_tests.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(result, indent=2))
