"""Independent tiny Fock oracle for pair_kernel; not a production backend."""
from __future__ import annotations
import json
from pathlib import Path
import time
import numpy as np
from pair_kernel import PairKernel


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
                    new = mask | (1 << i) | (1 << j)
                    value = coefficient * matrix[i, j] * (-1 if parity else 1)
                    out[new] = out.get(new, 0j) + value
        state = out
    return state


def oracle(bra, ket):
    left, right = fock_product(bra), fock_product(ket)
    return sum(value.conjugate() * right.get(mask, 0j)
               for mask, value in left.items())


def run():
    rng = np.random.default_rng(20261001)
    kernel = PairKernel(cache_bytes=2 * 1024**2)
    arrays = {}
    def random_matrix(dim):
        return rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
    for i in range(10):
        k, f = random_matrix(2), random_matrix(6)
        if i % 2:
            k, f = k + k.T, f - f.T
        else:
            k, f = k - k.T, f + f.T
        k /= np.linalg.norm(k)
        f *= np.sqrt(2) / np.linalg.norm(f)
        idx = kernel.register(k, f, key=("random", i))
        arrays[idx] = np.kron(k, f)
    # A general one-body Kronecker insertion creates an antisymmetric SUM.
    k, f = kernel.factors(0)[0]
    o, g = random_matrix(2), random_matrix(6)
    terms = ((o @ k, g @ f), (k @ o.T, f @ g.T))
    idx = kernel.register_terms(terms, key="onebody_transform")
    arrays[idx] = sum(np.kron(a, b) for a, b in terms)
    assert len(kernel.factors(idx)) == 2
    cases = []
    started = time.perf_counter()
    for r in (0, 1, 2, 3, 4):
        for trial in range(6 if r < 4 else 3):
            bra = tuple(int(x) for x in rng.integers(0, len(arrays), size=r))
            ket = bra if trial == 0 else tuple(
                int(x) for x in rng.integers(0, len(arrays), size=r))
            expected = oracle([arrays[i] for i in bra], [arrays[i] for i in ket])
            t = time.perf_counter()
            actual = kernel.overlap(bra, ket)
            elapsed = time.perf_counter() - t
            error = abs(actual - expected)
            assert error <= 2e-11 * max(1, abs(expected)), (r, actual, expected)
            assert abs(kernel.overlap(ket, bra) - actual.conjugate()) < 1e-12
            assert abs(kernel.overlap(bra[::-1], ket[::-1]) - actual) < 1e-12
            cases.append(dict(pairs=r, absolute_error=error,
                              contraction_seconds=elapsed))
    # Repeated occurrences must NOT lose factorials; rank-two pairs square to 0.
    special = PairKernel()
    a = np.zeros((4, 4)); a[0, 1] = 1; a[1, 0] = -1
    rank2 = special.register(np.ones((1, 1)), a)
    assert abs(special.overlap((rank2, rank2), (rank2, rank2))) < 1e-14
    a[2, 3] = 1; a[3, 2] = -1
    rank4 = special.register(np.ones((1, 1)), a)
    assert abs(special.overlap((rank4, rank4), (rank4, rank4)) - 4) < 1e-14
    assert abs(special.overlap((rank4,), (rank4,)) - 2) < 1e-14
    assert special.overlap((), (rank4,)) == 0
    # Tiny-cache and disabled-cache calculations must give the same values.
    bounded = PairKernel(cache_bytes=1600)
    uncached = PairKernel(cache_bytes=0)
    for original in (bounded, uncached):
        for i in range(3):
            original.register_terms(kernel.factors(i))
        assert abs(original.overlap((0, 1, 2), (0, 1, 2))
                   - kernel.overlap((0, 1, 2), (0, 1, 2))) < 1e-13
        assert original.stats()["cache_accounted_bytes"] <= original.stats()["cache_budget_bytes"]
    assert bounded.stats()["cache_evictions"] > 0
    assert uncached.stats()["cache_entries"] == 0
    rejected = False
    try:
        special.register(np.ones((1, 1)), np.eye(4))
    except ValueError:
        rejected = True
    assert rejected
    report = dict(status="passed", oracle="tiny independent CAR/Fock enumeration, tests only",
                  random_complex_cases=len(cases),
                  maximum_absolute_error=max(c["absolute_error"] for c in cases),
                  seconds=time.perf_counter() - started,
                  cases=cases, kernel_stats=kernel.stats(),
                  bounded_cache_stats=bounded.stats(),
                  repeated_pair_factorial_check="passed",
                  pauli_null_check="passed", composite_pair_check="passed")
    return report


if __name__ == "__main__":
    report = run()
    path = Path(__file__).with_name("kernel_tests.json")
    path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "cases"}, indent=2))
