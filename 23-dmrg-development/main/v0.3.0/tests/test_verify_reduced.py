"""Private cluster diagnostic. Random states only, no eigensolve or trial reads.

Run in a fresh process and a new scratch directory for each N and role.
PYTHONPATH=. python -B tests/test_verify_reduced.py 4 pair SCRATCH
"""
import argparse
import resource
import time
from pathlib import Path

import numpy as np

from fsdmrg import ab, model, verify_reduced, verify_state


def _compare(actual, expected, field):
    if not np.all(np.isfinite(actual)) or not np.allclose(actual, expected, rtol=0., atol=1e-10):
        raise AssertionError(f"reduced/Fock mismatch for {field}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("N", type=int, choices=(4, 5))
    parser.add_argument("role", choices=("pair", "current"))
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--skip-wide", action="store_true")
    args = parser.parse_args()
    args.scratch.mkdir(parents=True, exist_ok=False)
    nm, g = args.N, 0.613
    current = args.role == "current"
    j = 2 if current else 0
    d = ab.make_driver(nm, j, 0, j, scratch=str(args.scratch), n_threads=2)
    d.bw.b.Random.rand_seed(18700 + 10*nm + j)
    # Use a wide enough cap for the Fock copy's original move_right path.
    coeff = np.array([[-1.3]]) if current else np.array([[0.6, 1.0], [0.8, -0.75]])
    kets = [d.get_random_mps(tag=f"SRC{i}", bond_dim=4096, center=0, dot=1, full_fci=False)
            for i in range(len(coeff))]
    before = [(k.info.tag, k.center, k.dot, k.canonical_form) for k in kets]
    start = time.monotonic()
    expected = verify_state.verify(d, kets, coeff, nm, g, current)
    fock_s = time.monotonic() - start
    # Check both ordinary wrapper fallback and reuse of an unsimplified MPO.
    h = ab.build_mpo(d, model.hamiltonian(nm, g))
    start = time.monotonic()
    l2 = verify_reduced._raw_mpo(d, "L2", lambda: model.l_squared(nm))
    rows = verify_reduced.verify(d, kets, coeff, nm, g, current, mpos={"H": h, "L2": l2},
                                 skip_wide=args.skip_wide)
    reduced_s = time.monotonic() - start
    if len(rows) != len(expected):
        raise AssertionError("different number of roots")
    for row, reference in zip(rows, expected):
        if row.keys() != reference.keys():
            raise AssertionError("incomplete measurement")
        for key, value in row.items():
            _compare(value, reference[key], key)

    def project(op):
        mat = np.array([[float(d.expectation(bra, op, ket)) for ket in kets] for bra in kets])
        return np.diag(coeff.T @ mat @ coeff)

    # Also check the unmoved states. A truncation shared by both copy paths
    # would escape the preceding differential test.
    norm2 = project(d.get_identity_mpo())
    _compare(np.sqrt(norm2), [r["norm"] for r in rows], "original norm")
    _compare(project(h)/norm2, [r["energy"] for r in rows], "original H")

    # A nonzero scalar offset plus half the number operator has zero residual
    # on every input. This checks the constant and the near-cancellation path.
    shift = model.Op(const=1.25)
    for i in range(4*nm):
        shift.add_one(i, i, 0.5)
    raw = verify_reduced._raw_mpo(d, "offset", lambda: shift)
    target = (2*nm, j, 0, j)
    states = [verify_reduced._state(d, ket, f"OFFSET{i}", target) for i, ket in enumerate(kets)]
    x, y = verify_reduced._columns(states, target, raw, skip_wide=args.skip_wide)
    _compare(np.linalg.norm((y - (nm+1.25)*x) @ coeff, axis=0), 0., "constant residual")
    if before != [(k.info.tag, k.center, k.dot, k.canonical_form) for k in kets]:
        raise AssertionError("verification altered an input state")
    error = max(abs(row[k]-ref[k]) for row, ref in zip(rows, expected) for k in row)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(f"random N={nm} {args.role} passed max_abs={error:.3e} "
          f"fock_s={fock_s:.4f} reduced_s={reduced_s:.4f} process_peak_kib={peak}")


if __name__ == "__main__":
    main()
