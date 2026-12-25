"""block2 Hamiltonian with  U(1)_N x SU(2) x U(1)_Lz  for the spin-free fuzzy-sphere integrals.

block2 0.5.4's built-in SAnySU2LZ mode gave wrong energies for our integrals (even with all
orb_sym = 0, also for a random one-body test), while the general custom-Hamiltonian path with
groups ("U1Fermi", "SU2", "SU2") is exact.  That custom path only knows XOR point groups, so
here we add Lz as an extra additive "U1" group and override the two quantum-number hooks
(`get_string_quanta`, `get_su2_string_quantum`) to add +lz for C and -lz for D.
Validated against the independent Fock ED (tests/test_block2_small.py).
"""
from __future__ import annotations

import numpy as np

LZ_SLOT = 3     # SX values: [N, twos_low, twos, Lz]


def make_driver(nm: int, twos: int, two_lz: int, *, scratch: str, n_threads: int,
                stack_mem: int = 1 << 30, mpi=None):
    from pyblock2.driver.core import DMRGDriver, SymmetryTypes

    d = DMRGDriver(scratch=scratch, symm_type=SymmetryTypes.SAnySU2, n_threads=n_threads,
                   stack_mem=stack_mem, mpi=mpi)
    d.set_symmetry_groups("U1Fermi", "SU2", "SU2", "U1")
    Q = d.bw.SX
    K = 2 * nm
    lz = [2 * (p // 2) - (nm - 1) for p in range(K)]
    site_basis = [[(Q(0, 0, 0, 0), 1), (Q(1, 1, 1, lz[p]), 1), (Q(2, 0, 0, 2 * lz[p]), 1)] for p in range(K)]
    ops = {"": np.eye(3),
           "C": np.array([[0, 0, 0], [1, 0, 0], [0, -(2 ** 0.5), 0]]),
           "D": np.array([[0, 2 ** 0.5, 0], [0, 0, 1], [0, 0, 0]])}
    d.initialize_system(n_sites=K, vacuum=Q(0, 0, 0, 0), target=Q(2 * nm, twos, twos, two_lz),
                        hamil_init=False, orb_sym=[1] * K)   # non-zero orb_sym switches on the hooks
    gh = d.get_custom_hamiltonian(site_basis, [ops for _ in range(K)], orb_dependent_ops="")
    cls = gh.__class__
    orig_su2 = cls.get_su2_string_quantum

    def get_string_quanta(self, ref, expr, idxs, k):
        l, r = ref[k], ref[-1] - ref[k]
        letters = [x for x in expr if x in "CD"]
        for j, (ex, ix) in enumerate(zip(letters, idxs)):
            dz = lz[ix] if ex == "C" else -lz[ix]
            if j < k:
                l.values[LZ_SLOT] += dz
            else:
                r.values[LZ_SLOT] += dz
        return l, r

    def get_su2_string_quantum(self, expr, idxs):
        q = orig_su2(self, expr, idxs)
        if len(expr) == 1 and len(idxs) == 0:      # orbital-independent part: strip Lz
            q.values[LZ_SLOT] = 0
        return q

    cls.get_string_quanta = get_string_quanta
    cls.get_su2_string_quantum = get_su2_string_quantum
    d.ghamil = gh
    d._fs_lz = lz
    return d


def build_mpo(d, e0: float, h: np.ndarray, g: np.ndarray, *, cutoff: float = 1e-14, iprint: int = 0):
    """O = e0 + sum h_pq (C+D)0 sqrt2 + 1/2 sum g_pqrs ((C+(C+D)0)1+D)0 (block2 QC convention)."""
    from pyblock2.driver.core import MPOAlgorithmTypes

    b = d.expr_builder()
    if e0 != 0:
        b.add_const(e0)
    if np.any(np.abs(h) > cutoff):
        b.add_sum_term("(C+D)0", np.ascontiguousarray(h), cutoff=cutoff, factor=np.sqrt(2))
    if np.any(np.abs(g) > cutoff):
        b.add_sum_term("((C+(C+D)0)1+D)0", np.ascontiguousarray(g), cutoff=cutoff, perm=[0, 2, 3, 1])
    return d.get_mpo(b.finalize(adjust_order=True), algo_type=MPOAlgorithmTypes.FastBipartite, iprint=iprint)
