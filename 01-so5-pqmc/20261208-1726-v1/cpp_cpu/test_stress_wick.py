"""Independent fixed-particle Fock oracle for pair-tensor Wick contractions.

States are C(2N,N) by C(2N,N) arrays. Pair annihilation uses sparse one-spin
maps, never a dense operator on the full two-spin Hilbert space.
"""
from itertools import combinations
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy import sparse
from scipy.linalg import expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cpp_cpu.operators import (PairStressGEVP, PairStress, pair_stress_tensor_coefficients,
    operator_spec, operator_plan_fingerprint, parse_operator_spec)
from cpp_cpu.wrapper import measure_pair_cpp, CompiledPlan
from so5_sphere_qmc.banded import BandedChannels
from so5_sphere_qmc.correlators import PropagatorCache, build_pair_wavefunctions


def tensor_matrices(J):
    """Independent commutator construction in ascending m order."""
    m = np.arange(-J, J+1)
    z = 3*m*m-J*(J+1)
    tensors = {0: np.diag(z/np.linalg.norm(z))}
    jp = np.diag(np.sqrt((J-m[:-1])*(J+m[:-1]+1)), -1)
    for M in (1, 2):
        old = tensors[M-1]
        tensors[M] = (jp@old-old@jp)/np.sqrt((3-M)*(2+M))
        tensors[-M] = (-1)**M*tensors[M].T
    return tensors


class PairFockOracle:
    def __init__(self, n):
        self.n, self.d = n, 2*n
        self.occupied = np.array(list(combinations(range(2*n), n)), dtype=int)
        smaller = list(combinations(range(2*n), n-1))
        index = {bits: i for i, bits in enumerate(smaller)}
        self.ann = []
        for orbital in range(2*n):
            row, col, data = [], [], []
            for column, bits in enumerate(self.occupied):
                where = np.flatnonzero(bits == orbital)
                if len(where):
                    position = int(where[0])
                    row.append(index[tuple(np.delete(bits, position))])
                    col.append(column)
                    data.append((-1.)**position)
            self.ann.append(sparse.csr_matrix((data, (row, col)),
                shape=(len(smaller), len(self.occupied))))
        v0, v2, _, _ = build_pair_wavefunctions(n)
        self.modes, self.offsets, self.tensors = [], [], []
        for k, modes in enumerate((v0, v2) if n >= 4 else (v0,)):
            self.offsets.append(len(self.modes))
            self.tensors.append(tensor_matrices(n-1-2*k))
            for _, _, _, wave in modes:
                terms = []
                for x, y in zip(*np.nonzero(wave)):
                    for v in (0, 1):
                        terms.append((2*x+v, 2*y+1-v, wave[x,y]))
                self.modes.append(terms)

    def slater(self, columns):
        return np.linalg.det(columns[self.occupied])

    def exterior(self, matrix):
        minors = matrix[self.occupied[:, None, :, None], self.occupied[None, :, None, :]]
        return np.linalg.det(minors)

    def annihilate(self, mode, state):
        result = None
        for u, d, weight in self.modes[mode]:
            value = weight*(self.ann[d]@(self.ann[u]@state).T).T
            result = value if result is None else result+value
        return result

    def create(self, mode, state):
        result = None
        for u, d, weight in self.modes[mode]:
            value = weight*(self.ann[d].T@(self.ann[u].T@state).T).T
            result = value if result is None else result+value
        return result

    def components(self, state):
        reduced = [self.annihilate(p, state) for p in range(len(self.modes))]
        result = {}
        for M in range(-2, 3):
            result[M] = []
            for offset, tensors in zip(self.offsets, self.tensors):
                tensor = tensors[M]
                out = np.zeros_like(state)
                for q, p in zip(*np.nonzero(tensor)):
                    out += tensor[q,p]*self.create(offset+q, reduced[offset+p])
                result[M].append(out)
        return result

    def correlators(self, before, between, after):
        trials = [np.eye(self.d)[:, spin::2] for spin in (0, 1)]
        right = np.outer(*(self.slater(before@p) for p in trials))
        # Left endpoint is a transition bra; it must not be replaced by the
        # conjugate of the right endpoint or by a Hermitian density.
        bra = np.outer(*(self.slater((p.T@after).T) for p in trials))
        evolution = self.exterior(between)
        def propagate(state):
            return evolution@state@evolution.T
        denominator = np.sum(bra*propagate(right))
        early, late = self.components(right), self.components(bra.conj())
        return {M: np.array([[np.vdot(a, propagate(b))/denominator
                              for b in early[M]] for a in late[M]])
                for M in range(-2, 3)}


class TensorCoefficientTests(unittest.TestCase):
    def test_compiled_coefficients_and_versioned_spec(self):
        op = PairStressGEVP()
        self.assertEqual(parse_operator_spec(operator_spec(op)), op)
        self.assertEqual(operator_spec(op)['convention_version'], 'pair-stress-cg-v1')
        self.assertNotIn('convention_version', operator_spec(PairStress()))
        with self.assertRaisesRegex(ValueError, 'convention version'):
            PairStressGEVP(convention_version='unknown')
        for n in (2, 3, 4, 5):
            plan = CompiledPlan(n, [op, PairStressGEVP('imag', component='imag')])
            self.assertEqual(plan.descriptors[0].left_matrix, plan.descriptors[1].left_matrix)
            self.assertEqual(len(plan.matrices), 5*(1+(n >= 4)))
            self.assertEqual(plan.block_metadata[op.name]['convention_version'], op.convention_version)
            self.assertEqual(plan.fingerprint,
                operator_plan_fingerprint(plan.operators, n=n, avg_spatial=True))
            for k, J in enumerate([n-1, n-3][:1+(n >= 4)]):
                for M, tensor in tensor_matrices(J).items():
                    actual = plan.matrices[plan.descriptors[0].left_matrix+5*k+M+2]
                    np.testing.assert_allclose(actual[:2*J+1,:2*J+1], tensor, atol=8e-15)
                    self.assertFalse(np.any(actual[2*J+1:]))
                    self.assertFalse(np.any(actual[:,2*J+1:]))

    def test_all_components_normalized_and_cg_ladder(self):
        for J in range(1, 12):
            for M, tensor in tensor_matrices(J).items():
                m, coefficients = pair_stress_tensor_coefficients(J, M)
                np.testing.assert_allclose(coefficients, tensor[m+M+J, m+J], atol=8e-15)
                self.assertAlmostEqual(float(coefficients@coefficients), 1., places=13)


class StressWickTests(unittest.TestCase):
    def test_malformed_native_coefficient_descriptors_fail_closed(self):
        import ctypes as ct
        from cpp_cpu.wrapper import Engine, ptr
        engine = Engine(4, 1., .09, operators=[PairStressGEVP()])
        plan = engine.plan
        descriptor = plan.descriptors[0]
        original_offset = descriptor.left_matrix
        original = plan.matrices.copy()
        greens = np.zeros((8, 8, 8), dtype=np.complex128)
        output = np.empty((3, plan.width))
        def rejected(pattern):
            with self.assertRaisesRegex(FloatingPointError, pattern):
                engine.lib.dq_measure_pair_plan(ct.byref(engine.tables), ct.byref(plan.native),
                    ptr(greens), ptr(output))
        for offset in (-1, plan.native.nmatrices-1, plan.native.nmatrices):
            descriptor.left_matrix = offset
            rejected('descriptor')
        descriptor.left_matrix = original_offset
        descriptor.right_matrix = original_offset
        rejected('descriptor')
        descriptor.right_matrix = -1
        plan.matrices[original_offset, -1, -1] = .1
        rejected('magnetic support')
        plan.matrices[:] = original
        plan.matrices[original_offset, 0, 0] = 1j
        rejected('finite real')
        plan.matrices[:] = original
        plan.matrices[original_offset] *= 2
        rejected('unit norm')
        plan.matrices[:] = original
        plan.matrices[original_offset+2] *= -1
        rejected('positive quadrupole')

    def test_random_hs_fock_each_m_and_average(self):
        for n in (2, 3, 4, 5):
            with self.subTest(n=n):
                rng = np.random.default_rng(93415+n)
                channels = BandedChannels(n, 1., .09)
                fields = rng.normal(scale=.8, size=(4, channels.n_fields))
                layers = np.array([expm(x) for x in channels.assemble(fields)])
                greens = tuple(x[0] for x in PropagatorCache(layers[:, None]).displaced_pair(1, 3))
                self.assertGreater(np.max(np.abs(greens[0]-greens[0].conj().T)), 1e-7)
                exact = PairFockOracle(n).correlators(layers[0], layers[2]@layers[1], layers[3])
                operators = [PairStressGEVP('r'+str(M), M=M) for M in range(-2, 3)]
                operators += [PairStressGEVP('i'+str(M), M=M, component='imag') for M in range(-2, 3)]
                operators += [PairStressGEVP('avg'), PairStressGEVP('avg_i', component='imag'), PairStress()]
                two, late, early = measure_pair_cpp(n, 1., .09, greens, operators=operators)
                for M in range(-2, 3):
                    np.testing.assert_allclose(two['r'+str(M)]+1j*two['i'+str(M)], exact[M],
                                               rtol=3e-10, atol=3e-11)
                expected = sum(exact.values())/5
                np.testing.assert_allclose(two['avg']+1j*two['avg_i'], expected, rtol=3e-10, atol=3e-11)
                isolated = measure_pair_cpp(n, 1., .09, greens, operators=[PairStressGEVP('alone')])[0]
                np.testing.assert_array_equal(isolated['alone'], two['avg'])
                inherited = measure_pair_cpp(n, 1., .09, greens, avg_spatial=False,
                    operators=[PairStressGEVP('m0')])[0]
                np.testing.assert_array_equal(inherited['m0'], two['r0'])
                self.assertNotIn('avg', early)
                self.assertNotIn('avg', late)
                J=n-1
                norm2=sum((3*m*m-J*(J+1))**2 for m in range(-J,J+1))
                np.testing.assert_allclose(two['stress_Tmn'], exact[0][0,0].real*norm2/n**4,
                                           rtol=3e-10, atol=3e-11)


if __name__ == '__main__':
    unittest.main()
