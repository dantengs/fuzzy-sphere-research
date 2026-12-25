#!/usr/bin/env python3
"""N=4, Ne=8 full-DQCP exact-L projection oracle in FuzzifiED mode order.

The global modes are exactly ``mode = 4*orbital + flavour``.  Two independent
Hamiltonian constructions are compared:

* a literal Python transcription of FuzzifiED 1.3.0 ``GetIntMatrix``,
  ``GetDenIntTerms`` and ``GetPairIntTerms`` for pseudopotential ``[1.0]``;
* normalized maximal-J pair projectors and symplectic cross-pair transfers.

The q00, M=0 half-filled block includes every compatible flavour occupancy and
therefore includes the physical pair-transfer edges.  Its L=0 highest-weight
kernel supplies a small exact-L matrix oracle.  This still is not a four-tower
CFP/matrix-free backend.
"""

from __future__ import annotations

import argparse
import csv
import functools
import hashlib
import itertools
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np

from exact_l_oracle import Term, clebsch_gordan, operator_matrix


SCHEMA = "dqcp-n4-full-model-exact-l-oracle/v1"
MODEL_ID = "so5_dqcp_sp4_half_filled"
NF = 4


def fe_mode(nm: int, flavour: int, orbital: int) -> int:
    """Zero-based form of FuzzifiED's o=(m-1)*nf+f ordering."""

    if not (0 <= flavour < NF and 0 <= orbital < nm):
        raise ValueError("flavour or orbital out of range")
    return NF * orbital + flavour


def fe_state_quantum_numbers(nm: int, state: int) -> tuple[int, int, int, int]:
    particles = q1 = q2 = two_M = 0
    bits = state
    while bits:
        low = bits & -bits
        mode = low.bit_length() - 1
        orbital, flavour = divmod(mode, NF)
        particles += 1
        two_M += 2 * orbital - (nm - 1)
        q1 += 1 if flavour == 0 else -1 if flavour == 2 else 0
        q2 += 1 if flavour == 1 else -1 if flavour == 3 else 0
        bits ^= low
    return particles, two_M, q1, q2


def fe_state_flavour_counts(nm: int, state: int) -> tuple[int, int, int, int]:
    del nm
    counts = [0, 0, 0, 0]
    bits = state
    while bits:
        low = bits & -bits
        counts[(low.bit_length() - 1) % NF] += 1
        bits ^= low
    return tuple(counts)


@functools.lru_cache(maxsize=None)
def fe_basis(nm: int, particles: int, two_M: int, q1: int, q2: int) -> tuple[int, ...]:
    result = []
    for occupied in itertools.combinations(range(NF * nm), particles):
        state = sum(1 << mode for mode in occupied)
        if fe_state_quantum_numbers(nm, state) == (particles, two_M, q1, q2):
            result.append(state)
    return tuple(result)


def fe_raising_terms(nm: int) -> tuple[Term, ...]:
    two_j = nm - 1
    jj = 0.25 * two_j * (two_j + 2)
    result: list[Term] = []
    for orbital in range(nm - 1):
        magnetic = orbital - 0.5 * (nm - 1)
        coefficient = math.sqrt(jj - magnetic * (magnetic + 1.0))
        for flavour in range(NF):
            result.append(
                (
                    coefficient,
                    (
                        (True, fe_mode(nm, flavour, orbital + 1)),
                        (False, fe_mode(nm, flavour, orbital)),
                    ),
                )
            )
    return tuple(result)


def fe_raising_matrix(
    nm: int, particles: int, two_M: int, q1: int = 0, q2: int = 0
) -> tuple[tuple[int, ...], tuple[int, ...], np.ndarray]:
    source = fe_basis(nm, particles, two_M, q1, q2)
    target = fe_basis(nm, particles, two_M + 2, q1, q2)
    return source, target, operator_matrix(source, target, fe_raising_terms(nm))


@dataclass(frozen=True)
class FEHighestWeightBasis:
    states: tuple[int, ...]
    coefficients: np.ndarray
    raising_residual: float


def fe_highest_weight_basis(
    nm: int, particles: int, two_L: int, q1: int = 0, q2: int = 0
) -> FEHighestWeightBasis:
    states, _, raising = fe_raising_matrix(nm, particles, two_L, q1, q2)
    if raising.shape[0] == 0:
        nullspace = np.eye(len(states))
    else:
        _, singular_values, vh = np.linalg.svd(raising, full_matrices=True)
        scale = singular_values[0] if singular_values.size else 1.0
        tolerance = max(raising.shape) * np.finfo(float).eps * max(scale, 1.0)
        rank = int(np.count_nonzero(singular_values > tolerance))
        nullspace = vh[rank:, :].T
    for column in range(nullspace.shape[1]):
        pivot = np.flatnonzero(np.abs(nullspace[:, column]) > 1e-12)
        if pivot.size and nullspace[pivot[0], column] < 0:
            nullspace[:, column] *= -1
    return FEHighestWeightBasis(
        states, nullspace, float(np.linalg.norm(raising @ nullspace))
    )


def _canonical_quartic(
    coefficient: float, o1: int, o2: int, o3: int, o4: int
) -> tuple[tuple[tuple[bool, int], ...], float] | None:
    """FuzzifiED SimplifyTerms order: creators ascending, annihilators descending."""

    if o1 == o2 or o3 == o4:
        return None
    if o1 > o2:
        o1, o2 = o2, o1
        coefficient = -coefficient
    if o3 < o4:
        o3, o4 = o4, o3
        coefficient = -coefficient
    return ((True, o1), (True, o2), (False, o3), (False, o4)), coefficient


def _simplified_term_dict(raw_terms: Iterable[tuple[float, int, int, int, int]]) -> dict[tuple[tuple[bool, int], ...], float]:
    result: dict[tuple[tuple[bool, int], ...], float] = {}
    for coefficient, o1, o2, o3, o4 in raw_terms:
        canonical = _canonical_quartic(coefficient, o1, o2, o3, o4)
        if canonical is None:
            continue
        operators, value = canonical
        result[operators] = result.get(operators, 0.0) + value
    return {operators: value for operators, value in result.items() if abs(value) > 1e-14}


def maximal_j_kernel(nm: int, m1: int, m2: int, m3: int) -> tuple[int, float] | None:
    """Literal GetIntMatrix orbital kernel for ps_pot=[1.0]."""

    m4 = m1 + m2 - m3
    if not 0 <= m4 < nm:
        return None
    two_j = nm - 1
    two_J = 2 * (nm - 1)
    two_m1 = 2 * m1 - two_j
    two_m2 = 2 * m2 - two_j
    two_m3 = 2 * m3 - two_j
    two_m4 = 2 * m4 - two_j
    two_total_m = two_m1 + two_m2
    coefficient = clebsch_gordan(
        two_j, two_m1, two_j, two_m2, two_J, two_total_m
    ) * clebsch_gordan(two_j, two_m4, two_j, two_m3, two_J, two_total_m)
    return m4, coefficient


def literal_fuzzified_component_terms(nm: int) -> dict[str, dict[tuple[tuple[bool, int], ...], float]]:
    """Transcribe the FuzzifiED 1.3.0 normal-ordered loops for the DQCP."""

    density_raw = []
    pair_raw = []
    omega_pairs = ((2, 0), (3, 1))  # zero-based Omega[3,1], Omega[4,2]
    omega_adjoint_pairs = ((0, 2), (1, 3))
    for m1 in range(nm):
        for m2 in range(nm):
            for m3 in range(nm):
                kernel = maximal_j_kernel(nm, m1, m2, m3)
                if kernel is None:
                    continue
                m4, coefficient = kernel
                if abs(coefficient) <= 1e-15:
                    continue
                for f1 in range(NF):
                    for f2 in range(NF):
                        density_raw.append(
                            (
                                coefficient,
                                fe_mode(nm, f1, m1),
                                fe_mode(nm, f2, m2),
                                fe_mode(nm, f2, m3),
                                fe_mode(nm, f1, m4),
                            )
                        )
                for f1, f2 in omega_pairs:
                    for f3, f4 in omega_adjoint_pairs:
                        pair_raw.append(
                            (
                                coefficient,
                                fe_mode(nm, f1, m1),
                                fe_mode(nm, f2, m2),
                                fe_mode(nm, f3, m3),
                                fe_mode(nm, f4, m4),
                            )
                        )
    return {
        "Hden": _simplified_term_dict(density_raw),
        "Hpair": _simplified_term_dict(pair_raw),
    }


def load_exported_fuzzified_terms(path: Path) -> tuple[dict[str, dict[tuple[tuple[bool, int], ...], complex]], dict[str, str]]:
    components: dict[str, dict[tuple[tuple[bool, int], ...], complex]] = {
        "Hden": {},
        "Hpair": {},
    }
    metadata: dict[str, str] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["schema_version"] != "dqcp-fuzzified-terms/v1" or row["model_id"] != MODEL_ID:
                raise ValueError("exported Terms identity mismatch")
            if row["nm"] != "4" or row["component"] not in components:
                raise ValueError("export contains an unexpected size or component")
            metadata["fuzzified_version"] = row["fuzzified_version"]
            values = tuple(int(value) for value in row["cstr"].split(","))
            if len(values) != 8 or values[0::2] != (1, 1, 0, 0):
                raise ValueError("only normal-ordered quartic Terms are accepted")
            operators = tuple((bool(values[index]), values[index + 1] - 1) for index in range(0, 8, 2))
            coefficient = complex(float(row["coeff_real"]), float(row["coeff_imag"]))
            components[row["component"]][operators] = coefficient
    if metadata.get("fuzzified_version") != "1.3.0":
        raise ValueError("oracle requires FuzzifiED 1.3.0 Terms")
    return components, metadata


def compare_term_dictionaries(
    literal: Mapping[tuple[tuple[bool, int], ...], complex],
    exported: Mapping[tuple[tuple[bool, int], ...], complex],
) -> dict[str, object]:
    keys = set(literal) | set(exported)
    differences = np.array([literal.get(key, 0.0) - exported.get(key, 0.0) for key in keys])
    reference = np.array([exported.get(key, 0.0) for key in keys])
    max_error = float(np.max(np.abs(differences))) if differences.size else 0.0
    relative_error = float(np.linalg.norm(differences) / max(np.linalg.norm(reference), 1.0))
    return {
        "literal_term_count": len(literal),
        "exported_term_count": len(exported),
        "key_sets_equal": set(literal) == set(exported),
        "max_coefficient_error": max_error,
        "relative_coefficient_error": relative_error,
        "accepted": set(literal) == set(exported) and max_error < 2e-14,
    }


def fe_pair_creation_terms(
    nm: int, pair: tuple[int, int], two_J: int, pair_two_M: int
) -> tuple[Term, ...]:
    first, second = pair
    if not (0 <= first < second < NF):
        raise ValueError("DQCP pair oracle uses canonical distinct flavour pairs")
    two_j = nm - 1
    result: list[Term] = []
    for m1 in range(nm):
        two_m1 = 2 * m1 - two_j
        for m2 in range(nm):
            two_m2 = 2 * m2 - two_j
            coefficient = clebsch_gordan(
                two_j, two_m1, two_j, two_m2, two_J, pair_two_M
            )
            if abs(coefficient) > 1e-15:
                result.append(
                    (
                        coefficient,
                        (
                            (True, fe_mode(nm, first, m1)),
                            (True, fe_mode(nm, second, m2)),
                        ),
                    )
                )
    return tuple(result)


PAIR_CHARGES = ((1, 0), (0, 1), (-1, 0), (0, -1))


def fe_pair_creation_matrix(
    nm: int,
    particles: int,
    target_two_M: int,
    target_q1: int,
    target_q2: int,
    pair: tuple[int, int],
    two_J: int,
    pair_two_M: int,
) -> tuple[tuple[int, ...], tuple[int, ...], np.ndarray]:
    target = fe_basis(nm, particles, target_two_M, target_q1, target_q2)
    pair_q1 = PAIR_CHARGES[pair[0]][0] + PAIR_CHARGES[pair[1]][0]
    pair_q2 = PAIR_CHARGES[pair[0]][1] + PAIR_CHARGES[pair[1]][1]
    source = fe_basis(
        nm,
        particles - 2,
        target_two_M - pair_two_M,
        target_q1 - pair_q1,
        target_q2 - pair_q2,
    )
    matrix = operator_matrix(
        source, target, fe_pair_creation_terms(nm, pair, two_J, pair_two_M)
    )
    return source, target, matrix


def pair_identity_components(
    nm: int, particles: int, two_M: int, q1: int = 0, q2: int = 0
) -> tuple[tuple[int, ...], np.ndarray, np.ndarray]:
    """Hden=2 sum_(f<g) Afg†Afg; Hpair=(A02†+A13†)(A02+A13)."""

    basis = fe_basis(nm, particles, two_M, q1, q2)
    density = np.zeros((len(basis), len(basis)))
    pair_component = np.zeros_like(density)
    two_J = 2 * (nm - 1)
    for pair in itertools.combinations(range(NF), 2):
        for pair_two_M in range(-two_J, two_J + 1, 2):
            _, target, creation = fe_pair_creation_matrix(
                nm, particles, two_M, q1, q2, pair, two_J, pair_two_M
            )
            if target != basis:
                raise AssertionError("pair target basis mismatch")
            density += 2.0 * (creation @ creation.T)
    symplectic_pairs = ((0, 2), (1, 3))
    for pair_two_M in range(-two_J, two_J + 1, 2):
        matrices = []
        common_source = None
        for pair in symplectic_pairs:
            source, target, creation = fe_pair_creation_matrix(
                nm, particles, two_M, q1, q2, pair, two_J, pair_two_M
            )
            if target != basis:
                raise AssertionError("symplectic target basis mismatch")
            if common_source is None:
                common_source = source
            elif source != common_source:
                raise AssertionError("symplectic pair channels have different sources")
            matrices.append(creation)
        combined = matrices[0] + matrices[1]
        pair_component += combined @ combined.T
    return basis, density, pair_component


def matrices_from_terms(
    nm: int,
    particles: int,
    two_M: int,
    q1: int,
    q2: int,
    components: Mapping[str, Mapping[tuple[tuple[bool, int], ...], complex]],
) -> tuple[tuple[int, ...], dict[str, np.ndarray]]:
    basis = fe_basis(nm, particles, two_M, q1, q2)
    matrices = {}
    for name, terms in components.items():
        if any(abs(complex(value).imag) > 1e-14 for value in terms.values()):
            raise ValueError("real DQCP oracle received complex Terms")
        real_terms = tuple((float(complex(value).real), operators) for operators, value in terms.items())
        matrices[name] = operator_matrix(basis, basis, real_terms)
    return basis, matrices


def _relative_norm(residual: np.ndarray, *scales: np.ndarray) -> float:
    denominator = max(*(float(np.linalg.norm(scale)) for scale in scales), 1.0)
    return float(np.linalg.norm(residual) / denominator)


def _matrix_digest(matrix: np.ndarray) -> str:
    rounded = np.round(np.asarray(matrix, dtype="<f8"), decimals=13)
    return hashlib.sha256(rounded.tobytes(order="C")).hexdigest()


@dataclass(frozen=True)
class N4OracleResult:
    payload: dict[str, object]
    highest_weight: FEHighestWeightBasis
    projected_hden: np.ndarray
    projected_hpair: np.ndarray


def build_n4_oracle(export_path: Path | None = None) -> N4OracleResult:
    nm = 4
    particles = 8
    export = (export_path or Path(__file__).with_name("fuzzified_n4_terms.tsv")).resolve()
    exported_terms, metadata = load_exported_fuzzified_terms(export)
    literal_terms = literal_fuzzified_component_terms(nm)
    term_gates = {
        name: compare_term_dictionaries(literal_terms[name], exported_terms[name])
        for name in ("Hden", "Hpair")
    }
    if not all(bool(gate["accepted"]) for gate in term_gates.values()):
        raise AssertionError(f"literal FuzzifiED Terms mismatch: {term_gates}")

    blocks = {}
    identity_blocks = {}
    for two_M in (0, 2):
        basis, matrices = matrices_from_terms(
            nm, particles, two_M, 0, 0, exported_terms
        )
        identity_basis, density_identity, pair_identity = pair_identity_components(
            nm, particles, two_M
        )
        if basis != identity_basis:
            raise AssertionError("literal and pair-identity bases disagree")
        blocks[two_M] = (basis, matrices)
        identity_blocks[two_M] = {
            "Hden": density_identity,
            "Hpair": pair_identity,
        }

    model_identity_gates = {}
    hermiticity_gates = {}
    for name in ("Hden", "Hpair"):
        literal = blocks[0][1][name]
        pair_identity = identity_blocks[0][name]
        identity_residual = _relative_norm(literal - pair_identity, literal, pair_identity)
        hermiticity_residual = _relative_norm(literal - literal.T, literal)
        model_identity_gates[name] = {
            "relative_matrix_error": identity_residual,
            "accepted": identity_residual < 1e-12,
        }
        hermiticity_gates[name] = {
            "relative_error": hermiticity_residual,
            "accepted": hermiticity_residual < 1e-13,
        }
        if not model_identity_gates[name]["accepted"] or not hermiticity_gates[name]["accepted"]:
            raise AssertionError(f"N=4 component gate failed for {name}")

    basis0, basis1, raising = fe_raising_matrix(nm, particles, 0)
    if basis0 != blocks[0][0] or basis1 != blocks[2][0]:
        raise AssertionError("rotation and Hamiltonian bases disagree")
    rotation_gates = {}
    for name in ("Hden", "Hpair"):
        h0 = blocks[0][1][name]
        h1 = blocks[2][1][name]
        residual = h1 @ raising - raising @ h0
        relative = _relative_norm(residual, h1 @ raising, raising @ h0)
        rotation_gates[name] = {"relative_Lplus_commutator": relative, "accepted": relative < 1e-12}
        if not rotation_gates[name]["accepted"]:
            raise AssertionError(f"rotation gate failed for {name}")

    highest = fe_highest_weight_basis(nm, particles, 0)
    if highest.states != basis0:
        raise AssertionError("highest-weight and Hamiltonian bases disagree")
    gram_error = _relative_norm(
        highest.coefficients.T @ highest.coefficients - np.eye(highest.coefficients.shape[1]),
        np.eye(highest.coefficients.shape[1]),
    )
    if highest.raising_residual > 1e-11 or gram_error > 1e-12:
        raise AssertionError("highest-weight isometry gate failed")

    projected = {
        name: highest.coefficients.T @ blocks[0][1][name] @ highest.coefficients
        for name in ("Hden", "Hpair")
    }
    rng = np.random.default_rng(20260914)
    complex_probe_gates = {}
    for name, matrix in blocks[0][1].items():
        vector = rng.normal(size=len(basis0)) + 1j * rng.normal(size=len(basis0))
        expectation = np.vdot(vector, matrix @ vector)
        error = abs(expectation.imag) / max(abs(expectation.real), 1.0)
        complex_probe_gates[name] = {
            "relative_imaginary_expectation": float(error),
            "accepted": bool(error < 1e-12),
        }
        if not complex_probe_gates[name]["accepted"]:
            raise AssertionError(f"complex Hermiticity probe failed for {name}")

    if any(fe_state_quantum_numbers(nm, state) != (particles, 0, 0, 0) for state in basis0):
        raise AssertionError("particle/charge sector contamination")

    flavour_counts = [fe_state_flavour_counts(nm, state) for state in basis0]
    occupancy_change_edges = {}
    for name in ("Hden", "Hpair"):
        matrix = blocks[0][1][name]
        count = sum(
            1
            for row in range(len(basis0))
            for column in range(len(basis0))
            if flavour_counts[row] != flavour_counts[column]
            and abs(matrix[row, column]) > 1e-13
        )
        occupancy_change_edges[name] = count
    if occupancy_change_edges["Hden"] != 0 or occupancy_change_edges["Hpair"] == 0:
        raise AssertionError("density/pair flavour-occupancy action gate failed")

    component_summaries = {}
    for name in ("Hden", "Hpair"):
        matrix = projected[name]
        eigenvalues = np.linalg.eigvalsh(matrix)
        component_summaries[name] = {
            "projected_matrix_sha256_round13": _matrix_digest(matrix),
            "projected_trace": float(np.trace(matrix)),
            "projected_frobenius_norm": float(np.linalg.norm(matrix)),
            "projected_eigenvalues": [float(value) for value in eigenvalues],
        }

    payload: dict[str, object] = {
        "schema_version": SCHEMA,
        "model_id": MODEL_ID,
        "nm": nm,
        "nf": NF,
        "ne": particles,
        "sector": "q00: q1=q2=0",
        "mode_order": "FuzzifiED orbital-major: zero_based_mode=4*orbital+flavour",
        "fuzzified_version": metadata["fuzzified_version"],
        "fuzzified_terms_export": str(export),
        "fuzzified_terms_export_sha256": hashlib.sha256(export.read_bytes()).hexdigest(),
        "m_scheme_M0_dimension": len(basis0),
        "m_scheme_M1_dimension": len(basis1),
        "exact_L0_dimension": highest.coefficients.shape[1],
        "expected_exact_L0_from_weight_difference": len(basis0) - len(basis1),
        "highest_weight_raising_residual": highest.raising_residual,
        "highest_weight_gram_relative_error": gram_error,
        "termwise_fuzzified_equivalence": term_gates,
        "pair_channel_model_identity": model_identity_gates,
        "hermiticity": hermiticity_gates,
        "rotation": rotation_gates,
        "complex_probe_hermiticity": complex_probe_gates,
        "particle_number_and_cartan_preserved": True,
        "individual_flavour_occupancy_change_edges": occupancy_change_edges,
        "pair_transfer_edges_present": True,
        "components": component_summaries,
        "n4_full_model_oracle_ready": True,
        "backend_ready": False,
        "backend_blocker": (
            "The global-Fock N=4 matrices and exact-L projection are an acceptance "
            "oracle only. No four-tower CFP/reduced-tensor matvec, compact C/D8 basis, "
            "or reduced SO(5) Casimir/rectangular-operator implementation exists yet."
        ),
    }
    return N4OracleResult(payload, highest, projected["Hden"], projected["Hpair"])


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terms", type=Path, default=Path(__file__).with_name("fuzzified_n4_terms.tsv"))
    parser.add_argument("--output", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    result = build_n4_oracle(args.terms)
    rendered = json.dumps(result.payload, indent=2, sort_keys=True) + "\n"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(
        json.dumps(
            {
                "n4_full_model_oracle_ready": result.payload["n4_full_model_oracle_ready"],
                "backend_ready": result.payload["backend_ready"],
                "m_scheme_M0_dimension": result.payload["m_scheme_M0_dimension"],
                "exact_L0_dimension": result.payload["exact_L0_dimension"],
                "termwise_fuzzified_equivalence": result.payload[
                    "termwise_fuzzified_equivalence"
                ],
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
