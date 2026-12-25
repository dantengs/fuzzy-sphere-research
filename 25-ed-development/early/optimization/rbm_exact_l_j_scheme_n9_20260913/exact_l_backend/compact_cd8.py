"""Compact ``C=P*Ry`` and D8 projection on an exact-``L`` Fock isometry.

This is deliberately a small bridge: it consumes the N=4 global-Fock
highest-weight isometry from :mod:`exact_l_oracle.dqcp_n4_oracle`, realizes
the signed QNOffd maps on that m-scheme basis, and only then compresses to a
chosen ``C x D8`` block.  It is not a four-tower CFP or SO(5)-copy backend.
"""

from __future__ import annotations

import importlib.util
import sys
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType
from typing import Mapping

import numpy as np


@dataclass(frozen=True)
class D8Row:
    """A D8 irrep, or the fixed ``X1=+1, X2=-1`` row of its 2D irrep."""

    label: str
    x1: int
    x2: int
    exchange: int | None
    irrep_dimension: int


D8_ROWS = (
    D8Row("W+++", 1, 1, 1, 1),
    D8Row("W++-", 1, 1, -1, 1),
    D8Row("W+-0_row", 1, -1, None, 2),
    D8Row("W--+", -1, -1, 1, 1),
    D8Row("W---", -1, -1, -1, 1),
)
_ROWS = {row.label: row for row in D8_ROWS}
_ROWS["W+−0_row"] = _ROWS["W+-0_row"]  # census spelling compatibility


@dataclass(frozen=True)
class CompactRepresentation:
    """Exact-L representation matrices in an orthonormal highest-weight basis."""

    c: np.ndarray
    x1: np.ndarray
    x2: np.ndarray
    x: np.ndarray

    @property
    def dimension(self) -> int:
        return self.c.shape[0]


@dataclass(frozen=True)
class CompactBlock:
    """An orthonormal target isometry and the two compressed N=4 components."""

    c_eigenvalue: int
    d8_row: str
    isometry: np.ndarray
    projector: np.ndarray
    hden: np.ndarray
    hpair: np.ndarray


def _oracle_dir() -> Path:
    return Path(__file__).resolve().parents[1] / "exact_l_oracle"


def _repository_root() -> Path:
    return Path(__file__).resolve().parents[3]


def _oracle_module() -> ModuleType:
    directory = _oracle_dir()
    if str(directory) not in sys.path:
        sys.path.insert(0, str(directory))
    import dqcp_n4_oracle

    return dqcp_n4_oracle


def _census_module() -> ModuleType:
    path = _repository_root() / (
        "optimization/science_first_repo_20260910/dqcp_reproduction/"
        "dqcp_analysis/dqcp_exact_census.py"
    )
    spec = importlib.util.spec_from_file_location("compact_cd8_census", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load DQCP signed-transform convention from {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _matrix_of_transform(transform: object, states: tuple[int, ...], source: ModuleType) -> np.ndarray:
    """Signed global-Fock matrix for an exact census ``Transform``."""

    index = {state: column for column, state in enumerate(states)}
    matrix = np.zeros((len(states), len(states)))
    for column, state in enumerate(states):
        image, phase = source.transform_config_phase(transform, state)
        row = index.get(image)
        if row is None:
            raise ValueError("discrete transform does not preserve the supplied m-scheme basis")
        matrix[row, column] = phase
    return matrix


def representation_from_highest_weight(
    nm: int, states: tuple[int, ...], highest_weight_isometry: np.ndarray
) -> CompactRepresentation:
    """Construct ``C, X1, X2, X`` after an arbitrary exact-L projection.

    This is the adapter seam for a future four-tower exact-L isometry: pass its
    m-scheme state ordering and orthonormal columns here.  No tower labels are
    assumed or created.
    """

    source = _census_module()
    particle_hole, x1, x2, exchange, rotation_y = source.dqcp_generators(nm)
    c_transform = source.compose(particle_hole, rotation_y)
    q = np.asarray(highest_weight_isometry, dtype=float)
    return CompactRepresentation(
        *(q.T @ _matrix_of_transform(transform, states, source) @ q
          for transform in (c_transform, x1, x2, exchange))
    )


def n4_representation() -> tuple[CompactRepresentation, Mapping[str, np.ndarray]]:
    """Return the real N=4, q00, L=0 representation and exact-L components."""

    oracle = _oracle_module().build_n4_oracle()
    representation = representation_from_highest_weight(
        4, oracle.highest_weight.states, oracle.highest_weight.coefficients
    )
    return representation, {"Hden": oracle.projected_hden, "Hpair": oracle.projected_hpair}


def _row(row: str | D8Row) -> D8Row:
    if isinstance(row, D8Row):
        return row
    try:
        return _ROWS[row]
    except KeyError as error:
        raise ValueError(f"unknown D8 row {row!r}") from error


def projector(representation: CompactRepresentation, c_eigenvalue: int, row: str | D8Row) -> np.ndarray:
    """Orthogonal projector for a C eigenvalue and a one-dimensional D8 row.

    The two-dimensional D8 irrep is represented by its conventional
    ``X1=+1, X2=-1`` row, so its returned rank is the multiplicity rather than
    twice the multiplicity.  This matches the exact-L census convention.
    """

    if c_eigenvalue not in (-1, 1):
        raise ValueError("C eigenvalue must be +/-1")
    d8 = _row(row)
    identity = np.eye(representation.dimension)
    result = 0.5 * (identity + c_eigenvalue * representation.c)
    result = result @ (0.5 * (identity + d8.x1 * representation.x1))
    result = result @ (0.5 * (identity + d8.x2 * representation.x2))
    if d8.exchange is not None:
        result = result @ (0.5 * (identity + d8.exchange * representation.x))
    return 0.5 * (result + result.T)


def isometry_from_projector(projector_matrix: np.ndarray, tolerance: float = 1e-10) -> np.ndarray:
    """Return orthonormal columns spanning a Hermitian projector's image."""

    values, vectors = np.linalg.eigh(0.5 * (projector_matrix + projector_matrix.T))
    selected = values > 1.0 - tolerance
    return vectors[:, selected]


def compact_block(
    representation: CompactRepresentation,
    components: Mapping[str, np.ndarray],
    c_eigenvalue: int = 1,
    row: str | D8Row = "W+++",
) -> CompactBlock:
    """Project and compress Hden/Hpair into one C x D8 target block."""

    d8 = _row(row)
    projection = projector(representation, c_eigenvalue, d8)
    isometry = isometry_from_projector(projection)
    return CompactBlock(
        c_eigenvalue,
        d8.label,
        isometry,
        projection,
        isometry.T @ components["Hden"] @ isometry,
        isometry.T @ components["Hpair"] @ isometry,
    )


def build_n4_compact_cd8() -> tuple[CompactRepresentation, Mapping[str, np.ndarray], dict[tuple[int, str], CompactBlock]]:
    """Build every N=4 q00 L=0 C x D8 row; weighted ranks reconstruct 26."""

    representation, components = n4_representation()
    blocks = {
        (c_eigenvalue, row.label): compact_block(representation, components, c_eigenvalue, row)
        for c_eigenvalue in (1, -1)
        for row in D8_ROWS
    }
    return representation, components, blocks


def block_eigenvalues(block: CompactBlock) -> dict[str, np.ndarray]:
    """True eigenvalues of the two separately compressed exact-L components."""

    return {"Hden": np.linalg.eigvalsh(block.hden), "Hpair": np.linalg.eigvalsh(block.hpair)}
