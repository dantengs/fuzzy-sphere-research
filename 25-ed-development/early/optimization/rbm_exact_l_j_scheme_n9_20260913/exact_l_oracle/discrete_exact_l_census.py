#!/usr/bin/env python3
"""Discrete-resolved exact-L census for the four-flavour DQCP q00 sector.

This branch-local executable reuses only the exact signed-Fock trace primitives
from the registered ``dqcp_exact_census.py``.  It replaces the generator pair
(P,Ry) by the rotation-scalar involution C=P*Ry, resolves the D8 flavour
characters at fixed total L, and then reconstructs the current 20 m-scheme
sector dimensions.  It constructs no Hamiltonian and is not a backend.
"""

from __future__ import annotations

import argparse
import functools
import hashlib
import importlib.util
import json
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType
from typing import Mapping, Sequence

from exact_l_oracle import dqcp_q00_weight_dimensions, exact_l_multiplicities


SCHEMA = "dqcp-discrete-exact-l-census/v1"
MODEL_ID = "so5_dqcp_sp4_half_filled"
KNOWN_N9_SECTOR_DIMENSIONS = (
    942_277,
    936_968,
    935_708,
    931_254,
    1_843_841,
    1_849_466,
    914_561,
    912_498,
    908_133,
    906_899,
    935_708,
    931_254,
    942_277,
    936_968,
    1_843_841,
    1_849_466,
    908_133,
    906_899,
    914_561,
    912_498,
)


def default_census_source() -> Path:
    repository = Path(__file__).resolve().parents[3]
    return repository / (
        "optimization/science_first_repo_20260910/dqcp_reproduction/"
        "dqcp_analysis/dqcp_exact_census.py"
    )


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_trace_source(path: Path | None = None) -> tuple[ModuleType, Path]:
    source = (path or default_census_source()).resolve()
    if not source.is_file():
        raise FileNotFoundError(f"missing authoritative trace source: {source}")
    spec = importlib.util.spec_from_file_location("dqcp_exact_census_authoritative", source)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load trace source: {source}")
    module = importlib.util.module_from_spec(spec)
    # dataclasses resolves annotation module names through sys.modules.
    import sys

    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    if getattr(module, "MODEL_ID", None) != MODEL_ID:
        raise ValueError("authoritative trace source has the wrong model identity")
    return module, source


@dataclass(frozen=True)
class D8Row:
    label: str
    x1: int
    x2: int
    exchange: int
    irrep_dimension: int

    def character(self, mask: int) -> int:
        """D8 character for X1^a X2^b X^x (C is bit zero)."""

        a = (mask >> 1) & 1
        b = (mask >> 2) & 1
        x = (mask >> 3) & 1
        if self.irrep_dimension == 1:
            # One-dimensional D8 irreps require X1=X2=s.
            return (self.x1 ** a) * (self.x2 ** b) * (self.exchange ** x)
        # The current (X1,X2,X)=(+1,-1,0) block is one row of the unique
        # two-dimensional irrep.  Character projection yields its multiplicity.
        if x:
            return 0
        if a == 0 and b == 0:
            return 2
        if a == 1 and b == 1:
            return -2
        return 0


D8_ROWS = (
    D8Row("W+++", 1, 1, 1, 1),
    D8Row("W++-", 1, 1, -1, 1),
    D8Row("W+−0_row", 1, -1, 0, 2),
    D8Row("W--+", -1, -1, 1, 1),
    D8Row("W---", -1, -1, -1, 1),
)


def _group_transforms(source: ModuleType, nm: int):
    particle_hole, x1, x2, exchange, rotation_y = source.dqcp_generators(nm)
    c_transform = source.compose(particle_hole, rotation_y)
    generators = (c_transform, x1, x2, exchange)
    transforms = []
    for mask in range(16):
        transform = source.identity_transform(4 * nm)
        for bit, generator in enumerate(generators):
            if mask & (1 << bit):
                transform = source.compose(generator, transform)
        transforms.append(transform)
    if len({(row.perm, row.ph, row.fac, row.vacuum_phase) for row in transforms}) != 16:
        raise AssertionError("C x D8 generators do not produce 16 distinct transformations")
    return tuple(transforms)


def _trace(
    source: ModuleType,
    transform,
    weights,
    nm: int,
    two_M: int,
    method: str,
) -> int:
    target = (2 * nm, two_M, 0, 0)
    if transform.ph:
        return source.particle_hole_trace(transform, weights, target, method)
    if method == "generating_function":
        return source.number_trace_forward(transform, weights, target)
    if method == "character_burnside":
        return source.number_trace_recursive(transform, weights, target)
    raise ValueError(f"unknown trace method: {method}")


def _projected_dimension(
    traces_by_mask: Mapping[int, int], c_eigenvalue: int, row: D8Row
) -> int:
    numerator = 0
    for mask, trace in traces_by_mask.items():
        c_power = mask & 1
        character = (c_eigenvalue ** c_power) * row.character(mask)
        numerator += character * trace
    if numerator % 16:
        raise AssertionError(
            f"non-integral C x D8 projection for C={c_eigenvalue}, {row.label}"
        )
    dimension = numerator // 16
    if dimension < 0:
        raise AssertionError("negative discrete exact-L dimension")
    return dimension


@functools.lru_cache(maxsize=4)
def _build_cached(nm: int, source_name: str) -> dict[str, object]:
    source, source_path = load_trace_source(Path(source_name))
    charge_weights = dqcp_q00_weight_dimensions(nm)
    charge_multiplicities = exact_l_multiplicities(charge_weights)
    maximum_two_L = max(charge_multiplicities)
    weights = source.mode_weights(nm)
    transforms = _group_transforms(source, nm)
    methods = ("generating_function", "character_burnside")

    # M traces for every nonnegative q00 weight.  The final M=L+1 trace is
    # exactly zero beyond maximum_two_L and is inserted without a costly call.
    m_traces: dict[str, dict[int, dict[int, int]]] = {method: {} for method in methods}
    for method in methods:
        for two_M in range(0, maximum_two_L + 1, 2):
            m_traces[method][two_M] = {
                mask: _trace(source, transform, weights, nm, two_M, method)
                for mask, transform in enumerate(transforms)
            }

    if m_traces[methods[0]] != m_traces[methods[1]]:
        raise AssertionError("independent signed-Fock trace methods disagree")
    primary_traces = m_traces[methods[0]]
    for two_M, expected in charge_weights.items():
        if two_M >= 0 and primary_traces[two_M][0] != expected:
            raise AssertionError(f"identity trace mismatch at two_M={two_M}")

    exact_rows: list[dict[str, object]] = []
    exact_lookup: dict[tuple[int, int, str], int] = {}
    for two_L, charge_dimension in charge_multiplicities.items():
        current = primary_traces[two_L]
        following = primary_traces.get(two_L + 2, {mask: 0 for mask in range(16)})
        highest_weight_traces = {
            mask: current[mask] - following[mask] for mask in range(16)
        }
        reconstructed_charge_dimension = 0
        for c_eigenvalue in (1, -1):
            for row in D8_ROWS:
                dimension = _projected_dimension(highest_weight_traces, c_eigenvalue, row)
                exact_lookup[(two_L, c_eigenvalue, row.label)] = dimension
                reconstructed_charge_dimension += row.irrep_dimension * dimension
                exact_rows.append(
                    {
                        "two_L": two_L,
                        "L": two_L // 2,
                        "c_particle_hole_times_ry": c_eigenvalue,
                        "d8_row": row.label,
                        "d8_irrep_dimension": row.irrep_dimension,
                        "exact_L_dimension": dimension,
                    }
                )
        if reconstructed_charge_dimension != charge_dimension:
            raise AssertionError(
                f"C x D8 rows reconstruct {reconstructed_charge_dimension}, "
                f"expected q00 exact-L dimension {charge_dimension} at two_L={two_L}"
            )

    reference = KNOWN_N9_SECTOR_DIMENSIONS if nm == 9 else None
    current_rows: list[dict[str, object]] = []
    sector_index = 1
    for particle_hole in (1, -1):
        for row in D8_ROWS:
            for rotation_y in (1, -1):
                dimension = 0
                contributions = []
                for two_L in charge_multiplicities:
                    ell = two_L // 2
                    if (1 if ell % 2 == 0 else -1) != rotation_y:
                        continue
                    c_eigenvalue = particle_hole * rotation_y
                    contribution = exact_lookup[(two_L, c_eigenvalue, row.label)]
                    dimension += contribution
                    if contribution:
                        contributions.append({"L": ell, "dimension": contribution})
                expected = None if reference is None else reference[sector_index - 1]
                if expected is not None and dimension != expected:
                    raise AssertionError(
                        f"sector {sector_index} reconstruction mismatch: {dimension} != {expected}"
                    )
                current_rows.append(
                    {
                        "sector_index": sector_index,
                        "current_label": (
                            f"q00_P{'+' if particle_hole == 1 else '-'}_"
                            f"{row.label}_Ry{'+' if rotation_y == 1 else '-'}"
                        ),
                        "particle_hole": particle_hole,
                        "rotation_y": rotation_y,
                        "d8_row": row.label,
                        "d8_irrep_dimension": row.irrep_dimension,
                        "reconstructed_m_scheme_dimension": dimension,
                        "registered_reference_dimension": expected,
                        "agreement": expected is None or dimension == expected,
                        "exact_L_contributions": contributions,
                    }
                )
                sector_index += 1

    weighted_sector_sum = sum(
        int(row["d8_irrep_dimension"]) * int(row["reconstructed_m_scheme_dimension"])
        for row in current_rows
    )
    if weighted_sector_sum != charge_weights[0]:
        raise AssertionError("20-sector D8-weighted sum does not reconstruct q00 M=0")

    target_dimension = exact_lookup.get((0, 1, "W+++"))
    if nm == 9 and target_dimension != 14_238:
        raise AssertionError(f"N=9 q00 C+ W+++ L=0 mismatch: {target_dimension}")

    trace_payload = {
        str(two_M): [values[mask] for mask in range(16)]
        for two_M, values in primary_traces.items()
    }
    trace_digest = hashlib.sha256(
        json.dumps(trace_payload, sort_keys=True, separators=(",", ":")).encode("ascii")
    ).hexdigest()
    return {
        "schema_version": SCHEMA,
        "model_id": MODEL_ID,
        "nm": nm,
        "nf": 4,
        "ne": 2 * nm,
        "charge_sector": "q00: q1=q2=0",
        "rotation_scalar_involution": "C=P*Ry",
        "current_label_relation": "C_eigenvalue=P_eigenvalue*(-1)^L",
        "trace_source": str(source_path),
        "trace_source_sha256": _sha256(source_path),
        "trace_methods": list(methods),
        "all_group_traces_agree": True,
        "group_trace_count_per_method": len(primary_traces) * 16,
        "group_trace_sha256": trace_digest,
        "q00_M0_dimension": charge_weights[0],
        "discrete_weighted_M0_reconstruction": weighted_sector_sum,
        "target": {
            "label": "q00_P+_W+++_Ry+, L=0",
            "reduced_label": "q00_C+_W+++, L=0",
            "dimension": target_dimension,
            "registered_expected_dimension": 14_238 if nm == 9 else None,
            "agreement": nm != 9 or target_dimension == 14_238,
        },
        "current_m_scheme_sectors": current_rows,
        "all_registered_m_scheme_sectors_reconstructed": reference is not None,
        "exact_L_rows": exact_rows,
        "backend_ready": False,
        "capability": "validated discrete exact-L dimension census only",
    }


def build_discrete_census(
    nm: int, census_source: Path | None = None
) -> dict[str, object]:
    if nm < 2 or nm > 11:
        raise ValueError("validated census range is N=2..11")
    source = (census_source or default_census_source()).resolve()
    return _build_cached(nm, str(source))


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nm", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--census-source", type=Path)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    payload = build_discrete_census(args.nm, args.census_source)
    rendered = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8")
    print(
        json.dumps(
            {
                "nm": payload["nm"],
                "target": payload["target"],
                "q00_M0_dimension": payload["q00_M0_dimension"],
                "all_registered_m_scheme_sectors_reconstructed": payload[
                    "all_registered_m_scheme_sectors_reconstructed"
                ],
                "all_group_traces_agree": payload["all_group_traces_agree"],
                "backend_ready": payload["backend_ready"],
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
