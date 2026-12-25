#!/usr/bin/env python3
"""Exact, non-materializing sector census for the four-flavour SO(5) DQCP model.

The implementation mirrors the QNDiag/QNOffd definitions used by FuzzifiED but
never constructs Confs, Basis, OpMat, or an eigensolver.  Two independently
coded trace paths are evaluated:

* ``generating_function`` uses forward sparse-polynomial coefficient updates;
* ``character_burnside`` uses recursive coefficient extraction and an
  independent analytic particle-hole phase expansion.

Both paths character-project the commuting discrete symmetries.  A run fails
closed if any group trace, sector dimension, or registered N=6..10 reference
dimension disagrees.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import math
import os
import platform
import socket
import subprocess
import sys
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
from typing import Iterable, Sequence


MODEL_ID = "so5_dqcp_sp4_half_filled"
SCHEMA = "dqcp-exact-sector-census/v1"
GENERATOR_NAMES = ("particle_hole", "cartan_x1", "cartan_x2", "exchange_x", "rotation_y")
ZERO_MIDDLES = ((1, 1, 1), (1, 1, -1), (1, -1, 0), (-1, -1, 1), (-1, -1, -1))
TARGET_VECTOR_COUNTS = (50, 72, 96, 160)
ELEMENT_WIDTHS = (8, 16)
INT_BIT_COUNT = getattr(int, "bit_count", None)


@dataclass(frozen=True)
class Transform:
    """Many-body symmetry convention induced by a monomial QNOffd map."""

    perm: tuple[int, ...]
    ph: bool
    fac: tuple[int, ...]
    vacuum_phase: int = 1

    def __post_init__(self) -> None:
        size = len(self.perm)
        if sorted(self.perm) != list(range(size)):
            raise ValueError("perm is not a permutation")
        if len(self.fac) != size or any(value not in (-1, 1) for value in self.fac):
            raise ValueError("only exact real +/-1 QNOffd phases are supported")
        if self.vacuum_phase not in (-1, 1):
            raise ValueError("vacuum phase must be +/-1")


def parity(value: int) -> int:
    return (INT_BIT_COUNT(value) if INT_BIT_COUNT is not None else bin(value).count("1")) & 1


def sign_from_parity(value: int) -> int:
    return -1 if value & 1 else 1


def permutation_parity(perm: Sequence[int]) -> int:
    return sum(perm[i] > perm[j] for i in range(len(perm)) for j in range(i + 1, len(perm))) & 1


def relative_full_state_phase(transform: Transform) -> int:
    exponent = permutation_parity(transform.perm)
    exponent ^= sum(value == -1 for value in transform.fac) & 1
    if transform.ph:
        size = len(transform.perm)
        exponent ^= (size * (size - 1) // 2) & 1
    return sign_from_parity(exponent)


def compose(after: Transform, before: Transform) -> Transform:
    """Return ``after * before`` using FuzzifiED's QNOffd composition rule."""

    if len(after.perm) != len(before.perm):
        raise ValueError("transform sizes differ")
    perm = tuple(after.perm[before.perm[i]] for i in range(len(after.perm)))
    # All phases in this model are real.  The conjugation required when
    # before.ph is true therefore leaves the exact integer phase unchanged.
    fac = tuple(before.fac[i] * after.fac[before.perm[i]] for i in range(len(after.perm)))
    vacuum_phase = after.vacuum_phase * before.vacuum_phase
    if before.ph:
        vacuum_phase *= relative_full_state_phase(after)
    return Transform(perm, after.ph ^ before.ph, fac, vacuum_phase)


def identity_transform(size: int) -> Transform:
    return Transform(tuple(range(size)), False, (1,) * size, 1)


def dqcp_generators(nm: int) -> tuple[Transform, ...]:
    if nm < 1:
        raise ValueError("nm must be positive")
    size = 4 * nm

    def orbital_flavour_perm(flavour_perm: Sequence[int]) -> tuple[int, ...]:
        return tuple(4 * m + flavour_perm[f] for m in range(nm) for f in range(4))

    particle_hole = Transform(
        orbital_flavour_perm((2, 3, 0, 1)),
        True,
        tuple((-1, -1, 1, 1)[f] for _m in range(nm) for f in range(4)),
    )
    cartan_x1 = Transform(
        orbital_flavour_perm((2, 1, 0, 3)),
        False,
        tuple((-1, 1, 1, 1)[f] for _m in range(nm) for f in range(4)),
    )
    cartan_x2 = Transform(
        orbital_flavour_perm((0, 3, 2, 1)),
        False,
        tuple((1, -1, 1, 1)[f] for _m in range(nm) for f in range(4)),
    )
    exchange_x = Transform(orbital_flavour_perm((1, 0, 3, 2)), False, (1,) * size)
    rotation_y = Transform(
        tuple(4 * (nm - 1 - m) + f for m in range(nm) for f in range(4)),
        False,
        tuple(sign_from_parity(m) for m in range(nm) for _f in range(4)),
    )
    return particle_hole, cartan_x1, cartan_x2, exchange_x, rotation_y


def group_transform(generators: Sequence[Transform], mask: int) -> Transform:
    result = identity_transform(len(generators[0].perm))
    for index, generator in enumerate(generators):
        if mask & (1 << index):
            result = compose(generator, result)
    return result


def mode_weights(nm: int) -> tuple[tuple[int, int, int, int], ...]:
    result = []
    for m in range(nm):
        lz2 = 2 * m - (nm - 1)
        for flavour in range(4):
            q1 = 1 if flavour == 0 else -1 if flavour == 2 else 0
            q2 = 1 if flavour == 1 else -1 if flavour == 3 else 0
            result.append((1, lz2, q1, q2))
    return tuple(result)


def add_weight(left: Sequence[int], right: Sequence[int]) -> tuple[int, int, int, int]:
    return tuple(left[i] + right[i] for i in range(4))  # type: ignore[return-value]


def sub_weight(left: Sequence[int], right: Sequence[int]) -> tuple[int, int, int, int]:
    return tuple(left[i] - right[i] for i in range(4))  # type: ignore[return-value]


def permutation_cycles(perm: Sequence[int]) -> tuple[tuple[int, ...], ...]:
    seen: set[int] = set()
    result = []
    for start in range(len(perm)):
        if start in seen:
            continue
        cycle = []
        current = start
        while current not in seen:
            seen.add(current)
            cycle.append(current)
            current = perm[current]
        if current != start:
            raise ValueError("malformed permutation cycle")
        result.append(tuple(cycle))
    return tuple(result)


def occupied_cycle_choices(transform: Transform, weights: Sequence[Sequence[int]]) -> tuple[tuple[tuple[int, int, int, int], int], ...]:
    choices = []
    for cycle in permutation_cycles(transform.perm):
        weight = tuple(sum(weights[mode][axis] for mode in cycle) for axis in range(4))
        exponent = (len(cycle) - 1) & 1
        exponent ^= sum(transform.fac[mode] == -1 for mode in cycle) & 1
        choices.append((weight, sign_from_parity(exponent)))
    return tuple(choices)


def reachable_bounds(choices: Sequence[tuple[Sequence[int], int]]) -> tuple[list[tuple[int, ...]], list[tuple[int, ...]]]:
    count = len(choices)
    minima: list[tuple[int, ...]] = [(0, 0, 0, 0)] * (count + 1)
    maxima: list[tuple[int, ...]] = [(0, 0, 0, 0)] * (count + 1)
    for index in range(count - 1, -1, -1):
        weight = choices[index][0]
        minima[index] = tuple(minima[index + 1][axis] + min(0, weight[axis]) for axis in range(4))
        maxima[index] = tuple(maxima[index + 1][axis] + max(0, weight[axis]) for axis in range(4))
    return minima, maxima


def can_reach(remaining: Sequence[int], low: Sequence[int], high: Sequence[int]) -> bool:
    return all(low[axis] <= remaining[axis] <= high[axis] for axis in range(4))


def number_trace_forward(transform: Transform, weights: Sequence[Sequence[int]], target: Sequence[int]) -> int:
    choices = occupied_cycle_choices(transform, weights)
    minima, maxima = reachable_bounds(choices)
    coefficients: dict[tuple[int, int, int, int], int] = {(0, 0, 0, 0): 1}
    for index, (weight, amplitude) in enumerate(choices):
        updated: dict[tuple[int, int, int, int], int] = {}
        for state, coefficient in coefficients.items():
            for next_state, factor in ((state, 1), (add_weight(state, weight), amplitude)):
                remaining = sub_weight(target, next_state)
                if can_reach(remaining, minima[index + 1], maxima[index + 1]):
                    updated[next_state] = updated.get(next_state, 0) + factor * coefficient
        coefficients = updated
    return transform.vacuum_phase * coefficients.get(tuple(target), 0)


def number_trace_recursive(transform: Transform, weights: Sequence[Sequence[int]], target: Sequence[int]) -> int:
    choices = tuple(reversed(occupied_cycle_choices(transform, weights)))
    minima, maxima = reachable_bounds(choices)

    @lru_cache(maxsize=None)
    def coefficient(index: int, remaining: tuple[int, int, int, int]) -> int:
        if not can_reach(remaining, minima[index], maxima[index]):
            return 0
        if index == len(choices):
            return int(remaining == (0, 0, 0, 0))
        weight, amplitude = choices[index]
        return coefficient(index + 1, remaining) + amplitude * coefficient(index + 1, sub_weight(remaining, weight))

    return transform.vacuum_phase * coefficient(0, tuple(target))


def transform_config_phase(transform: Transform, occupied_bits: int) -> tuple[int, int]:
    occupied = [index for index in range(len(transform.perm)) if occupied_bits & (1 << index)]
    images = [transform.perm[index] for index in occupied]
    inversion = sum(images[i] > images[j] for i in range(len(images)) for j in range(i + 1, len(images))) & 1
    exponent = inversion
    if transform.ph:
        exponent ^= sum(images) & 1
    exponent ^= sum(transform.fac[index] == -1 for index in occupied) & 1
    image_bits = sum(1 << image for image in images)
    if transform.ph:
        image_bits ^= (1 << len(transform.perm)) - 1
    return image_bits, transform.vacuum_phase * sign_from_parity(exponent)


def particle_hole_patterns(transform: Transform, weights: Sequence[Sequence[int]]) -> tuple[int, tuple[tuple[int, int, int, int], ...], tuple[int, ...]] | None:
    base_bits = 0
    deltas = []
    variable_for_mode = [-1] * len(transform.perm)
    for variable, cycle in enumerate(permutation_cycles(transform.perm)):
        if len(cycle) & 1:
            return None
        pattern_zero = cycle[1::2]
        pattern_one = cycle[0::2]
        zero_weight = tuple(sum(weights[mode][axis] for mode in pattern_zero) for axis in range(4))
        one_weight = tuple(sum(weights[mode][axis] for mode in pattern_one) for axis in range(4))
        deltas.append(sub_weight(one_weight, zero_weight))
        for mode in pattern_zero:
            base_bits |= 1 << mode
        for mode in cycle:
            variable_for_mode[mode] = variable
    return base_bits, tuple(deltas), tuple(variable_for_mode)


def phase_polynomial_sampled(transform: Transform, base_bits: int, cycle_masks: Sequence[int]) -> tuple[int, int, tuple[int, ...]]:
    def phase_at(mask: int) -> int:
        bits = base_bits
        for variable, cycle_mask in enumerate(cycle_masks):
            if mask & (1 << variable):
                bits ^= cycle_mask
        image, amplitude = transform_config_phase(transform, bits)
        if image != bits:
            raise AssertionError("particle-hole alternating configuration was not fixed")
        return int(amplitude == -1)

    count = len(cycle_masks)
    constant = phase_at(0)
    linear = 0
    unit_values = []
    for i in range(count):
        value = phase_at(1 << i) ^ constant
        unit_values.append(value)
        linear |= value << i
    neighbours = [0] * count
    for i in range(count):
        for j in range(i + 1, count):
            value = phase_at((1 << i) | (1 << j)) ^ constant ^ unit_values[i] ^ unit_values[j]
            if value:
                neighbours[i] |= 1 << j
                neighbours[j] |= 1 << i
    return constant, linear, tuple(neighbours)


def phase_polynomial_analytic(transform: Transform, base_bits: int, variable_for_mode: Sequence[int]) -> tuple[int, int, tuple[int, ...]]:
    count = max(variable_for_mode, default=-1) + 1
    constant = int(transform.vacuum_phase == -1)
    linear = [0] * count
    quadratic = [[0] * count for _ in range(count)]

    def add_linear_occupation(mode: int) -> None:
        nonlocal constant
        base = (base_bits >> mode) & 1
        variable = variable_for_mode[mode]
        constant ^= base
        linear[variable] ^= 1

    for mode in range(len(transform.perm)):
        if transform.fac[mode] == -1:
            add_linear_occupation(mode)
        if transform.perm[mode] & 1:
            add_linear_occupation(mode)

    # Inversion parity of the occupied-image sequence.
    for left in range(len(transform.perm)):
        for right in range(left + 1, len(transform.perm)):
            if transform.perm[left] <= transform.perm[right]:
                continue
            c_left = (base_bits >> left) & 1
            c_right = (base_bits >> right) & 1
            v_left = variable_for_mode[left]
            v_right = variable_for_mode[right]
            constant ^= c_left & c_right
            if v_left == v_right:
                linear[v_left] ^= c_left ^ c_right ^ 1
            else:
                linear[v_left] ^= c_right
                linear[v_right] ^= c_left
                lo, hi = sorted((v_left, v_right))
                quadratic[lo][hi] ^= 1

    linear_mask = sum((value & 1) << index for index, value in enumerate(linear))
    neighbours = [0] * count
    for i in range(count):
        for j in range(i + 1, count):
            if quadratic[i][j]:
                neighbours[i] |= 1 << j
                neighbours[j] |= 1 << i
    return constant, linear_mask, tuple(neighbours)


def polynomial_parity(constant: int, linear: int, neighbours: Sequence[int], assignment: int) -> int:
    value = constant ^ parity(linear & assignment)
    remaining = assignment
    while remaining:
        bit = remaining & -remaining
        index = bit.bit_length() - 1
        value ^= parity(neighbours[index] & assignment & ~((1 << (index + 1)) - 1))
        remaining ^= bit
    return value


def gray_quadratic_sum(base_weight: Sequence[int], deltas: Sequence[Sequence[int]], target: Sequence[int], polynomial: tuple[int, int, Sequence[int]]) -> int:
    constant, linear, neighbours = polynomial
    current_assignment = 0
    current_weight = list(base_weight)
    current_phase = constant
    total = sign_from_parity(current_phase) if tuple(current_weight) == tuple(target) else 0
    for integer in range(1, 1 << len(deltas)):
        new_assignment = integer ^ (integer >> 1)
        changed = current_assignment ^ new_assignment
        index = changed.bit_length() - 1
        derivative = ((linear >> index) & 1) ^ parity(neighbours[index] & current_assignment)
        current_phase ^= derivative
        direction = 1 if new_assignment & changed else -1
        for axis in range(4):
            current_weight[axis] += direction * deltas[index][axis]
        current_assignment = new_assignment
        if tuple(current_weight) == tuple(target):
            total += sign_from_parity(current_phase)
    return total


def enumerate_half(linear: int, neighbours: Sequence[int], start: int, stop: int) -> list[tuple[int, int]]:
    result = []
    width = stop - start
    for local in range(1 << width):
        assignment = local << start
        phase_value = parity(linear & assignment)
        for i in range(start, stop):
            if assignment & (1 << i):
                phase_value ^= parity(neighbours[i] & assignment & ~((1 << (i + 1)) - 1))
        result.append((assignment, phase_value))
    return result


def mitm_quadratic_sum(base_weight: Sequence[int], deltas: Sequence[Sequence[int]], target: Sequence[int], polynomial: tuple[int, int, Sequence[int]]) -> int:
    constant, linear, neighbours = polynomial
    count = len(deltas)
    split = count // 2
    left_items = enumerate_half(linear, neighbours, 0, split)
    right_items = enumerate_half(linear, neighbours, split, count)
    right_by_weight: dict[tuple[int, int, int, int], list[tuple[int, int]]] = {}
    for assignment, phase_value in right_items:
        weight = tuple(sum(deltas[i][axis] for i in range(split, count) if assignment & (1 << i)) for axis in range(4))
        right_by_weight.setdefault(weight, []).append((assignment, phase_value))
    total = 0
    right_mask = ((1 << count) - 1) ^ ((1 << split) - 1)
    for assignment, phase_value in left_items:
        left_weight = tuple(sum(deltas[i][axis] for i in range(split) if assignment & (1 << i)) for axis in range(4))
        needed = tuple(target[axis] - base_weight[axis] - left_weight[axis] for axis in range(4))
        cross_mask = 0
        for i in range(split):
            if assignment & (1 << i):
                cross_mask ^= neighbours[i] & right_mask
        for right_assignment, right_phase in right_by_weight.get(needed, ()): 
            total += sign_from_parity(constant ^ phase_value ^ right_phase ^ parity(cross_mask & right_assignment))
    return total


def particle_hole_trace(transform: Transform, weights: Sequence[Sequence[int]], target: Sequence[int], method: str) -> int:
    patterns = particle_hole_patterns(transform, weights)
    if patterns is None:
        return 0
    base_bits, deltas, variable_for_mode = patterns
    cycles = permutation_cycles(transform.perm)
    cycle_masks = tuple(sum(1 << mode for mode in cycle) for cycle in cycles)
    base_weight = tuple(sum(weights[mode][axis] for mode in range(len(weights)) if base_bits & (1 << mode)) for axis in range(4))
    if method == "generating_function":
        polynomial = phase_polynomial_sampled(transform, base_bits, cycle_masks)
        return gray_quadratic_sum(base_weight, deltas, target, polynomial)
    if method == "character_burnside":
        polynomial = phase_polynomial_analytic(transform, base_bits, variable_for_mode)
        return mitm_quadratic_sum(base_weight, deltas, target, polynomial)
    raise ValueError(f"unknown method: {method}")


def trace_for_mask(nm: int, mask: int, method: str) -> int:
    generators = dqcp_generators(nm)
    transform = group_transform(generators, mask)
    weights = mode_weights(nm)
    target = (2 * nm, 0, 0, 0)
    if transform.ph:
        return particle_hole_trace(transform, weights, target, method)
    if method == "generating_function":
        return number_trace_forward(transform, weights, target)
    if method == "character_burnside":
        return number_trace_recursive(transform, weights, target)
    raise ValueError(f"unknown method: {method}")


def trace_task(task: tuple[int, int, str]) -> tuple[str, int, int]:
    """Pickle-safe unit of parallel work: one method and one group element."""

    nm, mask, method = task
    return method, mask, trace_for_mask(nm, mask, method)


def canonical_sectors() -> list[dict[str, int]]:
    result = []
    index = 1
    for particle_hole in (1, -1):
        for cartan_x1, cartan_x2, exchange_x in ZERO_MIDDLES:
            for rotation_y in (1, -1):
                result.append({
                    "sector_index": index,
                    "particle_hole": particle_hole,
                    "cartan_x1": cartan_x1,
                    "cartan_x2": cartan_x2,
                    "exchange_x": exchange_x,
                    "rotation_y": rotation_y,
                })
                index += 1
    return result


def projected_dimension(row: dict[str, int], traces: Sequence[int]) -> int:
    labels = tuple(row[name] for name in GENERATOR_NAMES)
    active = tuple(index for index, value in enumerate(labels) if value != 0)
    numerator = 0
    for local_mask in range(1 << len(active)):
        group_mask = 0
        character = 1
        for bit, generator_index in enumerate(active):
            if local_mask & (1 << bit):
                group_mask |= 1 << generator_index
                character *= labels[generator_index]
        numerator += character * traces[group_mask]
    denominator = 1 << len(active)
    if numerator % denominator:
        raise AssertionError(f"non-integral projected dimension for sector {row['sector_index']}")
    dimension = numerator // denominator
    if dimension < 0:
        raise AssertionError(f"negative projected dimension for sector {row['sector_index']}")
    return dimension


def load_reference(path: Path) -> dict[str, object]:
    with path.open(encoding="utf-8") as handle:
        payload = json.load(handle)
    if payload.get("schema_version") != "dqcp-exact-sector-reference/v1" or payload.get("model_id") != MODEL_ID:
        raise ValueError("reference identity mismatch")
    return payload


def compute_census(
    nm: int,
    reference: dict[str, object] | None = None,
    workers: int = 1,
) -> dict[str, object]:
    if workers < 1 or workers > 32:
        raise ValueError("workers must be in 1..32")
    started = time.perf_counter()
    trace_rows = []
    methods = ("generating_function", "character_burnside")
    traces_by_method: dict[str, list[int]] = {method: [0] * 32 for method in methods}
    tasks = [(nm, mask, method) for method in methods for mask in range(32)]
    if workers == 1:
        completed = map(trace_task, tasks)
        for method, mask, value in completed:
            traces_by_method[method][mask] = value
    else:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as executor:
            for method, mask, value in executor.map(trace_task, tasks, chunksize=1):
                traces_by_method[method][mask] = value
    for mask in range(32):
        first = traces_by_method["generating_function"][mask]
        second = traces_by_method["character_burnside"][mask]
        if first != second:
            raise AssertionError(f"counter disagreement at group mask {mask:02d}: {first} != {second}")
        trace_rows.append({
            "schema_version": SCHEMA,
            "model_id": MODEL_ID,
            "nm": nm,
            "group_mask": mask,
            "group_element": ";".join(GENERATOR_NAMES[index] for index in range(5) if mask & (1 << index)) or "identity",
            "generating_function_trace": first,
            "character_burnside_trace": second,
            "agreement": True,
        })

    sector_rows = []
    expected_dimensions = None
    expected_diagonal = None
    if reference is not None and str(nm) in reference["sizes"]:
        size_reference = reference["sizes"][str(nm)]
        expected_dimensions = size_reference.get("sector_dimensions")
        expected_diagonal = size_reference.get("diagonal_configuration_count")
    for row in canonical_sectors():
        first = projected_dimension(row, traces_by_method["generating_function"])
        second = projected_dimension(row, traces_by_method["character_burnside"])
        expected = None if expected_dimensions is None else int(expected_dimensions[row["sector_index"] - 1])
        if first != second:
            raise AssertionError(f"sector {row['sector_index']} counter disagreement")
        if expected is not None and first != expected:
            raise AssertionError(f"sector {row['sector_index']} reference mismatch: {first} != {expected}")
        sector_rows.append({
            "schema_version": SCHEMA,
            "model_id": MODEL_ID,
            "nm": nm,
            **row,
            "active_generator_count": 4 if row["exchange_x"] == 0 else 5,
            "generating_function_dimension": first,
            "character_burnside_dimension": second,
            "reference_dimension": "" if expected is None else expected,
            "agreement": True,
        })

    diagonal_count = traces_by_method["generating_function"][0]
    if expected_diagonal is not None and diagonal_count != int(expected_diagonal):
        raise AssertionError(f"diagonal configuration reference mismatch: {diagonal_count} != {expected_diagonal}")
    pair_rows = []
    for pair_index in range(10):
        plus = sector_rows[2 * pair_index]
        minus = sector_rows[2 * pair_index + 1]
        pair_dimension = plus["generating_function_dimension"] + minus["generating_function_dimension"]
        pair_rows.append({
            "schema_version": SCHEMA,
            "model_id": MODEL_ID,
            "nm": nm,
            "pair_index": pair_index + 1,
            "shard_id": f"n{nm}_pair_{2 * pair_index + 1:02d}_{2 * pair_index + 2:02d}",
            "sector_index_plus": plus["sector_index"],
            "sector_index_minus": minus["sector_index"],
            "plus_basis_dimension": plus["generating_function_dimension"],
            "minus_basis_dimension": minus["generating_function_dimension"],
            "pair_basis_dimension_sum": pair_dimension,
            "szz": 16 if plus["exchange_x"] == 0 else 32,
        })

    vector_rows = []
    for pair in pair_rows:
        for state_count in TARGET_VECTOR_COUNTS:
            for element_width in ELEMENT_WIDTHS:
                byte_count = pair["pair_basis_dimension_sum"] * state_count * element_width
                vector_rows.append({
                    "schema_version": SCHEMA,
                    "model_id": MODEL_ID,
                    "nm": nm,
                    "shard_id": pair["shard_id"],
                    "pair_basis_dimension_sum": pair["pair_basis_dimension_sum"],
                    "state_count": state_count,
                    "element_width_bytes": element_width,
                    "vector_bytes": byte_count,
                    "vector_gib": f"{byte_count / 2**30:.9f}",
                })

    lookup_bytes = 8 * ((1 << (2 * nm)) + 1 + (1 << (2 * nm)))
    operator_rows = []
    for pair in pair_rows:
        floor_bytes = 56 * diagonal_count + lookup_bytes + 8 * (pair["szz"] + 1) * pair["pair_basis_dimension_sum"]
        operator_rows.append({
            "schema_version": SCHEMA,
            "model_id": MODEL_ID,
            "nm": nm,
            "shard_id": pair["shard_id"],
            "diagonal_configuration_count": diagonal_count,
            "pair_basis_dimension_sum": pair["pair_basis_dimension_sum"],
            "szz": pair["szz"],
            "confs_basis_floor_bytes": floor_bytes,
            "confs_basis_floor_gib": f"{floor_bytes / 2**30:.9f}",
            "estimate_scope": "Confs+two-Basis structural floor; excludes OpMat,eigensolver,vectors,temporaries",
        })

    largest = max(pair["pair_basis_dimension_sum"] for pair in pair_rows)
    summary = {
        "schema_version": SCHEMA,
        "model_id": MODEL_ID,
        "nm": nm,
        "nf": 4,
        "ne": 2 * nm,
        "fixed_particle_hilbert_dimension": math.comb(4 * nm, 2 * nm),
        "diagonal_configuration_count": diagonal_count,
        "sector_count": len(sector_rows),
        "pair_count": len(pair_rows),
        "ten_pair_dimension_sum": sum(pair["pair_basis_dimension_sum"] for pair in pair_rows),
        "smallest_pair_dimension": min(pair["pair_basis_dimension_sum"] for pair in pair_rows),
        "largest_pair_dimension": largest,
        "largest_pair_review_threshold": 540_200_000,
        "architecture_stop_threshold": 665_000_000,
        "review_required": largest > 540_200_000,
        "architecture_stop": largest > 665_000_000,
        "all_group_traces_agree": True,
        "all_sector_dimensions_agree": True,
        "registered_sector_reference_checked": expected_dimensions is not None,
        "registered_diagonal_reference_checked": expected_diagonal is not None,
        "workers": workers,
        "elapsed_seconds": time.perf_counter() - started,
    }
    return {
        "summary": summary,
        "group_traces": trace_rows,
        "sector_dimensions": sector_rows,
        "pair_dimensions": pair_rows,
        "vector_bytes": vector_rows,
        "structural_estimates": operator_rows,
    }


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows or path.exists():
        raise ValueError(f"refuse empty/overwriting CSV: {path}")
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def git_revision(script_path: Path) -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=script_path.parent,
            check=True, capture_output=True, text=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unavailable"


def publish(result: dict[str, object], outdir: Path, sources: Iterable[Path], argv: Sequence[str]) -> None:
    if outdir.exists():
        raise ValueError(f"refuse existing output directory: {outdir}")
    outdir.mkdir(parents=True)
    script_path = Path(__file__).resolve()
    provenance = {
        "schema_version": SCHEMA,
        "model_id": MODEL_ID,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "hostname": socket.gethostname(),
        "platform": platform.platform(),
        "python": sys.version,
        "argv": list(argv),
        "cwd": str(Path.cwd().resolve()),
        "git_revision": os.environ.get("DQCP_GIT_REVISION") or git_revision(script_path),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
        "slurm_cpus_per_task": os.environ.get("SLURM_CPUS_PER_TASK", ""),
        "source_hashes": {str(path.resolve()): sha256(path.resolve()) for path in sources},
    }
    json_paths = {
        "summary.json": result["summary"],
        "provenance.json": provenance,
    }
    for name, payload in json_paths.items():
        with (outdir / name).open("x", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")
    for name in ("group_traces", "sector_dimensions", "pair_dimensions", "vector_bytes", "structural_estimates"):
        write_csv(outdir / f"{name}.csv", result[name])
    artifacts = []
    for path in sorted(outdir.iterdir()):
        if path.name in {"artifact_manifest.json", "SUCCESS"}:
            continue
        artifacts.append({"name": path.name, "bytes": path.stat().st_size, "sha256": sha256(path)})
    manifest = {"schema_version": SCHEMA, "model_id": MODEL_ID, "artifacts": artifacts}
    manifest_path = outdir / "artifact_manifest.json"
    with manifest_path.open("x", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
    (outdir / "SUCCESS").write_text(f"PASS {sha256(manifest_path)}\n", encoding="ascii")


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nm", type=int, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--source", type=Path, action="append", default=[])
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    if args.nm < 4 or args.nm > 11:
        raise ValueError("validated census range is N=4..11")
    reference_path = args.reference.resolve()
    reference = load_reference(reference_path)
    result = compute_census(args.nm, reference, workers=args.workers)
    sources = [Path(__file__).resolve(), reference_path, *(path.resolve() for path in args.source)]
    if len(set(sources)) != len(sources) or any(not path.is_file() for path in sources):
        raise ValueError("source list is missing a file or contains duplicates")
    publish(result, args.outdir.resolve(), sources, sys.argv if argv is None else argv)
    print(json.dumps(result["summary"], sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
