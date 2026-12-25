#!/usr/bin/env python3
"""Verify the recorded pinned/channel-owned SO(5) matvec comparisons."""

from hashlib import sha256
from math import sqrt
from pathlib import Path
import tomllib


RESULTS = Path(__file__).resolve().parents[1] / "results"
PINNED_SOURCE_SHA = "2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a"
CHANNEL_SOURCE_SHA = "3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16"


def norm(values):
    return sqrt(sum(x * x for x in values))


def check_pair(n, threads):
    prefix = f"so5_n{n}_s0_s0_l0_channel_"
    baseline = tomllib.loads((RESULTS / f"{prefix}base_t{threads}.toml").read_text())
    candidate = tomllib.loads((RESULTS / f"{prefix}new_t{threads}.toml").read_text())
    basis_sha = sha256((RESULTS / f"so5_n{n}_basis_provenance.bin").read_bytes()).hexdigest()

    assert baseline["status"] == candidate["status"] == "complete"
    assert baseline["threads"] == candidate["threads"] == threads
    assert baseline["dimension"] == candidate["dimension"]
    assert baseline["segment_basis_input_sha256"] == candidate["segment_basis_input_sha256"] == basis_sha
    assert baseline["comp_operator_method_source_sha256"] == PINNED_SOURCE_SHA
    assert candidate["comp_operator_method_source_sha256"] == CHANNEL_SOURCE_SHA
    for key in ("composite_idsec", "composite_ptr_st", "connectivity_colptr",
                "connectivity_rowid", "connectivity_idel"):
        assert baseline[key] == candidate[key], key

    for output_pinned, output_candidate in zip(
        baseline["matvec_probe_outputs"], candidate["matvec_probe_outputs"], strict=True
    ):
        differences = [x - y for x, y in zip(output_candidate, output_pinned, strict=True)]
        assert norm(differences) / max(norm(output_pinned), 1e-300) < 1e-10
        assert max(map(abs, differences)) < 1e-10
    assert max(map(abs, (x - y for x, y in zip(
        candidate["energies"], baseline["energies"], strict=True
    )))) < 1e-8
    assert max(baseline["relative_residuals"] + candidate["relative_residuals"]) < 1e-8
    assert candidate["zero_thread_clamp_relative_error"] < 1e-10

    print(
        f"N={n} threads={threads}: physics/provenance OK; "
        f"matvec ms {baseline['matvec_seconds_each'] * 1e3:.3f} -> "
        f"{candidate['matvec_seconds_each'] * 1e3:.3f}; "
        f"allocated KiB {baseline['matvec_allocated_bytes_each'] / 1024:.1f} -> "
        f"{candidate['matvec_allocated_bytes_each'] / 1024:.1f}"
    )


for size in (6, 7):
    for thread_count in (1, 4):
        check_pair(size, thread_count)
