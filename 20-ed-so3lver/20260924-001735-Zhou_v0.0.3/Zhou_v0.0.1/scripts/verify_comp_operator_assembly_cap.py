#!/usr/bin/env python3
"""Compare isolated N6 SO(5) assembly-cap receipts against pinned source."""

from hashlib import sha256
from math import sqrt
from pathlib import Path
import sys
import tomllib


PINNED_SHA = "2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a"
BOUNDED_SHA = "b96da019431b1404904d88567ea4a455f49e676227da8e4feac066725f77959d"
COMBINED_SHA = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"


def load(path: Path) -> dict:
    return tomllib.loads(path.read_text(encoding="utf-8"))


def relative(a: list[float], b: list[float]) -> float:
    numerator = sqrt(sum((x - y) ** 2 for x, y in zip(a, b, strict=True)))
    denominator = max(sqrt(sum(x * x for x in a)), 1e-300)
    return numerator / denominator


def compare_operator(baseline: dict, candidate: dict, label: str) -> None:
    for key in ("colptr", "rowid", "idel", "mat9j_shapes", "mat9j_values", "wklist"):
        assert candidate[key] == baseline[key], f"{label}: {key} differs"
    assert relative(baseline["matvec"], candidate["matvec"]) <= 1e-10, label
    assert max(abs(x - y) for x, y in zip(
        baseline["matvec"], candidate["matvec"], strict=True)) <= 1e-10, label
    assert max(abs(x - y) for x, y in zip(
        baseline["energies"], candidate["energies"], strict=True)) <= 1e-8, label
    assert max(baseline["residuals"] + candidate["residuals"]) <= 1e-8, label


def verify_candidate(pinned: dict, bounded: dict, basis_path: Path, expected_sha: str) -> None:
    assert pinned["source_sha256"] == PINNED_SHA
    assert bounded["source_sha256"] == expected_sha
    assert pinned["basis_sha256"] == bounded["basis_sha256"] == sha256(basis_path.read_bytes()).hexdigest()
    assert pinned["probe_sha256"] == bounded["probe_sha256"]
    assert pinned["dimension"] == bounded["dimension"] == 123
    assert pinned["julia_threads"] == 16 and bounded["julia_threads"] == 64
    assert bounded["requested_workers"] == [1, 4, 16]
    assert bounded["channels"] == pinned["channels"]
    assert bounded["sector_channel_pairs"] == pinned["sector_channel_pairs"]
    baseline = pinned["builds"]["pinned"]["operator"]
    for workers in bounded["requested_workers"]:
        entry = bounded["builds"][str(workers)]
        assert entry["spawned_worker_counts"] == [[
            min(workers, bounded["channels"]),
            min(workers, bounded["sector_channel_pairs"]),
        ]]
        compare_operator(baseline, entry["operator"], f"num_th={workers}")
        print(f"num_th={workers}: assembly tasks {entry['spawned_worker_counts'][0]}, "
              f"allocated {entry['allocated_bytes'] / 2**20:.3f} MiB, "
              f"post-build live RSS {entry['rss_after_bytes'] / 2**20:.1f} MiB, "
              f"recorded HWM {entry['hwm_after_bytes'] / 2**20:.1f} MiB")
    compare_operator(baseline, bounded["clamped_operator"], "num_th=0")
    compare_operator(baseline, bounded["nonprebuilt_operator"], "nonprebuilt")
    compare_operator(baseline, bounded["nonprebuilt_one_operator"], "nonprebuilt num_th=1")
    compare_operator(baseline, bounded["nonprebuilt_zero_operator"], "nonprebuilt num_th=0")
    compare_operator(bounded["nonprebuilt_one_operator"],
                     bounded["nonprebuilt_zero_operator"], "nonprebuilt zero versus one")
    assert bounded["empty_output_norm"] == 0.0
    print(f"{bounded['variant']}: pinned comparison, zero clamp, overload forwarding and empty work OK")


def main(pinned_path: Path, bounded_path: Path, basis_path: Path, combined_path: Path | None) -> None:
    pinned = load(pinned_path)
    bounded = load(bounded_path)
    assert pinned["variant"] == "pinned" and bounded["variant"] == "bounded"
    verify_candidate(pinned, bounded, basis_path, BOUNDED_SHA)
    if combined_path is not None:
        combined = load(combined_path)
        assert combined["variant"] == "combined"
        verify_candidate(pinned, combined, basis_path, COMBINED_SHA)


def verify_edges(pinned_path: Path, combined_path: Path, basis_path: Path) -> None:
    pinned, combined = load(pinned_path), load(combined_path)
    assert pinned["variant"] == "pinned" and combined["variant"] == "combined"
    assert pinned["source_sha256"] == PINNED_SHA
    assert combined["source_sha256"] == COMBINED_SHA
    assert pinned["basis_sha256"] == combined["basis_sha256"] == sha256(basis_path.read_bytes()).hexdigest()
    assert pinned["input_dimension"] == combined["input_dimension"] == 123
    assert pinned["output_dimension"] == combined["output_dimension"] == 4
    assert combined["spawned_worker_counts"] == [1, 4]
    for key in ("colptr", "rowid", "idel", "mat9j_shapes", "mat9j_values"):
        assert pinned[key] == combined[key], f"rectangular ComplexF64 {key} differs"
    for key in ("output_real", "output_imag"):
        assert relative(pinned[key], combined[key]) <= 1e-10
        assert max(abs(x - y) for x, y in zip(pinned[key], combined[key], strict=True)) <= 1e-10
    print("rectangular ComplexF64 operator: exact metadata and output OK")


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5, 7):
        raise SystemExit("usage: verify_comp_operator_assembly_cap.py pinned.toml bounded.toml basis.bin [combined.toml [edge-pinned.toml edge-combined.toml]]")
    args = [Path(arg) for arg in sys.argv[1:]]
    main(args[0], args[1], args[2], args[3] if len(args) >= 4 else None)
    if len(args) == 6:
        verify_edges(args[4], args[5], args[2])
