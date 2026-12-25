#!/usr/bin/env python3
"""Check pinned versus in-place full eigensolve sector receipts."""

from hashlib import sha256
from pathlib import Path
import tomllib


RESULTS = Path(__file__).resolve().parents[1] / "results"
ARCHIVE_SHA = "f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8"
PINNED_SEG_SHA = "6668661874d7328770a88ab73280224cb39dd0056dc93b3640fd18145f2579f2"
INPLACE_SEG_SHA = "1abb559f13ea0227b602ac3aa8f7f36f1acc6e142a284fcb4bf29a36db92234d"


def load(n: int, variant: str) -> dict:
    return tomllib.loads((RESULTS / f"so5_segment_n{n}_{variant}.toml").read_text())


def check(n: int) -> None:
    pinned = load(n, "pinned")
    inplace = load(n, "inplace")
    for record in (pinned, inplace):
        assert record["status"] == "complete"
        assert record["N"] == n
        assert record["sector"] == [n if n % 2 == 0 else n - 1, 0, 0]
        assert record["c2_values"] == [0.0, 2.0, 6.0]
        assert record["upstream_archive_sha256"] == ARCHIVE_SHA
        assert record["blas_threads"] == 1 and record["julia_threads"] == 4
        assert record["dense_float64_payload_bytes"] == 8 * record["basis_dimension"] ** 2
        assert all(value <= 1e-7 for value in record["physics"].values())
        ne = n if n % 2 == 0 else n - 1
        description = (f"SO5DQCP;N={n};Ne={ne};2Lz=0;flavour=0;"
                       "C2=0,2,6;ratio=sqrt2;full-spectrum")
        assert record["model_description_sha256"] == sha256(description.encode()).hexdigest()
    for key in ("host", "julia_version", "model_description_sha256",
                "basis_dimension", "l2c2_nnz", "retained_ranks", "m1_basis_dimension",
                "l_labels", "multiplicities_by_l"):
        assert pinned[key] == inplace[key], key
    assert pinned["seg_space_method_source_sha256"] == PINNED_SEG_SHA
    assert inplace["seg_space_method_source_sha256"] == INPLACE_SEG_SHA
    assert inplace["reference_basis_sha256"] == pinned["basis_output_sha256"]
    assert inplace["max_projector_distance"] <= 1e-7
    assert inplace["max_eigenvalue_difference"] <= 1e-8
    assert len(pinned["spectrum_eigenvalues"]) == pinned["basis_dimension"]
    assert len(inplace["spectrum_eigenvalues"]) == inplace["basis_dimension"]
    assert max(abs(a - b) for a, b in zip(
        pinned["spectrum_eigenvalues"], inplace["spectrum_eigenvalues"], strict=True
    )) <= 1e-8
    baseline = pinned["stages"]["segment_basis"]
    candidate = inplace["stages"]["segment_basis"]
    print(f"N={n} d={pinned['basis_dimension']} nnz={pinned['l2c2_nnz']} ranks={pinned['retained_ranks']}")
    print(f"basis seconds {baseline['seconds']:.3f} -> {candidate['seconds']:.3f}; "
          f"allocated GiB {baseline['allocated_bytes']/2**30:.3f} -> "
          f"{candidate['allocated_bytes']/2**30:.3f}; "
          f"HWM after GiB {baseline['peak_after_bytes']/2**30:.3f} -> "
          f"{candidate['peak_after_bytes']/2**30:.3f}; "
          f"projector error {inplace['max_projector_distance']:.3g}")


def check_downstream() -> None:
    pinned = tomllib.loads((RESULTS / "so5_n6_segment_pinned.toml").read_text())
    inplace = tomllib.loads((RESULTS / "so5_n6_segment_inplace.toml").read_text())
    assert pinned["status"] == inplace["status"] == "complete"
    assert pinned["N"] == inplace["N"] == 6
    assert pinned["segment_spins"] == inplace["segment_spins"] == [0, 0]
    assert pinned["two_L"] == inplace["two_L"] == 0
    assert pinned["dimension"] == inplace["dimension"] == 123
    assert pinned["upstream_archive_sha256"] == inplace["upstream_archive_sha256"] == ARCHIVE_SHA
    assert "FuzzifiED_eigen_inplace.jl" in inplace["fuzzified_source"]
    assert "upstream/FuzzifiED.jl" in pinned["fuzzified_source"]
    for key in ("connectivity_colptr", "connectivity_rowid", "connectivity_idel"):
        assert pinned[key] == inplace[key], key
    assert max(abs(a - b) for a, b in zip(pinned["matvec_output"],
                                           inplace["matvec_output"], strict=True)) < 1e-10
    assert max(abs(a - b) for a, b in zip(pinned["energies"],
                                           inplace["energies"], strict=True)) < 1e-8
    assert max(pinned["relative_residuals"] + inplace["relative_residuals"]) < 1e-8
    print("N=6 downstream DQCP connectivity, matvec, energies and residuals OK")


if __name__ == "__main__":
    import sys
    for arg in sys.argv[1:] or ["10"]:
        check(int(arg))
    check_downstream()
