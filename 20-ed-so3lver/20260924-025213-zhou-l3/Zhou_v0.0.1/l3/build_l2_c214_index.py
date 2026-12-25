"""Hash-bound L2 target selection for the two C2=14 KK source channels."""

import argparse
import csv
import hashlib
import json
from pathlib import Path


SEGMENT_SHA = "fc8a88df44cc34443fee1c916b000bb087ba989e4d2d2397b73620f7b3731c87"
PACKAGE_SHA = "5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
SOURCE_MAX = 22.74320805678366
REQUIREMENTS = {"s0_s0": SOURCE_MAX + 1e-8,
                "s1_s1": SOURCE_MAX + 0.1}
DIMENSIONS = {"s0_s0": 773826, "s1_s1": 1934848}
FIELDS = ("pair", "root", "nev", "eig_payload_sha256", "result_h_payload_sha256",
          "segment_payload_sha256", "dim", "state_count", "max_h_residual",
          "max_c2_residual", "guard_status")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as file:
        for block in iter(lambda: file.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def checked_file(checkpoint, name, sidecar):
    data = checkpoint / name
    expected = (checkpoint / sidecar).read_text().strip()
    actual = digest(data)
    assert expected == actual, f"SHA mismatch: {data}"
    return actual


def read_tsv(path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def check_identity(root, nev):
    coverage = (root / "coverage_h.txt").read_text()
    assert f"nev_requested={nev}" in coverage
    assert f"package_sha={PACKAGE_SHA}" in coverage
    assert f"runner_sha={RUNNER_SHA}" in coverage
    segment = checked_file(root / "segment_spaces.ckpt", "payload.jls", "sha256.txt")
    assert segment == SEGMENT_SHA, "segment basis identity mismatch"
    return segment


def audit(root, pair, nev):
    segment_sha = check_identity(root, nev)
    sa, sb = map(int, (pair.split("_")[0][1:], pair.split("_")[1][1:]))
    selected = [r for r in read_tsv(root / "raw_spectrum_h.tsv")
                if int(r["L"]) == 2 and int(r["sA"]) == sa and int(r["sB"]) == sb]
    assert len(selected) >= nev, f"insufficient saved L2 states: {pair}"
    energies = sorted(float(r["energy"]) for r in selected)
    frontier, gap = energies[-1], energies[-1] - energies[-2]
    max_h = max(float(r["H_residual"]) for r in selected)
    max_c2 = max(float(r["C2_residual"]) for r in selected)
    max_c2_quantization = max(abs(float(r["C2_expectation"]) -
                                  round(float(r["C2_expectation"]))) for r in selected)
    max_norm_error = max(abs(float(r["state_norm"]) - 1) for r in selected)
    block = root / "blocks" / f"{pair}_L2"
    eig = block / "eig.ckpt"
    result = block / "result_h.ckpt"
    eig_sha = checked_file(eig, "payload.jls", "sha256.txt")
    eig_index_sha = checked_file(eig, "index.jls", "index.sha256.txt")
    result_sha = checked_file(result, "payload.jls", "sha256.txt")
    pass_quality = max(max_h, max_c2, max_c2_quantization, max_norm_error) <= 1e-6
    pass_guard = frontier > REQUIREMENTS[pair] and gap > 1e-8
    return {"pair": pair, "root": str(root), "nev": nev,
            "eig_payload_sha256": eig_sha, "eig_index_sha256": eig_index_sha,
            "result_h_payload_sha256": result_sha,
            "segment_payload_sha256": segment_sha,
            "dim": DIMENSIONS[pair], "state_count": len(selected),
            "max_h_residual": max_h, "max_c2_residual": max_c2,
            "max_c2_quantization_error": max_c2_quantization,
            "max_norm_error": max_norm_error,
            "source_max_energy": SOURCE_MAX,
            "required_frontier": REQUIREMENTS[pair], "global_frontier": frontier,
            "last_internal_gap": gap,
            "guard_status": "PASS" if pass_quality and pass_guard else "OPEN"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--old-root", type=Path, required=True)
    parser.add_argument("--new-root", type=Path, required=True)
    parser.add_argument("--tsv", type=Path, required=True)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    result = [audit(args.old_root, "s0_s0", 32),
              audit(args.new_root, "s1_s1", 48)]
    with args.tsv.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows({field: row[field] for field in FIELDS} for row in result)
    args.json.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({r["pair"]: {"status": r["guard_status"],
                                    "frontier": r["global_frontier"],
                                    "last_internal_gap": r["last_internal_gap"]}
                      for r in result}, indent=2))
    if any(r["guard_status"] != "PASS" for r in result):
        raise SystemExit(3)


if __name__ == "__main__":
    main()
