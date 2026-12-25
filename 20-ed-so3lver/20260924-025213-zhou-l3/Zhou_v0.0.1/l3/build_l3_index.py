"""Produce a hash-bound index of N=10 L=3 blocks with closed KK energy guards."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

DIMENSIONS = {
    "s0_s0": 1048210, "s0_s1": 1660378, "s0_s2": 735155,
    "s1_s1": 2624986, "s1_s2": 1170937, "s2_s2": 526654,
}
EXPECTED_SEGMENT_SHA = "fc8a88df44cc34443fee1c916b000bb087ba989e4d2d2397b73620f7b3731c87"


def sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def validated_digest(checkpoint: Path, filename: str, digest_filename: str) -> str:
    data, digest_path = checkpoint / filename, checkpoint / digest_filename
    assert data.is_file() and digest_path.is_file(), f"incomplete: {checkpoint}"
    actual, expected = sha(data), digest_path.read_text().strip()
    assert actual == expected, f"digest mismatch: {data}"
    return actual


def rows(path: Path):
    with path.open(newline="", encoding="utf-8") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--requirements", type=Path, required=True)
    parser.add_argument("--root", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--tsv", type=Path)
    args = parser.parse_args()
    requirements = rows(args.requirements)
    pairs = sorted(set(r["pair"] for r in requirements))
    candidates = {pair: [] for pair in pairs}
    for root in args.root:
        match = re.search(r"k(\d+)_L3$", root.name)
        assert match, f"root does not encode state request: {root}"
        nev = int(match.group(1))
        segment_sha = validated_digest(root / "segment_spaces.ckpt", "payload.jls", "sha256.txt")
        assert segment_sha == EXPECTED_SEGMENT_SHA, f"segment basis mismatch: {root}"
        spectrum = root / "raw_spectrum_h.tsv"
        if not spectrum.exists():
            continue
        all_rows = rows(spectrum)
        for pair in pairs:
            sa, sb = map(int, (pair.split("_")[0][1:], pair.split("_")[1][1:]))
            block = [r for r in all_rows if int(r["L"]) == 3 and
                     int(r["sA"]) == sa and int(r["sB"]) == sb]
            if not block:
                continue
            key = f"{pair}_L3"
            eig, result = (root / "blocks" / key / sub
                           for sub in ("eig.ckpt", "result_h.ckpt"))
            if not eig.is_dir() or not result.is_dir():
                continue
            eig_sha = validated_digest(eig, "payload.jls", "sha256.txt")
            index_sha = validated_digest(eig, "index.jls", "index.sha256.txt")
            result_sha = validated_digest(result, "payload.jls", "sha256.txt")
            levels = {}
            errors = []
            h_residuals = []
            c2_residuals = []
            for r in block:
                energy, c2 = float(r["energy"]), float(r["C2_expectation"])
                label = round(c2)
                h_residuals.append(float(r["H_residual"]))
                c2_residuals.append(float(r["C2_residual"]))
                errors.append(max(abs(c2 - label), h_residuals[-1],
                                  c2_residuals[-1], abs(float(r["state_norm"]) - 1)))
                levels.setdefault(label, []).append(energy)
            guards = []
            for req in requirements:
                if req["pair"] != pair or req["status"] != "needs_L3_same_C2":
                    continue
                label, guard = int(req["C2"]), float(req["requested_L3_same_C2_guard_energy"])
                energies = levels.get(label, [])
                guards.append({"C2": label, "guard_energy": guard,
                               "max_energy": max(energies) if energies else None,
                               "state_count": len(energies),
                               "closed": bool(energies and max(energies) > guard + 1e-8)})
            assert guards
            candidates[pair].append({
                "root": str(root), "nev_requested": nev,
                "dim": DIMENSIONS[pair], "state_count": len(block),
                "all_quality_pass": max(errors) <= 1e-6,
                "max_state_error": max(errors),
                "max_h_residual": max(h_residuals),
                "max_c2_residual": max(c2_residuals),
                "all_guards_closed": all(g["closed"] for g in guards),
                "guards": guards,
                "segment_payload_sha256": segment_sha,
                "eig_checkpoint": str(eig), "eig_sha256": eig_sha,
                "eig_index_sha256": index_sha,
                "result_checkpoint": str(result), "result_sha256": result_sha,
                "spectrum": str(spectrum), "spectrum_sha256": sha(spectrum),
            })
    selection = {}
    for pair, options in candidates.items():
        options.sort(key=lambda x: x["nev_requested"])
        selection[pair] = next((x for x in options if x["all_quality_pass"]
                                and x["all_guards_closed"]), None)
    output = {"requirements_sha256": sha(args.requirements),
              "selection": selection, "candidates": candidates,
              "all_pairs_ready": all(selection.values())}
    args.output.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n",
                           encoding="utf-8")
    if args.tsv:
        fields = ("pair", "root", "nev", "eig_payload_sha256", "result_h_payload_sha256",
                  "segment_payload_sha256", "dim", "state_count", "max_h_residual",
                  "max_c2_residual", "guard_status")
        with args.tsv.open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, fieldnames=fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for pair in pairs:
                selected = selection[pair]
                writer.writerow({
                    "pair": pair, "root": selected["root"] if selected else "",
                    "nev": selected["nev_requested"] if selected else "",
                    "eig_payload_sha256": selected["eig_sha256"] if selected else "",
                    "result_h_payload_sha256": selected["result_sha256"] if selected else "",
                    "segment_payload_sha256": selected["segment_payload_sha256"] if selected else "",
                    "dim": DIMENSIONS[pair],
                    "state_count": selected["state_count"] if selected else "",
                    "max_h_residual": selected["max_h_residual"] if selected else "",
                    "max_c2_residual": selected["max_c2_residual"] if selected else "",
                    "guard_status": "PASS" if selected else "OPEN",
                })
    print(json.dumps({"all_pairs_ready": output["all_pairs_ready"],
                      "selected_nev": {p: x["nev_requested"] if x else None
                                       for p, x in selection.items()}}, indent=2))
    if not output["all_pairs_ready"]:
        raise SystemExit(3)


if __name__ == "__main__":
    main()
