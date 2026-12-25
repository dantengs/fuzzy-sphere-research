#!/usr/bin/env python3
"""Validate and merge all 84 Γ² edges from the saved N=11 eigenstates."""
import csv
import hashlib
import json
import math
import os
import sys
from collections import defaultdict
from pathlib import Path

PAIRS = ("s0_s0", "s0_s1", "s0_s2", "s1_s1", "s1_s2", "s2_s2")
SPECTRUM_SHA = "11a66591e78fd557a48d4892784ce1afb02f7019ab753449226328dab5b8f70b"
STATUS = "finite_size_reduced_matrix_element_not_CFT_OPE"
EXPECTED_STATES = 739
EXPECTED_EDGES = 84
EXPECTED_ROWS = 141114


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for part in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def atomic_writer(path):
    path = Path(path)
    if path.exists():
        raise RuntimeError(f"refusing to overwrite {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + f".pending-{os.getpid()}")
    return temp


def spectrum_states(path):
    if sha(path) != SPECTRUM_SHA:
        raise RuntimeError("frozen N11 spectrum SHA mismatch")
    states = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            pair = f's{row["sA"]}_s{row["sB"]}'
            states[pair, int(row["L"])].append(row)
    if len(states) != 18 or sum(map(len, states.values())) != EXPECTED_STATES:
        raise RuntimeError("N11 spectrum block/state census mismatch")
    return states


def checkpoint_hashes(path):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    hashes = {row["block"]: row["eig_payload_sha256"] for row in rows}
    if len(rows) != 18 or len(hashes) != 18:
        raise RuntimeError("checkpoint SHA receipt must contain 18 unique blocks")
    return hashes


def edge_specs(states):
    for pair in PAIRS:
        for rank in range(5):
            for li in range(3):
                for lf in range(li, 3):
                    if abs(lf-li) <= rank <= li+lf:
                        yield pair, rank, li, lf, len(states[pair,li])*len(states[pair,lf])


def parse_receipt(path, pair, rows_expected):
    data = dict(line.split("=", 1) for line in path.read_text(encoding="utf-8").splitlines())
    expected = {
        "pair": pair, "edge_count": "14", "row_count": str(rows_expected),
        "n": "11", "g": "0.9753477137817606", "radius_squared": "11.0",
        "status": STATUS,
    }
    for key, value in expected.items():
        if data.get(key) != value:
            raise RuntimeError(f"bad {pair} receipt {key}: {data.get(key)} != {value}")
    script_hash = data.get("script_sha256", "")
    if len(script_hash) != 64:
        raise RuntimeError(f"missing script SHA in {pair} receipt")
    return script_hash


def parity_labels(root, states):
    labels, hashes = {}, {}
    for pair in ("s0_s0", "s1_s1", "s2_s2"):
        path = root / f"parity_n11_{pair}.csv"
        digest = sha(path)
        if path.with_suffix(path.suffix + ".sha256").read_text().strip() != digest:
            raise RuntimeError(f"parity checksum mismatch: {pair}")
        hashes[path.name] = digest
        with open(path, newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != sum(len(states[pair, ell]) for ell in range(3)):
            raise RuntimeError(f"parity row count mismatch: {pair}")
        for row in rows:
            key = pair, int(row["L"]), int(row["index"])
            if row["N"] != "11" or key in labels:
                raise RuntimeError(f"duplicate/wrong parity row: {key}")
            ell, index = key[1], key[2]
            if not (0 <= ell <= 2 and 1 <= index <= len(states[pair,ell])):
                raise RuntimeError(f"parity state index out of range: {key}")
            state = states[pair,ell][index-1]
            near(row["energy"],state["energy"],1e-8,f"parity energy {key}")
            near(row["C2"],state["C2_expectation"],1e-5,f"parity C2 {key}")
            near(row["H_residual"],state["H_residual"],1e-8,f"parity H residual {key}")
            near(row["C2_residual"],state["C2_residual"],1e-8,f"parity C2 residual {key}")
            p = float(row["exchange_expectation"])
            r = float(row["exchange_residual"])
            if not (math.isfinite(p) and math.isfinite(r) and abs(p) <= 1+1e-6 and r >= 0):
                raise RuntimeError(f"invalid parity data: {key}")
            labels[key] = p,r
    return labels, hashes


def near(a, b, tolerance, label):
    if abs(float(a)-float(b)) > tolerance:
        raise RuntimeError(f"{label}: {a} != {b}")


def audit(root, spectrum_path, checkpoint_manifest, targeted_json, output,
          with_density_normalization=False):
    root, output = Path(root), Path(output)
    states = spectrum_states(Path(spectrum_path))
    payload_sha = checkpoint_hashes(Path(checkpoint_manifest))
    targeted = json.loads(Path(targeted_json).read_text(encoding="utf-8"))
    if targeted["N"] != 11 or targeted["g"] != 0.9753477137817606:
        raise RuntimeError("targeted OPE input mismatch")
    target_normalization = float(targeted["normalization"])
    if not (math.isfinite(target_normalization) and target_normalization > 1e-12):
        raise RuntimeError("invalid targeted density normalization")
    specs = list(edge_specs(states))
    if len(specs) != EXPECTED_EDGES or sum(s[-1] for s in specs) != EXPECTED_ROWS:
        raise RuntimeError("selection-rule edge/row count mismatch")
    expected_names = {f"{p}_r{r}_L{i}_L{j}.csv" for p,r,i,j,_ in specs}
    actual_names = {p.name for p in (root / "edges").glob("*.csv")}
    if actual_names != expected_names:
        raise RuntimeError(f"missing/extra edges: missing={expected_names-actual_names} extra={actual_names-expected_names}")
    script_hashes = set()
    for pair in PAIRS:
        rows = sum(n for p,r,i,j,n in specs if p == pair)
        script_hashes.add(parse_receipt(root / f"{pair}.SUCCESS", pair, rows))
    if len(script_hashes) != 1:
        raise RuntimeError("pair jobs used differing extractor scripts")
    parity, parity_hashes = parity_labels(root, states)
    anchors = {}
    edge_hashes = {}
    hermitian_max, forbidden_max = 0.0, 0.0
    temp = atomic_writer(output)
    fields = None
    row_count = 0
    try:
        with open(temp, "w", newline="", encoding="utf-8") as dest:
            writer = None
            for pair, rank, li, lf, expected_count in specs:
                path = root / "edges" / f"{pair}_r{rank}_L{li}_L{lf}.csv"
                digest = sha(path)
                if (path.with_suffix(path.suffix + ".sha256").read_text().strip() != digest):
                    raise RuntimeError(f"edge checksum mismatch: {path.name}")
                edge_hashes[path.name] = digest
                seen, diagonal = set(), {}
                with open(path, newline="", encoding="utf-8") as source:
                    reader = csv.DictReader(source)
                    if fields is None:
                        fields = list(reader.fieldnames) + [
                            "source_exchange_parity", "target_exchange_parity"]
                        if with_density_normalization:
                            fields += ["vacuum_phi_density_normalization",
                                       "density_normalized_reduced_matrix_element"]
                        writer = csv.DictWriter(dest, fieldnames=fields, lineterminator="\n")
                        writer.writeheader()
                    elif fields[:len(reader.fieldnames)] != reader.fieldnames:
                        raise RuntimeError(f"edge CSV header inconsistent: {path.name}")
                    for row in reader:
                        if row["source_pair"] != pair or row["target_pair"] != pair:
                            raise RuntimeError(f"pair identity mismatch: {path.name}")
                        if (int(row["rank"]),int(row["source_L"]),int(row["target_L"])) != (rank,li,lf):
                            raise RuntimeError(f"angular identity mismatch: {path.name}")
                        if row["interpretation"] != STATUS:
                            raise RuntimeError(f"interpretation mismatch: {path.name}")
                        near(row["observable_radius_squared"], 11.0, 0, "radius convention")
                        i,j = int(row["source_index"]),int(row["target_index"])
                        if not (1 <= i <= len(states[pair,li]) and 1 <= j <= len(states[pair,lf])):
                            raise RuntimeError(f"state index out of range: {path.name}")
                        if (i,j) in seen:
                            raise RuntimeError(f"duplicate state pair: {path.name}")
                        seen.add((i,j))
                        src, dst = states[pair,li][i-1], states[pair,lf][j-1]
                        for side, state in (("source",src),("target",dst)):
                            near(row[f"{side}_energy"],state["energy"],1e-8,f"{path.name} energy")
                            near(row[f"{side}_C2"],state["C2_expectation"],1e-5,f"{path.name} C2")
                            near(row[f"{side}_H_residual"],state["H_residual"],1e-8,f"{path.name} H residual")
                            near(row[f"{side}_C2_residual"],state["C2_residual"],1e-8,f"{path.name} C2 residual")
                            near(row[f"{side}_norm"],state["state_norm"],1e-6,f"{path.name} norm")
                            digest_expected = payload_sha[f"{pair}_L{li if side=='source' else lf}"]
                            if row[f"{side}_payload_sha256"] != digest_expected:
                                raise RuntimeError(f"{side} payload SHA mismatch: {path.name}")
                        value = float(row["reduced_matrix_element"])
                        if not math.isfinite(value):
                            raise RuntimeError(f"nonfinite matrix element: {path.name}")
                        if li == lf:
                            diagonal[i,j] = value
                        src_parity = parity.get((pair,li,i))
                        dst_parity = parity.get((pair,lf,j))
                        row["source_exchange_parity"] = f"{src_parity[0]:.17g}" if src_parity is not None else "NA"
                        row["target_exchange_parity"] = f"{dst_parity[0]:.17g}" if dst_parity is not None else "NA"
                        if with_density_normalization:
                            row["vacuum_phi_density_normalization"] = f"{target_normalization:.17g}"
                            row["density_normalized_reduced_matrix_element"] = f"{value/target_normalization:.17g}"
                        if src_parity is not None and dst_parity is not None:
                            ps,rs = src_parity
                            pt,rt = dst_parity
                            if max(rs,rt) <= 1e-6 and max(abs(abs(ps)-1),abs(abs(pt)-1)) <= 1e-6 and ps*pt > 0:
                                forbidden_max = max(forbidden_max,abs(value))
                        if pair == "s0_s0" and (rank,li,lf,i,j) in (
                            (0,0,0,1,2),(0,0,0,5,2),(0,0,0,3,2),(2,0,2,2,2)):
                            anchors[rank,li,lf,i,j] = value
                        writer.writerow(row)
                        row_count += 1
                if len(seen) != expected_count:
                    raise RuntimeError(f"edge row count mismatch: {path.name}")
                if li == lf:
                    hermitian_max = max(hermitian_max,
                        max(abs(v-diagonal[j,i]) for (i,j),v in diagonal.items()))
        if row_count != EXPECTED_ROWS or len(anchors) != 4:
            raise RuntimeError("merged row or anchor census mismatch")
        if hermitian_max > 1e-7 or forbidden_max > 1e-7:
            raise RuntimeError(f"symmetry gate: hermitian={hermitian_max} forbidden={forbidden_max}")
        vacuum_phi = abs(anchors[0,0,0,1,2])
        near(vacuum_phi,targeted["normalization"],1e-10,"vacuum-to-phi density normalization")
        checks = {
            "phi_phi_SO5_singlet_S": abs(anchors[0,0,0,5,2])/vacuum_phi,
            "phi_phi_SO5_14_tensor_T": math.sqrt(5)/2*abs(anchors[0,0,0,3,2])/vacuum_phi,
            "phi_phi_spacetime_stress": math.sqrt(15/8)*abs(anchors[2,0,2,2,2])/vacuum_phi,
        }
        for channel in targeted["channels"]:
            near(checks[channel["channel"]],channel["finite_size_ope_estimate"],1e-8,
                 f'paper channel {channel["channel"]}')
        os.replace(temp,output)
    finally:
        temp.unlink(missing_ok=True)
    summary = {
        "status":"validated_finite_size_density_atlas",
        "n":11,"g":0.9753477137817606,"radius_squared":11,
        "blocks":18,"saved_states":EXPECTED_STATES,
        "allowed_edges":EXPECTED_EDGES,"reduced_matrix_elements":row_count,
        "operator":"local Gamma2 density = n_A - n_B",
        "interpretation":STATUS,
        "frozen_spectrum_sha256":SPECTRUM_SHA,
        "extractor_sha256":next(iter(script_hashes)),
        "edge_sha256":edge_hashes,"parity_sha256":parity_hashes,
        "max_same_L_hermiticity_error":hermitian_max,
        "max_parity_forbidden_element":forbidden_max,
        "vacuum_phi_density_normalization":vacuum_phi,
        "paper_channels":checks,
        "merged_sha256":sha(output),
        "targeted_reference_sha256":sha(targeted_json),
        "checkpoint_manifest_sha256":sha(checkpoint_manifest),
    }
    summary_path = output.with_suffix(".summary.json")
    temp_summary = atomic_writer(summary_path)
    temp_summary.write_text(json.dumps(summary,sort_keys=True,indent=2)+"\n",encoding="utf-8")
    os.replace(temp_summary,summary_path)
    print(json.dumps({k:summary[k] for k in ("allowed_edges","reduced_matrix_elements",
        "max_same_L_hermiticity_error","max_parity_forbidden_element","paper_channels")},indent=2))


if __name__ == "__main__":
    if len(sys.argv) not in (6,7) or (len(sys.argv) == 7 and sys.argv[6] != "--with-density-normalization"):
        raise SystemExit("usage: audit_n11_atlas.py ATLAS_ROOT SPECTRUM_TSV CHECKPOINT_SHA_TSV TARGETED_JSON MERGED_CSV [--with-density-normalization]")
    audit(*sys.argv[1:6], with_density_normalization=(len(sys.argv) == 7))
