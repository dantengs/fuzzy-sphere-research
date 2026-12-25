"""Recompute N12 phi-phi-J from the two local checkpoint routes."""

import argparse
import copy
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tomllib

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
import numpy as np

ROOT = Path(__file__).resolve().parent
# Repository copy (2026-11-06): blindpd v0.5.1 is analysis/hardgate; the four external inputs are arguments
# (--old-raw, --cg-table, --input, --julia) instead of paths of the machine where the value was adopted.
CORE = ROOT.parents[1]
DESCENDANT_RULE = CORE / "config/descendant_span_v1.json"
OLD_RAW = CG_TABLE = None          # set in main()

sys.path.insert(0, str(CORE))
from blindpd.io import READ_LOG, SizeData, read_f64
from blindpd.kk import block_kk, required_lf
from blindpd.spectrum import analyse_size
from blindpd.stageb import StageBData, blind_modes_window_coords, gauge_check
from blindpd.thresholds import valley_threshold


def require(test, reason):
    if not test:
        raise ValueError(reason)


def sha(path):
    with Path(path).open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8")


def parse_toml(path):
    with path.open("rb") as file:
        return tomllib.load(file)


def verify_bundle(data):
    hashes = {}
    for line in (data / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, relative = line.split(maxsplit=1)
        relative = Path(relative.removeprefix("*")).as_posix()
        path = (data / relative).resolve()
        require(path.is_relative_to(data) and relative not in hashes, "Invalid checksum path")
        require(sha(path) == digest, f"Bundle hash mismatch at {relative}")
        hashes[relative] = digest
    require(len(hashes) == 93, "Expected all 93 file hashes in the supplied edition")
    # These two raw metadata files were transferred separately from the archive.
    for name, expected in [("spectrum.tsv", "c52daba1"), ("manifest.toml", "64dd7c07")]:
        relative = f"production_3663/run_N12/{name}"
        hashes[relative] = sha(data / relative)
        require(hashes[relative].startswith(expected), f"Unexpected run metadata edition: {name}")
    archive = sha(data / "n12phiJ.tar")
    require(archive.startswith("ff7743de"), "Unexpected bundle archive edition")
    return hashes, archive


def freeze_inputs(data, output, rules, julia):
    hashes, archive = verify_bundle(data)
    paths = [ROOT / "analyse.py", ROOT / "export_checkpoints.jl", ROOT / "rules.json",
             DESCENDANT_RULE, CG_TABLE, OLD_RAW / "kk/N12/meta.json", julia]
    paths.extend((CORE / "blindpd").glob("*.py"))
    for n in rules["kappa_rule"]["pool_sizes"]:
        paths.extend((OLD_RAW / "kappa_pool/kk" / f"N{n}").rglob("*.f64"))
        paths.append(OLD_RAW / "kappa_pool/kk" / f"N{n}/meta.json")
        paths.append(OLD_RAW / "kappa_pool/physics" / f"N{n}/parity.csv")
    manifest = {
        "input_root": str(data),
        "archive_sha256": archive,
        "package_sha256_manifest": sha(data / "SHA256SUMS"),
        "verified_manifest_files": 93,
        "supplemental_metadata_files": 2,
        "package_file_sha256": hashes,
        "other_input_and_source_sha256": {str(p): sha(p) for p in sorted(paths)},
        "rules": rules,
    }
    dump(output / "FREEZE.json", manifest)
    return manifest


def normalization_metadata(path):
    keys = {"N", "g", "E0", "alpha", "phi_normalization", "half_dims", "run"}
    lines = []
    with path.open(encoding="utf-8") as file:
        for line in file:
            if line.lstrip().startswith("["):
                break
            if line.partition("=")[0].strip() in keys:
                lines.append(line)
    metadata = tomllib.loads("".join(lines))
    require(set(metadata) == keys, "Incomplete scalar normalization metadata")
    return metadata


def raw_windows(path, calibration, dimensions, tolerance):
    windows = {}
    with path.open(encoding="utf-8", newline="") as file:
        for row in csv.DictReader(file):
            require(int(row["N"]) == 12 and row["sector"] == "half", "Raw window sector mismatch")
            spin = int(row["L"])
            window = windows.setdefault(spin, dict(energy=[], c2=[], pseg=[], P=[],
                                                    dim=dimensions[spin], sha=row["window_sha"]))
            require(int(row["raw_index"]) == len(window["energy"]) + 1 and
                    row["window_sha"] == window["sha"], "Raw window order or SHA mismatch")
            energy = float(row["energy"])
            delta = calibration["alpha"] * (energy - calibration["E0"])
            require(abs(delta - float(row["Delta"])) <= tolerance, "Inconsistent energy scale")
            window["energy"].append(energy)
            window["c2"].append(float(row["C2"]))
            window["pseg"].append(int(row["pseg"]))
            window["P"].append(int(row["P"]))
    return windows


def edge_payload(export, meta):
    data = read_f64(str(export / meta["bin"]), meta["bin_sha256"])
    nt, ns, parts = (meta[k] for k in ("nt", "ns", "parts"))
    count = nt * ns
    require(data.size == parts * count + parts * parts * ns, "Incorrect binary edge size")
    matrices = [data[i * count:(i + 1) * count].reshape((nt, ns), order="F")
                for i in range(parts)]
    gram = data[parts * count:].reshape((parts, parts, ns), order="F")
    return matrices, gram


def prepare_stageb(data, export, decoded, norm_meta, tolerance):
    stage = data / "stageB_prelim81"
    binding = parse_toml(stage / "input_binding.toml")
    manifest = parse_toml(stage / "stageB_manifest.toml")
    cal = decoded["calibration"]
    require(binding["calibration_sha"] == cal["checkpoint_sha256"], "KK calibration SHA mismatch")
    require(binding["normalization_sha"] == sha(data / "production_3663/ope3.toml") and
            binding["config_sha"] == sha(data / "production_3663/coverage_run.toml") and
            binding["script_sha"] == sha(stage / "code/code/xy_half_prelim81.jl"),
            "StageB normalization, model, or matrix layout binding mismatch")
    require(binding["N"] == manifest["N"] == norm_meta["N"] == 12 and
            binding["sector"] == manifest["sector"] == "half" and
            binding["source_run"] == manifest["source_run"] == norm_meta["run"] and
            binding["g"] == manifest["g"] == norm_meta["g"], "StageB model identity mismatch")
    require(cal["coefficients"] == manifest["calibration_coefficients"] and
            cal["E0"] == manifest["E0"] == norm_meta["E0"] and
            cal["alpha"] == manifest["alpha"] == norm_meta["alpha"], "StageB calibration mismatch")
    windows = raw_windows(stage / "raw_spectrum_Lle2.csv", cal, norm_meta["half_dims"], tolerance["energy"])
    require(set(windows) == {0, 1, 2} and windows[2]["sha"] == manifest["prelim"]["partial_sha"] and
            len(windows[2]["energy"]) == manifest["prelim"]["partial_states"], "Unexpected L2 partial window")
    for spin, window in windows.items():
        require(all(np.diff(window["energy"]) >= 0), f"Unordered raw L{spin} window")
        require(abs(window["energy"][-1] - manifest["window_frontier"][f"L{spin}"]) < tolerance["energy"],
                f"L{spin} frontier does not match the raw window")
    mode_sets = decoded["kk_modes"]
    factors = set()
    for spin in (0, 1):
        modes = mode_sets[f"L{spin}"]
        factors.add(modes["vacuum_raw_factor"])
        require(modes["input_binding"] == binding and modes["source_sha"] == windows[spin]["sha"] and
                modes["calibration"] == {k: cal[k] for k in ("coefficients", "alpha", "E0")},
                "Stored StageB coordinates use a different window or calibration")
        require(all(mode["source_sha"] == modes["source_sha"] for mode in modes["modes"]),
                "Inconsistent StageB mode window")
    require(len(factors) == 1, "Inconsistent raw PH phase convention")
    parity_factor = factors.pop()
    for spin, window in windows.items():
        require(window["P"] == [p * parity_factor * (-1) ** spin for p in window["pseg"]],
                "Physical parity inconsistent with the stored segment parity")
    edges = decoded["kk_edges"]
    for edge in edges:
        source, target = windows[edge["li"]], windows[edge["lf"]]
        require(edge["input_binding"] == binding and edge["source_sha"] == source["sha"] and
                edge["target_sha"] == target["sha"], "KK window binding mismatch")
        require(edge["target_E"] == target["energy"] and edge["target_C2"] == target["c2"] and
                edge["target_frontier"] == manifest["window_frontier"][f"L{edge['lf']}"],
                "KK target columns differ from the raw spectrum")
        lookup = dict(zip(source["energy"], source["c2"]))
        require(all(energy in lookup and abs(lookup[energy] - c2) <= tolerance["C2"]
                    for energy, c2 in zip(edge["source_E"], edge["source_C2"], strict=True)),
                "KK source columns differ from the raw spectrum")
    stage_meta = dict(windows={f"L{k}": v for k, v in windows.items()}, kk_modes=mode_sets, kk_edges=edges)
    dump(export / "stageB_meta.json", stage_meta)
    size = StageBData(str(export), 12, "half")
    size.assign_parity(lambda spin, _c2, p: p * parity_factor * (-1) ** spin)
    gauge = gauge_check(size)
    require(gauge["checked_elements"] > 0 and gauge["conjugacy_max_rel_residual"] <= tolerance["matrix_abs"],
            "StageB KK conjugacy check failed")
    return size, windows, binding, manifest, gauge


def kappa_threshold(rules):
    pool = []
    rule = rules["kappa_rule"]
    for n in rule["pool_sizes"]:
        root = OLD_RAW / "kappa_pool"
        sd = SizeData(str(root / "kk" / f"N{n}"), str(root / "physics" / f"N{n}"), n)
        for key in sd.blocks:
            a, b, spin = map(int, re.fullmatch(r"s(\d+)_s(\d+)_L(\d+)", key).groups())
            for channel in block_kk(sd, a, b, spin)["channels"]:
                for sector in channel["sectors"]:
                    pool.extend(sector["kappa"][sector["Delta_bar"] <= rules["Delta_max"]])
    threshold, histogram = valley_threshold(pool, tuple(rule["search_range"]), rule["width"])
    return threshold, dict(pool_sizes=rule["pool_sizes"], pool_modes=len(pool), **histogram)


def select_modes(size, rules, threshold, weight):
    cfg = {k: rules[k] for k in ("Delta_max", "family_max_level", "family_Delta_margin", "family_rule")}
    cfg["raw_class_weight"] = weight
    cfg["descendant_span"] = dict(rule_config=str(DESCENDANT_RULE), rule_sha256=sha(DESCENDANT_RULE),
                                  option=rules["descendant_span_option"])
    primary, raw, _, _, vectors = analyse_size(size, cfg, threshold, None)
    window_vectors = {m["pid"]: m["vec"] for m in blind_modes_window_coords(size, vectors)}
    results, selected = {}, {}
    for label in ("phi", "J"):
        quantum = rules["state_selection"][label]
        spin, casimir = quantum["L"], quantum["C2"]
        matches = lambda row: all(row[k] == v for k, v in quantum.items())
        lowest_raw = min((r for r in raw if matches(r)), key=lambda row: row["energy"])
        mode = min((p for p in primary if matches(p)), key=lambda row: row["Delta"])
        vector = window_vectors[mode["pid"]]
        index = int(np.argmax(abs(vector)))
        window = size.windows[spin]
        unit = np.zeros_like(vector)
        unit[index] = 1.0
        vector = np.copysign(1., vector[index]) * vector
        residual = float(np.linalg.norm(vector - unit))
        require(abs(window["E"][index] - lowest_raw["energy"]) <= rules["tolerances"]["energy"] and
                lowest_raw["guarded"] and lowest_raw["cls"] == "primary" and not mode["conflict_pair"] and
                residual <= rules["tolerances"]["basis"], f"Unresolved primary identity for {label}")
        k2_direct = 0.0
        lower_checks = []
        column = int(np.where(size.src_idx[spin] == index)[0].item())
        for target_spin in required_lf(spin):
            edge = size.edge_arrays(size.a, size.a, spin, target_spin)
            same_c2 = abs(edge["tC2"] - casimir) <= rules["tolerances"]["C2"]
            e_source = edge["sE"][column]
            lower = same_c2 & (edge["tE"] < e_source - edge["atol"])
            require(e_source < edge["frontier"] - edge["atol"], "Lowering edge is outside its frontier")
            weight_l = (2 * target_spin + 1) / (2 * spin + 1)
            k2_direct += weight_l * float(edge["M"][lower, column] @ edge["M"][lower, column])
            lower_checks.append(dict(target_L=target_spin, count=int(lower.sum()),
                                     frontier_Delta=float(size.delta(edge["frontier"])),
                                     min_same_C2_Delta=float(size.delta(min(edge["tE"][same_c2])))
                                     if same_c2.any() else None,
                                     min_target_Delta=float(size.delta(min(edge["tE"])))))
        require(abs(mode["K2"] - k2_direct) <= rules["tolerances"]["matrix_abs"], "Direct KK check failed")
        selected[label] = vector
        results[label] = dict(**quantum, raw_index=index + 1, energy=float(window["E"][index]),
                              Delta=float(mode["Delta"]), K2=float(mode["K2"]), K2_direct=k2_direct,
                              kappa=float(mode["kappa"]), sigma_Delta=float(mode["sigma_Delta"]),
                              primary_weight=float(lowest_raw["w_primary_clean"]),
                              descendant_weight=float(lowest_raw["w_descendant"]),
                              raw_vector_residual=residual, lowering_targets=lower_checks,
                              classification=lowest_raw["cls"])
    return results, selected


def prefix_view(size, count):
    """Shorten only the saved L2 target; the ordinary energy guard is reapplied."""
    view = copy.copy(size)
    view._cache = dict(size._cache)
    key = (size.a, size.a, 1, 2)
    full = size.edge_arrays(*key)
    require(0 < count < len(full["tE"]), "L2 sensitivity prefix outside the saved window")
    view._cache[key] = dict(full, M=full["M"][:count, :], tE=full["tE"][:count],
                            tC2=full["tC2"][:count], frontier=float(full["tE"][count - 1]))
    return view


def raw_production_states(data):
    # Keep the positional metadata only. Do not use the OPE/ratio/CG columns.
    rows = {0: [], 1: []}
    path = data / "production_3663/ope3_phiphi_spin.csv"
    with path.open(encoding="utf-8", newline="") as file:
        reader = csv.reader(file)
        header = next(reader)
        ix = {key: header.index(key) for key in ("sector", "basis", "spin", "state", "C2", "energy")}
        for row in reader:
            if row[ix["sector"]] != "half" or row[ix["basis"]] != "raw" or row[ix["spin"]] not in {"0", "1"}:
                continue
            label = re.fullmatch(r"half_raw_(\d+)", row[ix["state"]])
            require(label is not None, "Production raw index is not in the expected format")
            spin = int(row[ix["spin"]])
            rows[spin].append(dict(index=int(label[1]), C2=int(row[ix["C2"]]), energy=float(row[ix["energy"]])))
    for spin, states in rows.items():
        require([r["index"] for r in states] == list(range(1, len(states) + 1)),
                f"Production rank-{spin} positional metadata is incomplete")
    return rows


def phi_normalization(data, export, meta, norm_meta, calibration, states, tolerance):
    integer_meta = json.loads((OLD_RAW / "kk/N12/meta.json").read_text(encoding="utf-8"))
    block = integer_meta["blocks"]["s0_s0_L0"]
    edge_id = meta["identity"]
    require(integer_meta["run_dir"] == norm_meta["run"] and
            integer_meta["calibration"]["ckpt_sha"] == calibration["checkpoint_sha256"] and
            edge_id["source_sha"] == edge_id["target_sha"] == block["eig_ckpt_sha"],
            "Integer normalization edge is from another block or calibration")
    with (data / "production_3663/run_N12/spectrum.tsv").open(encoding="utf-8", newline="") as file:
        raw = [(float(r["energy"]), float(r["C2"])) for r in csv.DictReader(file, delimiter="\t")
               if all(float(r[k]) == 0.0 for k in ("L", "sA", "sB"))]
    raw.sort()
    e0, c2 = np.array(raw).T
    require(np.allclose(e0, block["energy"], rtol=0., atol=tolerance["energy"]) and
            np.allclose(c2, block["c2"], rtol=0., atol=tolerance["C2"]), "Integer spectrum columns disagree")
    ivac = int(np.where(abs(c2) <= tolerance["C2"])[0][0])
    iphi = int(np.where(abs(c2 - 2) <= tolerance["C2"])[0][0])
    require(abs(e0[ivac] - calibration["E0"]) <= tolerance["energy"] and
            abs(e0[iphi] - states["phi"]["energy"]) <= tolerance["energy"],
            "Vacuum/phi normalization state identity mismatch")
    matrices, _ = edge_payload(export, meta)
    gamma0 = matrices[0]
    require(meta["scols"] == list(range(1, len(e0) + 1)) and gamma0.shape == (len(e0), len(e0)),
            "Unexpected rank-zero gamma2 column order")
    hermiticity = float(np.max(abs(gamma0 - gamma0.T)))
    norm = abs(float(gamma0[iphi, ivac]))
    require(hermiticity <= tolerance["matrix_abs"] and norm > 0 and
            abs(norm - norm_meta["phi_normalization"]) <= tolerance["matrix_abs"],
            "Rank-zero gamma2 normalization check failed")
    return norm, dict(vacuum_index=ivac + 1, phi_index=iphi + 1, hermiticity_abs=hermiticity,
                      window_sha256=block["eig_ckpt_sha"], checkpoint_sha256=meta["checkpoint_sha256"])


def production_route(data, export, edges, binding, states, tolerance):
    raw = raw_production_states(data)
    phi = min((r for r in raw[0] if r["C2"] == 2), key=lambda r: r["energy"])
    current = min((r for r in raw[1] if r["C2"] == 3), key=lambda r: r["energy"])
    for label, state in (("phi", phi), ("J", current)):
        require(abs(state["energy"] - states[label]["energy"]) <= tolerance["energy"],
                f"Production raw {label} energy differs from the StageB quantum-number selection")
    forward, reverse = (edges[k] for k in ("production_forward", "production_reverse"))
    fid, rid = forward["identity"], reverse["identity"]
    basis = binding["basis_source"]
    require(fid["src"] == f"{basis}|L0|{len(raw[0])}" and fid["tgt"] == f"{basis}|L1|{len(raw[1])}" and
            fid["src"] == rid["tgt"] and rid["src"] == f"{fid['tgt']}|col{current['index']}" and
            forward["scols"] == [phi["index"]] and reverse["scols"] == [1],
            "Production forward/reverse matrix columns do not bind to the selected states")
    fm, fg = edge_payload(export, forward)
    rm, _ = edge_payload(export, reverse)
    matrix_element = float(fm[0][current["index"] - 1, 0])
    rev = float(rm[0][phi["index"] - 1, 0])
    error = abs(matrix_element + rev / math.sqrt(3.))
    require(error <= tolerance["matrix_abs"], "Rank-one reduced conjugacy check failed")
    return abs(matrix_element), dict(phi_raw_index=phi["index"], J_raw_index=current["index"],
            forward_component=matrix_element, reverse_component=rev, conjugacy_abs=error,
            image_norm2=float(fg[0, 0, 0]), checkpoint_sha256=forward["checkpoint_sha256"],
            reverse_checkpoint_sha256=reverse["checkpoint_sha256"])


def project_contraction(source, target, matrix, gram, phi, current, tolerance):
    errors = [float(np.max(abs(q.T @ q - np.eye(q.shape[1])))) for q in (source, target)]
    require(max(errors) <= tolerance["basis"], "StageB stored basis is not orthonormal")
    x, z = source.T @ phi, target.T @ current
    source_residual = float(np.linalg.norm(phi - source @ x))
    target_residual = float(np.linalg.norm(current - target @ z))
    require(max(source_residual, target_residual) <= tolerance["basis"],
            "Selected state has support outside the saved OPE coordinates")
    me = float(z @ matrix @ x)
    independent = math.fsum(float(z[i]) * float(matrix[i, j]) * float(x[j])
                            for i, j in np.ndindex(matrix.shape))
    require(abs(me - independent) <= tolerance["matrix_abs"], "Independent matrix contraction failed")
    remaining = gram[0, 0, :] - np.sum(matrix ** 2, axis=0)
    require(float(min(remaining)) >= -tolerance["matrix_abs"], "Captured norm exceeds full image norm")
    omitted_target_bound = target_residual * float(abs(x) @ np.sqrt(np.maximum(0., remaining)))
    return me, dict(source_span_residual=source_residual, target_span_residual=target_residual,
                    orthonormality_max=max(errors), independent_contraction_abs=abs(me - independent),
                    target_omission_bound_for_saved_sources=omitted_target_bound)


def stageb_route(export, decoded, binding, manifest, states, vectors, production, tolerance):
    edges = decoded["ope_edges"]
    meta = edges["stageB_projected_gamma1"]
    identity = meta["identity"]
    require(identity["input_binding"] == binding and identity["script_sha"] == binding["script_sha"] and
            identity["normalization_sha"] == binding["normalization_sha"] and
            identity["N"] == 12 and identity["g"] == binding["g"] and identity["sector"] == "half",
            "StageB insertion edge identity mismatch")
    # Ordering is the filtered list order in projected() and ope_stage() of the bound Julia producer.
    sets = decoded["kk_modes"]
    cal = decoded["calibration"]
    delta = lambda m: cal["alpha"] * (m["energy"] - cal["E0"])
    sources = [m for m in sets["L0"]["modes"] if delta(m) <= manifest["projected_source_Delta_max"]]
    targets = [m for m in sets["L1"]["modes"] if delta(m) <= manifest["projected_target_Delta_max"]]
    require(meta["scols"] == list(range(1, len(sources) + 1)) and len(targets) == meta["nt"],
            "StageB OPE coordinates differ from the bound mode lists")
    source = np.column_stack([m["coeff"] for m in sources])
    target = np.column_stack([m["coeff"] for m in targets])
    ms, gram = edge_payload(export, meta)
    me, evidence = project_contraction(source, target, ms[0], gram, vectors["phi"], vectors["J"], tolerance)
    raw_meta = edges["stageB_raw_control"]
    raw_id = raw_meta["identity"]
    require(raw_id["input_binding"] == binding and raw_id["reference_sha"] == production["checkpoint_sha256"] and
            raw_id["source"] == f"{sets['L0']['source_sha']}|phi{states['phi']['raw_index']}" and
            raw_id["target"] == f"{sets['L1']['source_sha']}|J{states['J']['raw_index']}",
            "StageB raw control does not bind to the blind pair")
    raw_parts, _ = edge_payload(export, raw_meta)
    require(raw_parts[0].shape == (1, 1), "Raw control is not a single matrix element")
    raw_value = float(raw_parts[0][0, 0])
    require(abs(abs(me) - abs(raw_value)) <= tolerance["matrix_abs"], "StageB projected/raw closure failed")
    source_index = int(np.argmax(abs(source.T @ vectors["phi"])))
    target_index = int(np.argmax(abs(target.T @ vectors["J"])))
    evidence.update(projected_component_raw_gauge=me, independent_raw_component=raw_value,
                    raw_control_abs_diff=abs(abs(me) - abs(raw_value)), source_count=len(sources),
                    target_count=len(targets), source_column=source_index + 1, target_row=target_index + 1,
                    source_label=sources[source_index]["label"], target_label=targets[target_index]["label"],
                    projected_source_sha=identity["source_sha"], projected_target_sha=identity["target_sha"],
                    checkpoint_sha256=meta["checkpoint_sha256"], raw_control_sha256=raw_meta["checkpoint_sha256"])
    return abs(me), evidence, (source, target, ms[0], gram)


def main():
    global OLD_RAW, CG_TABLE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="phi-phi-J checkpoint bundle (n12phiJ.tar unpacked, SHA256SUMS)")
    parser.add_argument("--old-raw", type=Path, required=True,
                        help="N12 blind inputs: kk/N12/meta.json and kappa_pool/{kk,physics}/N6..N10")
    parser.add_argument("--cg-table", type=Path, required=True, help="frozen group table cg_factors.json")
    parser.add_argument("--out", type=Path, default=ROOT / "run")
    parser.add_argument("--julia", type=Path, required=True)
    args = parser.parse_args()
    OLD_RAW, CG_TABLE = args.old_raw.resolve(), args.cg_table.resolve()
    data, output = args.input.resolve(), args.out.resolve()
    require(not output.is_relative_to(data) and not data.is_relative_to(output), "Output must be separate from the bundle")
    output.mkdir(parents=True)
    rules = json.loads((ROOT / "rules.json").read_text(encoding="utf-8"))
    tolerance = rules["tolerances"]
    frozen = freeze_inputs(data, output, rules, args.julia)
    print("Frozen rule and input hashes. All 93 bundle hashes match.", flush=True)
    export = output / "decoded"
    subprocess.run([str(args.julia), "--startup-file=no", "--history-file=no", "--compiled-modules=no",
                    str(ROOT / "export_checkpoints.jl"), str(data), str(export)], check=True)
    decoded = parse_toml(export / "checkpoints.toml")
    norm_meta = normalization_metadata(data / "production_3663/ope3.toml")
    size, windows, binding, manifest, gauge = prepare_stageb(data, export, decoded, norm_meta, tolerance)
    threshold, histogram = kappa_threshold(rules)
    states, vectors = select_modes(size, rules, threshold, rules["raw_class_weight"])
    require(states["phi"]["P"] * states["J"]["P"] == -1, "Gamma2 particle-hole selection failed")
    # Check the spin-one energy against the calibration, after selecting the state by its quantum numbers.
    run_summary = parse_toml(data / "production_3663/run_N12/manifest.toml")["stages"]["summary"]
    require(abs(states["J"]["energy"] - run_summary["EJ"]) <= tolerance["energy"], "Current energy anchor mismatch")
    dump(output / "STATE_SELECTION.json", dict(states=states, kappa_threshold=threshold, raw_pool=histogram))
    print("Blind phi and J selected and frozen from KK spectra before contraction.", flush=True)
    cal = decoded["calibration"]
    zphi, norm_evidence = phi_normalization(data, export, decoded["ope_edges"]["normalization_gamma0"],
                                            norm_meta, cal, states, tolerance)
    a, production = production_route(data, export, decoded["ope_edges"], binding, states, tolerance)
    b, stageb, contraction = stageb_route(export, decoded, binding, manifest, states, vectors, production, tolerance)
    require(abs(a - b) <= tolerance["cross_route_matrix_abs"], "The two raw checkpoint routes disagree")
    cg = 1. / math.sqrt(2.)  # one component of the normalized antisymmetric 5 x 5 -> 10 tensor
    table_cg = json.loads(CG_TABLE.read_text(encoding="utf-8"))["factors"]["5|5|10|half"]
    require(table_cg["status"] == "supported" and abs(cg - table_cg["factor"]) <= tolerance["matrix_abs"],
            "Isometric CG convention differs from the frozen group table")
    cl = math.sqrt(3.)
    def coefficients(matrix_element):
        production_f = cl * matrix_element / zphi
        return dict(abs_ME=matrix_element, f_production=production_f, lambda_iso=production_f / cg)

    variants = [("weight", weight, size, threshold, weight) for weight in rules["sensitivity_weight_gates"]]
    variants += [("kappa_factor", factor, size, threshold * factor, rules["raw_class_weight"])
                 for factor in rules["kappa_sensitivity_factors"]]
    variants += [("L2_prefix", count, prefix_view(size, count), threshold, rules["raw_class_weight"])
                 for count in rules["L2_sensitivity_prefix_sizes"]]
    sensitivity = []
    for kind, value, variant, kappa, weight in variants:
        alternative, vec = select_modes(variant, rules, kappa, weight)
        require(all(alternative[label]["raw_index"] == states[label]["raw_index"] for label in states),
                f"Selected raw mode changed under {kind} = {value}")
        me, _ = project_contraction(*contraction, vec["phi"], vec["J"], tolerance)
        require(abs(abs(me) - b) <= tolerance["matrix_abs"], f"OPE changed under {kind} = {value}")
        sensitivity.append(dict(variant=kind, setting=value, K2_phi=alternative["phi"]["K2"],
                                K2_J=alternative["J"]["K2"], abs_ME=abs(me),
                                lambda_iso=coefficients(abs(me))["lambda_iso"]))

    for path, digest in frozen["other_input_and_source_sha256"].items():
        require(sha(path) == digest, f"Frozen input or source changed: {path}")
    for relative, digest in frozen["package_file_sha256"].items():
        require(sha(data / relative) == digest, f"Bundle changed during analysis: {relative}")
    result = dict(N=12, g=binding["g"], status="PASS_FOR_PHI_PHI_J_IN_SAVED_WINDOWS",
                  states=states, kappa_threshold=threshold, kappa_raw_pool=histogram,
                  normalization=dict(Z_phi=zphi, c1=cl, abs_CG_iso=cg, **norm_evidence),
                  routes={"3663_raw_forward": dict(coefficients(a), **production),
                          "6436_prelim81_blind_projection": dict(coefficients(b), **stageb)},
                  cross_route_abs_ME_difference=abs(a - b),
                  cross_route_abs_lambda_iso_difference=abs(coefficients(a)["lambda_iso"] - coefficients(b)["lambda_iso"]),
                  sensitivity=sensitivity, KK_gauge_check=gauge,
                  coverage=dict(window_states={f"L{k}": len(v["energy"]) for k, v in windows.items()},
                                L2_frontier_Delta=manifest["prelim"]["partial_frontier_Delta"],
                                omitted_high_L1_sources=manifest["truncated_KK_sources"],
                                L2_complement_certificate_present=False,
                                scope="Lowest phi and J in the supplied finite-N windows. No full-window complement claim."),
                  answer_policy=rules["answer_policy"], raw_binary_read_sha256=READ_LOG,
                  versions=dict(blindpd="0.5.1", julia=decoded["julia_version"], numpy=np.__version__))
    dump(output / "RESULT.json", result)
    print(json.dumps({key: result[key] for key in ("states", "normalization", "routes", "coverage",
                                                   "cross_route_abs_lambda_iso_difference", "sensitivity")},
                     indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
