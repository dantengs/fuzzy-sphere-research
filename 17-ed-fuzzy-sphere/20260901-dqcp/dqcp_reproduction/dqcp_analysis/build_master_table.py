#!/usr/bin/env python3
"""Build one provenance-preserving long table for SO(5) DQCP CFT data.

The script deliberately does not infer primaries from energy proximity. Published
P/D/U labels are retained verbatim, declared bootstrap matches are annotated, and
nearest-neighbour matches to unclassified fuzzy levels remain separate hypothesis
rows.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from pathlib import Path
from typing import Iterable


HERE = Path(__file__).resolve().parent
REF = HERE / "reference"

C2_TO_REP = {
    0: "1", 2: "5", 3: "10", 5: "14", 6: "35",
    8: "35prime", 9: "30", 10: "81", 14: "55", 20: "91",
}

COLUMNS = [
    "model",
    "source",
    "status",
    "norb",
    "record_id",
    "fuzzy_row_index",
    "match_group",
    "match_method",
    "representation",
    "internal_representation",
    "spin",
    "parity",
    "delta",
    "classification",
    "ope_name",
    "ope_value",
    "ope_error",
    "normalization",
    "lambda_eff",
    "residual_pct",
    "note",
]


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def blank_record(**values: object) -> dict[str, str]:
    row = {column: "" for column in COLUMNS}
    for key, value in values.items():
        if key not in row:
            raise KeyError(f"Unknown master-table column: {key}")
        row[key] = "" if value is None else str(value)
    return row


def close(a: str, b: str, atol: float = 2e-6) -> bool:
    try:
        return abs(float(a) - float(b)) <= atol
    except (TypeError, ValueError):
        return False


def normalize_rep(value: str, c2: str = "") -> str:
    text = value.strip().replace("35'", "35prime").replace("35-prime", "35prime")
    if text and not text.startswith("C2="):
        return text
    raw_c2 = text.removeprefix("C2=") if text.startswith("C2=") else c2.strip()
    try:
        casimir = float(raw_c2)
    except ValueError:
        return text
    rounded = round(casimir)
    if abs(casimir - rounded) < 8e-4:
        return C2_TO_REP.get(rounded, f"C2={casimir:.6g}")
    return f"C2={casimir:.6g}"


def find_declared_pair(
    pairs: list[dict[str, str]], representation: str, spin: str, delta: str, *,
    fuzzy: bool,
) -> dict[str, str] | None:
    delta_key = "fuzzy_delta" if fuzzy else "lambda19"
    matches = [
        pair
        for pair in pairs
        if normalize_rep(pair["representation"]) == normalize_rep(representation)
        and pair["spin"] == spin
        and close(pair[delta_key], delta)
    ]
    if len(matches) > 1:
        raise ValueError(
            f"Ambiguous declared pair for rep={representation}, spin={spin}, delta={delta}"
        )
    return matches[0] if matches else None


def published_fuzzy_records() -> list[dict[str, str]]:
    pairs = read_rows(REF / "bootstrap_fuzzy_declared_pairs.csv")
    records: list[dict[str, str]] = []
    for source in read_rows(REF / "fuzzy_norb10_full_spectrum.csv"):
        pair = find_declared_pair(
            pairs,
            source["representation"],
            source["spin"],
            source["delta"],
            fuzzy=True,
        )
        records.append(
            blank_record(
                model="so5_dqcp",
                source="fuzzy_published_table_vi",
                status=source["classification_label"],
                norb=10,
                record_id=f"fuzzy_table_vi_{int(source['row_index']):03d}",
                fuzzy_row_index=source["row_index"],
                match_group=pair["pair_id"] if pair else "",
                match_method=pair["assignment"] if pair else "",
                representation=normalize_rep(source["representation"]),
                spin=source["spin"],
                parity=source["parity"],
                delta=source["delta"],
                classification=source["classification"],
                note=pair["note"] if pair else "Published Table VI label; no new inference",
            )
        )
    return records


def bootstrap_root_records() -> list[dict[str, str]]:
    pairs = read_rows(REF / "bootstrap_fuzzy_declared_pairs.csv")
    records: list[dict[str, str]] = []
    channel_counts: Counter[tuple[str, str]] = Counter()
    for source in read_rows(REF / "bootstrap_lambda19_roots.csv"):
        rep = normalize_rep(source["representation"])
        key = (rep, source["spin"])
        channel_counts[key] += 1
        pair = find_declared_pair(pairs, rep, source["spin"], source["delta"], fuzzy=False)
        records.append(
            blank_record(
                model="so5_dqcp",
                source="bootstrap_lambda19_efm",
                status="protected" if "protected" in source["internal_representation"] else "efm_root",
                record_id=f"lambda19_{rep}_l{source['spin']}_{channel_counts[key]}",
                match_group=pair["pair_id"] if pair else "",
                match_method=pair["assignment"] if pair else "",
                representation=rep,
                internal_representation=source["internal_representation"],
                spin=source["spin"],
                delta=source["delta"],
                lambda_eff=source["lambda_eff"],
                residual_pct=pair["residual_pct"] if pair else "",
                normalization="EFM Euclidean norm of the mixed-correlator OPE vector",
                note=(pair["note"] if pair else "")
                or "Even-exchange Lambda=19 root; no primary label inferred here",
            )
        )
    return records


def bootstrap_parameter_records() -> list[dict[str, str]]:
    quantum_numbers = {
        "Delta_v": ("5", "0", "-"),
        "Delta_s": ("1", "0", "+"),
        "Delta_t": ("14", "0", "+"),
    }
    records: list[dict[str, str]] = []
    for source in read_rows(REF / "bootstrap_lambda19_parameters.csv"):
        rep, spin, parity = quantum_numbers.get(source["quantity"], ("", "", ""))
        is_ope = source["kind"] == "ope_ratio"
        records.append(
            blank_record(
                model="so5_dqcp",
                source="bootstrap_lambda19_parameter",
                status="external_parameter" if not is_ope else "ope_ratio",
                record_id=source["quantity"],
                representation=rep,
                spin=spin,
                parity=parity,
                delta="" if is_ope else source["lambda19"],
                ope_name=source["quantity"] if is_ope else "",
                ope_value=source["lambda19"] if is_ope else "",
                normalization="lambda_vvt=1" if is_ope else "scaling_dimension",
                note=f"Lambda15-to-Lambda19 shift {source['shift_pct']}%",
            )
        )
    return records


def hypothesis_records() -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for source in read_rows(REF / "bootstrap_fuzzy_unclassified_hypotheses.csv"):
        records.append(
            blank_record(
                model="so5_dqcp",
                source="bootstrap_fuzzy_match_hypothesis",
                status="unclassified_nearest_hypothesis",
                record_id=f"hypothesis_{int(source['match_order']):02d}",
                fuzzy_row_index=source["row_index"],
                match_group=f"fuzzy_row_{source['row_index']}",
                match_method=source["selection_rule"],
                representation=normalize_rep(source["representation"]),
                spin=source["spin"],
                delta=source["lambda19"],
                lambda_eff=source["lambda_eff"],
                residual_pct=source["residual_pct"],
                normalization="EFM Euclidean norm of the mixed-correlator OPE vector",
                note="Plotting hypothesis only; fuzzy source classification is U, not a confirmed primary",
            )
        )
    return records


def published_ope_records() -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for index, source in enumerate(read_rows(REF / "published_ope.csv"), start=1):
        records.append(
            blank_record(
                model="so5_dqcp",
                source=source["source"],
                status="published_ope",
                record_id=f"published_ope_{index:02d}",
                ope_name=source["quantity"],
                ope_value=source["value"],
                ope_error=source["error"],
                normalization=source["normalization"],
                note=source["note"],
            )
        )
    return records


def ising_published_spectrum_records() -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for index, source in enumerate(read_rows(REF / "ising_n4_spectrum.csv"), start=1):
        records.append(
            blank_record(
                model="ising_3d",
                source="ising_published_n4_table_xi",
                status=source["classification"],
                norb=4,
                record_id=f"ising_n4_{index:02d}",
                representation=source["z2"],
                spin=source["spin"],
                parity=source["particle_hole_parity"],
                delta=source["delta"],
                classification=source["classification_code"],
                note=source["operator"],
            )
        )
    return records


def ising_published_ope_records() -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for index, source in enumerate(read_rows(REF / "ising_published_ope.csv"), start=1):
        records.append(
            blank_record(
                model="ising_3d",
                source="ising_published_ope",
                status="published_ope",
                record_id=f"ising_ope_{index:02d}",
                ope_name=source["quantity"],
                ope_value=source["value"],
                ope_error=source["error"],
                normalization="paper_unit_2pt",
                note=source["note"],
            )
        )
    return records


def infer_norb(path: Path, rows: list[dict[str, str]]) -> str:
    match = re.search(r"(?:nm|norb)[_-]?(\d+)", path.stem, flags=re.IGNORECASE)
    if match:
        return match.group(1)
    if rows and rows[0].get("nm"):
        return rows[0]["nm"]
    return ""


def computed_spectrum_records(paths: Iterable[Path]) -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for path in paths:
        rows = read_rows(path)
        norb = infer_norb(path, rows)
        model = "ising_3d" if "ising" in path.name.lower() else "so5_dqcp"
        for index, source in enumerate(rows, start=1):
            parity_value = source.get("particle_hole", "")
            parity = "+" if parity_value == "1" else "-" if parity_value == "-1" else parity_value
            records.append(
                blank_record(
                    model=model,
                    source="fuzzy_computed_spectrum",
                    status="raw_level_unclassified",
                    norb=norb,
                    record_id=f"{path.stem}_{index:04d}",
                    representation=normalize_rep(
                        source.get("so5_rep", source.get("representation", "")),
                        source.get("c2", ""),
                    ),
                    spin=source.get("ell", source.get("spin", "")),
                    parity=parity,
                    delta=source.get("delta", ""),
                    classification="U",
                    note=f"Raw computed level from {path.name}; primary/descendant not inferred",
                )
            )
    return records


def computed_ope_records(paths: Iterable[Path]) -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    metadata = {
        "f_phi_phi_s": "paper_unit_2pt",
        "f_phi_phi_j": "paper_unit_2pt",
        "f_phi_phi_t": "paper_unit_2pt",
        "f_phi_phi_stress": "paper_unit_2pt",
    }
    for path in paths:
        rows = read_rows(path)
        norb = infer_norb(path, rows)
        model = "ising_3d" if "ising" in path.name.lower() else "so5_dqcp"
        for row_index, source in enumerate(rows, start=1):
            row_norb = source.get("nm", norb)
            dimension_metadata = {
                "so5_dqcp": {
                    "delta_phi": ("5", "0", "-"),
                    "delta_s": ("1", "0", "+"),
                    "delta_t": ("14", "0", "+"),
                    "delta_j": ("10", "1", "+"),
                    "delta_stress": ("1", "2", "+"),
                },
                "ising_3d": {
                    "delta_sigma": ("Z2-", "0", "+"),
                    "delta_epsilon": ("Z2+", "0", "+"),
                    "delta_stress": ("Z2+", "2", "+"),
                    "delta_epsilon_prime": ("Z2+", "0", "+"),
                    "delta_sigma_prime": ("Z2-", "0", "+"),
                    "delta_sigma_spin2": ("Z2-", "2", "+"),
                },
            }[model]
            for name, value in source.items():
                lowered = name.lower()
                if value and lowered in dimension_metadata:
                    representation, spin, parity = dimension_metadata[lowered]
                    records.append(
                        blank_record(
                            model=model,
                            source="fuzzy_computed_dimension",
                            status="raw_finite_size_dimension",
                            norb=row_norb,
                            record_id=f"{path.stem}_{row_index}_{lowered}",
                            representation=representation,
                            spin=spin,
                            parity=parity,
                            delta=value,
                            classification="U",
                            note=f"Finite-size dimension from {path.name}",
                        )
                    )
                if not value or not (
                    lowered.startswith("f_")
                    or lowered.startswith("signed_f_")
                    or lowered.startswith("lambda_")
                ):
                    continue
                if lowered.endswith("_back") or "error" in lowered:
                    continue
                records.append(
                    blank_record(
                        model=model,
                        source="fuzzy_computed_ope",
                        status=(
                            "raw_finite_size_signed_ope"
                            if lowered.startswith("signed_f_")
                            else "raw_finite_size_ope"
                        ),
                        norb=row_norb,
                        record_id=f"{path.stem}_{row_index}_{lowered}",
                        ope_name=lowered,
                        ope_value=value,
                        normalization=metadata.get(
                            lowered,
                            source.get(
                                "normalization",
                                "ising_official_matrix_element_ratio"
                                if model == "ising_3d"
                                else "script_declared",
                            ),
                        ),
                        note=f"Finite-size matrix element from {path.name}",
                    )
                )
    return records


def build_records(
    computed_spectra: Iterable[Path] = (), computed_opes: Iterable[Path] = ()
) -> list[dict[str, str]]:
    records = []
    records.extend(published_fuzzy_records())
    records.extend(bootstrap_root_records())
    records.extend(bootstrap_parameter_records())
    records.extend(hypothesis_records())
    records.extend(published_ope_records())
    records.extend(ising_published_spectrum_records())
    records.extend(ising_published_ope_records())
    records.extend(computed_spectrum_records(computed_spectra))
    records.extend(computed_ope_records(computed_opes))
    return records


def write_records(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(records)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--computed-spectrum", action="append", default=[], type=Path)
    parser.add_argument("--computed-ope", action="append", default=[], type=Path)
    parser.add_argument(
        "--out", type=Path, default=HERE / "results" / "master_operator_table.csv"
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    computed_spectra = list(args.computed_spectrum)
    computed_opes = list(args.computed_ope)
    if not computed_spectra:
        default_spectrum = HERE.parent / "results" / "so5_nm7_spectrum.csv"
        if default_spectrum.exists():
            computed_spectra.append(default_spectrum)
        computed_spectra.extend(sorted((HERE / "results").glob("so5_nm*_spectrum_local.csv")))
    if not computed_opes:
        computed_opes.extend(sorted((HERE / "results").glob("so5_dqcp_ope_nm*.csv")))
        complete_ising = HERE / "results" / "ising_table1_ope_n4_n8.csv"
        if complete_ising.exists():
            computed_opes.append(complete_ising)
        else:
            computed_opes.extend(sorted((HERE / "results").glob("ising_low_n_ope*.csv")))
    records = build_records(computed_spectra, computed_opes)
    write_records(args.out, records)
    counts = Counter(record["source"] for record in records)
    print(f"wrote {len(records)} records to {args.out.resolve()}")
    for source, count in sorted(counts.items()):
        print(f"  {source}: {count}")


if __name__ == "__main__":
    main()
