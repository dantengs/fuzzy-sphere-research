"""Check solver block normalization and replay the manuscript's stress comparison."""

import argparse
from collections import Counter
import csv
from decimal import Decimal, getcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PROJECT = ROOT / "manuscript_skydive_stress_20261108/project"
FS_BASE = ROOT.parent / "fuzzy sphere计算优化/analysis/blind_pd_pipeline/results"
N12_ROWS = ROOT / "manuscript_revision_20261028/data/n12_strict_ope_catalogue.csv"
OLD_TABLE = (ROOT.parent / "fuzzy sphere计算事务/bootstrap_bridge_20261021/output"
             / "FS_to_bootstrap_conversion_reviewed_gpt6astra_high.csv")
EFM_V1 = Path("D:/WorkSpace/mathematica/cftboot_cluster/SO5_DQCP/vst_mixing"
              "/Proj_SO5_3d_L23_Evst_Gvst344_Gt32_Gother3_OPE_skydive_minS_ver4/EFM_v1")
DIMENSIONS = {"v": 5, "s": 1, "t": 14}
ALLOWED = {
    "vv->1": "even", "vv->10": "odd", "vv->14": "even",
    "ss->1": "even",
    "tt->1": "even", "tt->10": "odd", "tt->14": "even",
    "tt->35prime": "even", "tt->55": "even", "tt->81": "odd",
    "vs->5": "all", "st->14": "all",
    "vt->5": "all", "vt->30": "all", "vt->35": "all",
}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def kappa(spin):
    return Fraction(math.factorial(spin), math.prod(range(1, 2 * spin, 2)))


def compare_tables(new_path):
    old = {}
    for row in read_csv(OLD_TABLE):
        pair = "".join(sorted(row["external_A"] + row["external_B"]))
        old[(pair, row["output_representation"], int(row["spin"]))] = row
    masks = {("".join(sorted(pair)), rep): mask
             for channel, mask in ALLOWED.items()
             for pair, rep in [channel.split("->")]}
    result = []
    keys = set()
    for row in read_csv(new_path):
        pair, rep = row["channel"].split("->")
        pair = "".join(sorted(pair))
        if rep in ("35'", "35′", "35p"):
            rep = "35prime"
        spin = int(row["ell"])
        key = pair, rep, spin
        assert key not in keys and 0 <= spin <= 4
        keys.add(key)
        mask = masks[pair, rep]
        allowed = mask == "all" or spin % 2 == (mask == "odd")
        record = {"pair": pair, "rep": rep, "spin": spin, "allowed": allowed}
        if allowed:
            dimension = 35 if rep == "35prime" else int(rep)
            group = (dimension / math.prod(DIMENSIONS[x] for x in pair)) ** 0.25
            h_old = math.sqrt(kappa(spin))
            previous = old.pop(key)
            assert abs(float(row["group_factor_num"]) - group) < 5.1e-11
            assert float(row["spin_factor_num"]) == 1
            assert abs(float(row["total_factor_num"]) - group) < 5.1e-11
            assert abs(float(row["excluded_candidate_B_total_num"]) - group*h_old) < 5.1e-11
            assert abs(float(previous["total_factor"]) - group*h_old) < 1e-14
            record.update(old_total=group*h_old, solver_total=group,
                          amplitude_multiplier=1/h_old,
                          squared_amplitude_multiplier=float(1/kappa(spin)))
        else:
            assert row["total_factor_num"].startswith("n/a")
            assert key not in old
        result.append(record)
    assert len(keys) == 75 and not old
    assert Counter((r["allowed"], r["spin"] >= 2) for r in result
                   if r["allowed"]) == {(True, False): 20, (True, True): 32}
    return result


def collinear_weights(last_spin, parity_sign):
    # Match sqrt(z) [1 +/- (1-z)^(-1/2)] to the SL(2) blocks by powers of z.
    remainder = [parity_sign * Fraction(math.comb(2*n, n), 4**n)
                 + (n == 0) for n in range(last_spin + 1)]
    weights = []
    for spin, _ in enumerate(remainder):
        coefficient = remainder[spin]
        weights.append((-2)**spin * coefficient)
        a = Fraction(1, 2) + spin
        term = Fraction(1)
        for order in range(last_spin - spin + 1):
            remainder[spin + order] -= coefficient * term
            term *= (a + order)**2 / ((2*a + order)*(order+1))
    return weights


def free_field_replay(block_dir):
    # Evaluate the convolved first derivative, which survives at z=zbar=1/2.
    # The blocks are shifted by Delta=spin+1, so the constant term is sufficient.
    getcontext().prec = 65
    rad = Decimal(3) - 2 * Decimal(2).sqrt()
    power = Decimal("0.5001")
    block_data = []
    block_hashes = {}
    for spin in range(53):
        path = block_dir / f"FSvvvv_FSssvv_FSttvv_FSssss_FSsstt_FStttt-L{spin}.m"
        match = re.search(
            rf"zzbDerivF\[FSvvvv\]\[{spin}\]\[1,0\]\s*->\s*"
            r"([+-]?[0-9.]+(?:\*\^[+-]?\d+)?)", path.read_text(encoding="utf-8"))
        assert match, path
        polynomial = Decimal(match[1].replace("*^", "e"))
        delta = spin + 1
        poles = ([1-spin-j for j in range(2, 13, 2)]
                 + [Decimal("1.5")-j for j in range(1, 7)]
                 + [spin+2-j for j in range(2, min(spin, 12)+1, 2)])
        block_data.append(polynomial * (4*rad)**delta / math.prod(delta-p for p in poles))
        block_hashes[path.name] = sha256(path)
    result = {}
    for name, parity in (("even", 1), ("odd", -1)):
        # Twice d/dz of v^d [sqrt(u) +/- sqrt(u/v)] at z=zbar=1/2.
        expected = 2 * Decimal("0.25")**power * (
            Decimal("0.5") - power + parity * (2 - 2*power))
        weights = collinear_weights(52, parity)
        actual = Decimal(0)
        previous = Decimal(0)
        for spin, (weight, derivative) in enumerate(zip(weights, block_data)):
            term = Decimal(weight.numerator)/Decimal(weight.denominator) * derivative
            actual += term
            factor = kappa(spin)
            previous += term * Decimal(factor.numerator)/Decimal(factor.denominator)
        result[name] = {
            "expected": str(expected),
            "solver_rel_error": float(abs(actual/expected-1)),
            "old_rel_error": float(abs(previous/expected-1)),
        }
        assert result[name]["solver_rel_error"] < 1e-14
        assert result[name]["old_rel_error"] > 0.04
    return {"derivative": [1, 0], "max_spin": 52, "checks": result,
            "input_sha256": block_hashes}


def stress_replay():
    sources = [FS_BASE / "blind_v0.3.4_20261023/ope_rows_integer_exact.csv", N12_ROWS]
    targets = {
        "phi": ("phiphi", 5, "5|L0|P-1|b1", 2),
        "S": ("ss", 1, "1|L0|P+1|b2", 0),
        "T": ("tt", 14, "14|L0|P+1|b1", 5),
    }
    displayed = {
        (10, "phiphi"): 0.207, (11, "phiphi"): 0.216, (12, "phiphi"): 0.223,
        (11, "ss"): 1.578, (12, "ss"): 1.551,
        (11, "tt"): 0.821, (12, "tt"): 0.816,
    }
    result = []
    for source in sources:
        for row in read_csv(source):
            n = int(row["N"])
            if (n not in (10, 11, 12) or row["rank"] != "2"
                    or row["sector"] != "s0_s0" or row["cg_status"] != "supported"):
                continue
            exchange, dim, external, c2 = targets[row["route"]]
            if (n < 12 and (row["X_blind_name"] != external
                            or row["Z_blind_name"] != "1|L2|P+1|b1")):
                continue
            if (n == 12 and (int(float(row["X_C2"])) != c2 or float(row["X_Delta"]) < 0.1
                             or float(row["X_Delta"]) >= 3 or int(float(row["Z_C2"])) != 0
                             or abs(float(row["Z_Delta"])-3) > 1e-5)):
                continue
            if (n, exchange) not in displayed:
                continue
            r = abs(float(row["me"]) / float(row["normalization_Z_used"]))
            assert abs(float(row["cg_iso"]) - dim**-0.5) < 1e-11
            component = math.sqrt(15/2) * r
            assert abs(float(row["lambda_iso_magnitude"]) - math.sqrt(dim)*component) < 1e-10
            assert abs(float(row["spin_factor"]) - math.sqrt(15/2)) < 1e-12
            old_amplitude = math.sqrt(2/3) * component
            assert abs(old_amplitude - displayed[n, exchange]) <= 0.0005
            result.append({"N": n, "pair": exchange, "matrix_element_ratio": r,
                           "lambda_iso": row["lambda_iso_magnitude"],
                           "old_amplitude": old_amplitude, "solver_amplitude": component,
                           "old_printed": displayed[n, exchange],
                           "new_printed": f"{component:.3f}", "source": str(source)})
    assert len(result) == len(displayed) == len({(r["N"], r["pair"]) for r in result})
    return sorted(result, key=lambda r: (r["pair"], r["N"]))


def production_efm_replay():
    data = PROJECT / "data"
    provenance = json.loads((data / "L23_EFM_provenance.json").read_text(encoding="utf-8"))
    raw_path = EFM_V1 / provenance["source_filename"].replace("Spectrum_", "EFM_SE_", 1)
    spectrum_path = data / "L23_Skydiving_minS_ver4_Spectrum.m"
    assert sha256(spectrum_path) == provenance["source_sha256"]
    root = next(row for row in read_csv(data / "L23_Skydiving_minS_ver4_roots.csv")
                if row["sector"] == "S+, l=2" and row["root_index"] == "0")
    match = re.search(r'^' + root["channel_index"] + r'\s*->\s*'
                      r'\{\{\s*([^,]+),\s*\{([^}]+)\}',
                      raw_path.read_text(encoding="utf-8"), re.MULTILINE)
    assert match and Decimal(match[1]) == 0 and Decimal(root["delta"]) == 3
    raw = [Decimal(x.strip().replace("*^", "e")) for x in match[2].split(",")]
    parsed = [Decimal(x) for x in root["ope_components"].split(";")]
    assert len(raw) == len(parsed) == 3
    ratio = [a/b for a, b in zip(parsed, raw)]
    rad = Decimal(3) - 2 * Decimal(2).sqrt()
    matching = []
    for pole_order in range(2, 42, 2):
        poles = ([-1-j for j in range(2, pole_order+1, 2)]
                 + [Decimal("1.5")-j for j in range(1, pole_order//2+1)] + [2])
        scale = (math.prod(3-pole for pole in poles)/(4*rad)**3).sqrt()
        relative_error = max(abs(q/scale-1) for q in ratio)
        if relative_error < Decimal("1e-13"):
            matching.append((pole_order, str(scale), float(relative_error)))
    assert len(matching) == 1

    roots = {(row["sector"], row["root_index"]): row
             for row in read_csv(data / "L23_Skydiving_minS_ver4_roots.csv")}
    entries = read_csv(data / "AB_C_ope_coefficients_full_precision.csv")
    for entry in entries:
        source = roots[entry["source_sector"], entry["source_root_index"]]
        component = source["ope_components"].split(";")[int(entry["component_index"])-1]
        amplitude = Decimal(entry["amplitude"])
        assert amplitude == Decimal(component)
        assert abs(Decimal(entry["amplitude_squared"])/amplitude**2-1) < Decimal("1e-25")
    return {"raw_source": str(raw_path), "raw_sha256": sha256(raw_path),
            "spectrum_sha256": sha256(spectrum_path),
            "stress_raw": [str(x) for x in raw], "stress_parsed": [str(x) for x in parsed],
            "prefactor_match_order_scale_relative_error": matching[0],
            "AB_C_direct_spectrum_squares": len(entries)}


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch_dir", type=Path)
    args = parser.parse_args()
    new_table = args.scratch_dir / "conversion_table.csv"
    rows = compare_tables(new_table)
    free = free_field_replay(args.scratch_dir / "work/blocks")
    stress = stress_replay()
    efm = production_efm_replay()
    write_csv(HERE / "conversion_factor_replay.csv", rows)
    write_csv(HERE / "manuscript_stress_replay.csv", stress)
    data = {"new_table_sha256": sha256(new_table), "old_table_sha256": sha256(OLD_TABLE),
            "allowed": sum(row["allowed"] for row in rows),
            "changed": sum(row["allowed"] and row["spin"] >= 2 for row in rows),
            "free_field": free, "production_efm": efm}
    (HERE / "audit.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({**{k: data[k] for k in ("allowed", "changed")},
                      "checks": free["checks"], "stress_rows": len(stress),
                      "production_prefactor": efm["prefactor_match_order_scale_relative_error"],
                      "AB_C_direct_spectrum_squares": efm["AB_C_direct_spectrum_squares"]}, indent=2))


if __name__ == "__main__":
    main()
