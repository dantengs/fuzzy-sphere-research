"""Exact Wick and full SO(5) TTT tensor-norm calibration; no production writes.

Uses independent Gaussian moments for five representative component correlators,
and the complete 14-dimensional real symmetric-traceless matrix basis to verify
the TTT invariant Gram matrix.  Writes only free_analytic_calibration.json here.
"""
from pathlib import Path
import csv
import hashlib
import json
import sympy as sp


def exact_record(value):
    value = sp.simplify(value)
    return {"exact_sympy": str(value), "numeric": float(value.evalf(25))}


def gaussian_moment(poly, variables):
    """Independent unit-variance Gaussian moment, exact, with no self-Wick shortcuts."""
    result = 0
    for powers, coeff in sp.Poly(sp.expand(poly), *variables).terms():
        if any(k % 2 for k in powers):
            continue
        result += coeff * sp.prod(sp.factorial2(k - 1) for k in powers)
    return sp.simplify(result)


def main():
    dim = 5
    basis = []
    for i in range(dim):
        for j in range(i + 1, dim):
            e = sp.zeros(dim)
            e[i, j] = e[j, i] = 1 / sp.sqrt(2)
            basis.append(e)
    for k in range(1, dim):
        e = sp.diag(*([1] * k + [-k] + [0] * (dim - k - 1))) / sp.sqrt(k * (k + 1))
        # Last basis vector has the positive zonal T component used by FS CGs.
        basis.append(-e if k == dim - 1 else e)
    assert len(basis) == 14
    assert all(sp.simplify(sp.trace(a * b) - int(i == j)) == 0
               for i, a in enumerate(basis) for j, b in enumerate(basis))
    assert all(e == e.T and sp.trace(e) == 0 for e in basis)

    products = [a * b for a in basis for b in basis]
    # Rows C, columns (A,B) of D_{ABC} = tr(E_A E_B E_C).
    D = sp.Matrix([[sp.simplify(sp.trace(p * c)) for p in products] for c in basis])
    gram = (D * D.T).applyfunc(sp.simplify)
    norm2_per_output = sp.Rational(27, 20)
    assert gram == norm2_per_output * sp.eye(14)
    norm2_full = sp.simplify(sp.trace(gram))
    assert norm2_full == sp.Rational(189, 10)
    kTTT = sp.sqrt(norm2_per_output)
    CG = D / kTTT
    assert (CG * CG.T).applyfunc(sp.simplify) == sp.eye(14)

    # Independent Wick calculation with normal ordering, using ordinary Gaussian
    # moments of q_M = phi^T M phi - tr(M). Spatial factors are stripped off.
    x = sp.symbols("x0:5", real=True)
    xv = sp.Matrix(x)
    S = (sum(t * t for t in x) - 5) / sp.sqrt(10)
    T = (xv.T * basis[-1] * xv)[0] / sp.sqrt(2)
    assert gaussian_moment(S**2, x) == 1
    assert gaussian_moment(T**2, x) == 1
    assert gaussian_moment(S * T, x) == 0
    wick_components = {
        "v5_v5_s": gaussian_moment(x[-1] ** 2 * S, x),
        "v5_v5_tz": gaussian_moment(x[-1] ** 2 * T, x),
        "s_s_s": gaussian_moment(S**3, x),
        "s_tz_tz": gaussian_moment(S * T**2, x),
        "tz_tz_tz": gaussian_moment(T**3, x),
    }
    alpha = sp.sqrt(sp.Rational(2, 5))
    tensor_coeff = [alpha, sp.sqrt(2), 2 * alpha, 2 * alpha, 2 * sp.sqrt(2)]
    tensor_values = [1, basis[-1][-1, -1], 1, 1, sp.trace(basis[-1] ** 3)]
    assert all(sp.simplify(a - b * c) == 0
               for a, b, c in zip(wick_components.values(), tensor_coeff, tensor_values))

    cg_vtv_z = sp.simplify(sp.sqrt(sp.Rational(5, 14)) * basis[-1][-1, -1])
    cg_ttt_z = sp.simplify(sp.trace(basis[-1] ** 3) / kTTT)
    assert cg_vtv_z == sp.sqrt(sp.Rational(2, 7))
    assert cg_ttt_z == 1 / sp.sqrt(3)
    fs = [alpha, sp.sqrt(sp.Rational(28, 5)), 2 * alpha, 2 * alpha,
          sp.sqrt(sp.Rational(54, 5))]
    beta_factors = [1, sp.Pow(14, -sp.Rational(1, 4)), 1, 1,
                    sp.Pow(14, -sp.Rational(1, 4))]
    beta = [sp.simplify(f * g) for f, g in zip(fs, beta_factors)]
    beta_ratios = [sp.simplify(b / beta[1]) for b in beta]
    names = ["svv", "vvt", "sss", "stt", "ttt"]
    paths = ["S x V -> V", "T x V -> V", "S x S -> S", "S x T -> T", "T x T -> T"]
    structures = ["delta_ij", "(E_A)_ij", "1", "delta_AB", "tr(E_A E_B E_C)"]
    table = []
    for name, path, structure, c, f, b, r in zip(names, paths, structures, tensor_coeff, fs, beta, beta_ratios):
        table.append({"triple": name, "explicit_tensor_structure": structure,
                      "explicit_tensor_coefficient": exact_record(c),
                      "FS_ordered_path": path, "FS_lambda_iso_free": exact_record(f),
                      "bootstrap_beta_free": exact_record(b),
                      "bootstrap_beta_over_beta_vvt_free": exact_record(r)})
    source = Path(r"D:\WorkSpace\mathematica\cftboot_cluster\SO5_DQCP\vst_mixing\AutoEqu_O5_VST_n.txt")
    report = {
        "reference_thread_id": "archived-session",
        "reference_thread_title": "整理 O(5) 自由 CFT 的 VST 数据",
        "fields": {"v_i": "phi_i", "s": ":phi_i phi_i:/sqrt(10)",
                   "t_A": "(E_A)_ij :phi_i phi_j:/sqrt(2)", "matrix_basis": "tr(E_A E_B)=delta_AB"},
        "spacetime_spin": 0,
        "dimensions_d3": {"Delta_v": "1/2", "Delta_s": "1", "Delta_t": "1"},
        "actual_crossing_source": str(source),
        "actual_crossing_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "TTT_tensor_gram": {"per_output_norm_squared": exact_record(norm2_per_output),
                            "full_Frobenius_norm_squared": exact_record(norm2_full),
                            "unitary_CG_normalizer": exact_record(kTTT),
                            "full_14_by_14_Gram_checked_exact": True},
        "signed_zonal_CGs": {"T_V_to_V": exact_record(cg_vtv_z), "T_T_to_T": exact_record(cg_ttt_z)},
        "independent_Gaussian_Wick_component_checks": {k: exact_record(v) for k, v in wick_components.items()},
        "free_calibration": table,
        "alternative_FS_output_paths": {
            "V x V -> S": exact_record(sp.sqrt(2)),
            "V x V -> T": exact_record(sp.sqrt(2)),
            "T x T -> S": exact_record(2 * sp.sqrt(sp.Rational(28, 5)))},
        "same_channel_ratio_identity": "beta_int/beta_free = lambda_iso_int/lambda_iso_free; normalization factors are theory-independent within the matched tensor and spin/block convention",
        "projective_bootstrap_identity": "(beta_C_int/beta_vvt_int)/(beta_C_free/beta_vvt_free) = (lambda_C_int/lambda_C_free)/(lambda_vvt_int/lambda_vvt_free)",
        "does_not_assume_interacting_near_free": True,
        "boundaries": ["match field phases coherently, or compare magnitudes",
                       "same ordered channel and spin/block normalization; theory-dependent rescalings require explicit transport",
                       "resolve degenerate free primaries by a chosen orthonormal basis or compare coupling Gram matrices/summed weights",
                       "zero free coefficient has no finite normalization ratio",
                       "free null descendants and multiplet recombination require explicit operator identification"]
    }
    out = Path(__file__).with_name("free_analytic_calibration.json")
    # Analytic denominators and untouched signed diagonal FS source values.
    # Align S -> -S once for all three S vertices; no companion CSV is written.
    fs_source = Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\blind_v0.3.0_20261021\ope_curves.csv")
    with fs_source.open(encoding="utf-8-sig", newline="") as handle:
        all_rows = list(csv.DictReader(handle))
    source_keys = [("S", "5|L0|P-1|b1"), ("T", "5|L0|P-1|b1"),
                   ("S", "1|L0|P+1|b2"), ("S", "14|L0|P+1|b1"),
                   ("T", "14|L0|P+1|b1")]
    csv_rows = []
    for row, (route, state), ff, bf in zip(table, source_keys, fs, beta_factors):
        selected = [r for r in all_rows if r["route"] == route and r["rank"] == "0"
                    and r["X_blind_name"] == r["Z_blind_name"] == state
                    and r["source"] == "integer_exact_blind_vectors"
                    and r["phase_convention"] == "signed_diagonal_same_state"]
        assert len(selected) == 1, (route, state, len(selected))
        source_row = selected[0]
        phase_factor = -1 if route == "S" else 1
        record = {
            "triple": row["triple"], "FS_diagonal_path": row["FS_ordered_path"],
            "FS_route": route, "FS_X_blind_name": state, "FS_Z_blind_name": state,
            "FS_source": source_row["source"], "FS_phase_convention": source_row["phase_convention"],
            "FS_sector": source_row["sector_used"],
            "explicit_tensor_structure": row["explicit_tensor_structure"],
            "explicit_tensor_free_exact": row["explicit_tensor_coefficient"]["exact_sympy"],
            "explicit_tensor_free": row["explicit_tensor_coefficient"]["numeric"],
            "FS_lambda_iso_free_exact": row["FS_lambda_iso_free"]["exact_sympy"],
            "FS_lambda_iso_free_denominator": row["FS_lambda_iso_free"]["numeric"],
            "beta_free_exact": row["bootstrap_beta_free"]["exact_sympy"],
            "beta_free": row["bootstrap_beta_free"]["numeric"],
            "beta_free_over_beta_vvt_exact": row["bootstrap_beta_over_beta_vvt_free"]["exact_sympy"],
            "beta_free_over_beta_vvt": row["bootstrap_beta_over_beta_vvt_free"]["numeric"],
            "global_field_phase_alignment": "S -> -S; T unchanged",
            "vertex_phase_factor": phase_factor,
            "source_csv": str(fs_source),
        }
        for n in range(5, 11):
            raw = float(source_row[f"lambda_iso_N{n}"])
            record[f"FS_lambda_iso_N{n}_raw_signed"] = raw
            record[f"FS_lambda_iso_N{n}_phase_aligned"] = phase_factor * raw
            record[f"FS_rho_N{n}_raw_signed"] = raw / float(ff)
            record[f"FS_rho_N{n}_phase_aligned"] = phase_factor * raw / float(ff)
        record["FS_beta_N10_phase_aligned"] = phase_factor * float(source_row["lambda_iso_N10"]) * float(bf)
        csv_rows.append(record)
    denom_row = csv_rows[1]
    for row in csv_rows:
        for n in range(5, 11):
            row[f"FS_double_ratio_N{n}"] = row[f"FS_rho_N{n}_phase_aligned"] / denom_row[f"FS_rho_N{n}_phase_aligned"]
    report["FS_signed_diagonal_sources_csv"] = str(fs_source)
    report["FS_signed_diagonal_sources_csv_sha256"] = hashlib.sha256(fs_source.read_bytes()).hexdigest()
    report["FS_signed_diagonal_sources"] = csv_rows
    report["FS_N10_phase_aligned_rho"] = {row["triple"]: row["FS_rho_N10_phase_aligned"] for row in csv_rows}
    report["FS_N10_projective_double_ratio"] = {row["triple"]: row["FS_double_ratio_N10"] for row in csv_rows}
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"TTT_tensor_gram": report["TTT_tensor_gram"], "free_calibration": table}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
