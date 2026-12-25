"""Read-only, exact group normalization checks against the actual VST crossing file.

This script writes only its own JSON evidence report beside itself. It does not
import Simpleboot, mutate production sources, or run a bootstrap computation.
"""
from pathlib import Path
import hashlib
import json
import re
import sympy as sp

SOURCE = Path(r"D:\WorkSpace\mathematica\cftboot_cluster\SO5_DQCP\vst_mixing\AutoEqu_O5_VST.txt")
ACTUAL = SOURCE.with_name("AutoEqu_O5_VST_n.txt")


def list_after(text, marker):
    pos = text.index("{", text.index(marker) + len(marker))
    start = pos
    depth = 0
    quote = False
    escape = False
    for pos in range(start, len(text)):
        ch = text[pos]
        if quote:
            if escape:
                escape = False
            elif ch == "\\":
                escape = True
            elif ch == '"':
                quote = False
        elif ch == '"':
            quote = True
        elif ch == "{":
            depth += 1
        elif ch == "}":
            depth -= 1
            if depth == 0:
                return text[start:pos + 1]
    raise ValueError(marker)


def wl_list(raw):
    # Blocks are either symbolic exact radicals or finite decimal coefficients.
    raw = re.sub(r"\\\r?\n", "", raw)
    raw = re.sub(r"`[0-9.]+", "", raw)
    raw = raw.replace("*^", "e")
    raw = re.sub(r'\b(Fp|Hp|F|H)\[([^\]]*)\]',
                 lambda m: m[1] + "_" + "_".join(re.findall(r'"([^"]+)"|(?<![a-zA-Z])([0-9]+)', m[2])[i][0]
                     or re.findall(r'"([^"]+)"|(?<![a-zA-Z])([0-9]+)', m[2])[i][1]
                     for i in range(len(re.findall(r'"([^"]+)"|(?<![a-zA-Z])([0-9]+)', m[2])))), raw)
    raw = raw.replace("Sqrt[", "sqrt(")
    raw = raw.replace("]", ")").replace("{", "[").replace("}", "]")
    return sp.sympify(raw, locals={"sqrt": sp.sqrt})


def channel(text, rep, parity):
    marker = f'op[op, "{rep}", 1, {parity}] ->'
    return wl_list(list_after(text, marker))


def flatten(x):
    if isinstance(x, (tuple, list)):
        return [y for a in x for y in flatten(a)]
    return [x]


def diag_coeff(block, row, slot, token):
    row_data = block[row - 1][0]
    val = row_data[slot][slot] if isinstance(row_data, list) else row_data
    return val.coeff(sp.Symbol(token)) if hasattr(val, "coeff") else sp.Integer(val)


def exact_metric_null(F, H):
    # Normalized projectors are orthonormal. Crossing has orthogonal +/- spaces.
    # A diagonal metric is unique iff these linear equations have nullity one.
    A = sp.Matrix([[sp.simplify(F[i, k] * H[j, k]) for k in range(F.cols)]
                   for i in range(F.rows) for j in range(H.rows)])
    return A.rank(), [[str(v) for v in a] for a in A.nullspace()]


def main():
    source = SOURCE.read_text(encoding="utf-8-sig")
    actual = ACTUAL.read_text(encoding="utf-8-sig")
    labels = [("S", 1), ("T", 1), ("A", -1), ("V", -1), ("V", 1),
              ("50", -1), ("50", 1), ("64", -1), ("64", 1),
              ("T", -1), ("175", -1), ("S84", 1), ("S105", 1)]
    blocks = {f"{r}{p}": channel(source, r, p) for r, p in labels}
    errors = []
    coefficient_count = 0
    for rep, parity in labels:
        # The numeric file intentionally omits H(sttt), symbolic row 24.
        symbolic_rows = blocks[f"{rep}{parity}"]
        exact = flatten(symbolic_rows[:23] + symbolic_rows[24:])
        numeric = flatten(channel(actual, rep, parity))
        assert len(exact) == len(numeric)
        for a, b in zip(exact, numeric):
            aa, bb = sp.sympify(a), sp.sympify(b)
            syms = aa.free_symbols | bb.free_symbols
            residual = sp.expand(aa - bb)
            coeffs = [residual.coeff(s) for s in syms] if syms else [residual]
            coefficient_count += len(coeffs)
            errors.extend(abs(float(c.evalf(30))) for c in coeffs)

    # vvvv: columns S,T,A; rows are F,F,H.
    st = [blocks["S1"], blocks["T1"], blocks["A-1"]]
    Fv = sp.Matrix([[diag_coeff(b, row, 0, "F_v_v_v_v") for b in st] for row in (1, 2)])
    Hv = sp.Matrix([[diag_coeff(b, 3, 0, "H_v_v_v_v") for b in st]])
    assert sp.simplify(Fv * Hv.T) == sp.zeros(2, 1)
    # Exact projector recoupling: P_T^+ = P_A^+ + 4 P_S^+.
    cT_over_cS = sp.simplify(Fv[0, 1] / 4)
    cA_over_cS = sp.simplify(cT_over_cS / Fv[1, 1])
    assert cT_over_cS == 1 / sp.sqrt(14)
    assert cA_over_cS == 1 / sp.sqrt(10)
    assert sp.simplify(Hv[0, 1] + sp.Rational(7, 2) * cT_over_cS) == 0
    assert sp.simplify(Hv[0, 2] - sp.Rational(5, 2) * cA_over_cS) == 0

    # tttt: columns S,T,A,81,35p,55; slots respectively tt=2,2,1,0,0,0.
    tt_labels = [("S1", 2), ("T1", 2), ("A-1", 1), ("175-1", 0), ("S841", 0), ("S1051", 0)]
    Ft = sp.Matrix([[diag_coeff(blocks[k], row, slot, "F_t_t_t_t")
                    for k, slot in tt_labels] for row in (25, 26, 27, 28)])
    Ht = sp.Matrix([[diag_coeff(blocks[k], row, slot, "H_t_t_t_t")
                    for k, slot in tt_labels] for row in (29, 30)])
    assert sp.simplify(Ft * Ht.T) == sp.zeros(4, 2)
    metric_t = exact_metric_null(Ft, Ht)
    assert metric_t[0] == 5 and metric_t[1] == [["1"] * 6]

    # Mixed vvtt -> vttv recoupling, columns 5,30,35; rows S,T,A.
    # For the even spin blocks crossing contributes -C*F, so strip that sign.
    mix_labels = [("V1", 1), ("501", 0), ("641", 0)]
    C = sp.Matrix([[-diag_coeff(blocks[k], row, slot, "F_v_t_t_v")
                    for k, slot in mix_labels] for row in (10, 11, 12)])
    assert sp.simplify(C * C.T) == sp.eye(3)
    # Sign of the TTT vertex is checked with a positive zonal T matrix.
    # C(VV->T)=E_A; C(TV->V)=sqrt(5/14)E_A;
    # C(TT->T)=Tr(E_A E_B E_C)/k, k^2=27/20 for SO(5).
    k = sp.sqrt(sp.Rational(27, 20))
    cS = sp.simplify(5 / sp.sqrt(350))
    cT = sp.simplify(5 * k / sp.sqrt(70))
    assert sp.simplify(cS - C[0, 0]) == 0
    assert sp.simplify(cT - C[1, 0]) == 0

    # The single block must equal the generic blocks on the leading s,v,t.
    single = wl_list(list_after(source, '"VBlock$Single" ->'))
    identity = wl_list(list_after(source, '"VBlock$Identity" ->'))
    assert len(single) == len(identity) == 30
    for marker, symbolic in [('"VBlock$Single" ->', single), ('"VBlock$Identity" ->', identity)]:
        numeric = wl_list(list_after(actual, marker))
        assert len(numeric) == 29
        for aa, bb in zip(flatten(symbolic[:23] + symbolic[24:]), flatten(numeric)):
            residual = sp.expand(sp.sympify(aa) - sp.sympify(bb))
            syms = residual.free_symbols
            errors.extend(abs(float(c.evalf(30))) for c in ([residual.coeff(s) for s in syms] if syms else [residual]))
    q = sp.Matrix(sp.symbols("b_svv b_vvt b_sss b_stt b_ttt"))
    generic_q = [(blocks["S1"], sp.Matrix([q[0], q[2], q[3]]), "s"),
                 (blocks["T1"], sp.Matrix([q[1], q[3], q[4]]), "t"),
                 (blocks["V1"], sp.Matrix([q[0], q[1]]), "v")]
    single_checks = []
    for row in range(30):
        single_val = (q.T * sp.Matrix(single[row][0]) * q)[0]
        generic_val = 0
        for bl, vec, exchanged in generic_q:
            m = sp.Matrix(bl[row][0])
            m = m.xreplace({sym: sp.Symbol(str(sym).split("_")[0] + "p_" + "_".join(str(sym).split("_")[1:]) + "_" + exchanged)
                            for sym in m.free_symbols})
            generic_val += (vec.T * m * vec)[0]
        assert sp.expand(single_val - generic_val) == 0, row + 1
        single_checks.append(row + 1)
        # Identity couples as beta(vv1)=beta(ss1)=beta(tt1)=1.
        m = sp.Matrix(blocks["S1"][row][0])
        m = m.xreplace({sym: sp.Symbol(str(sym).split("_")[0] + "p_" + "_".join(str(sym).split("_")[1:]) + "_0")
                        for sym in m.free_symbols})
        assert sp.expand((sp.ones(1, 3) * m * sp.ones(3, 1))[0] - identity[row][0]) == 0, row + 1

    report = {
        "source": str(SOURCE), "source_sha256": hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
        "actual": str(ACTUAL), "actual_sha256": hashlib.sha256(ACTUAL.read_bytes()).hexdigest(),
        "actual_numeric_vs_exact_generic_coefficient_max_abs_error": max(errors),
        "generic_coefficients_checked": coefficient_count,
        "symbolic_crossing_rows": len(single), "actual_numeric_crossing_rows": 29,
        "actual_numeric_dropped_symbolic_rows": [24], "dropped_row": "H(t,s,t,t)",
        "vv_projector_scale_ratios": ["1", str(cT_over_cS), str(cA_over_cS)],
        "vvvv_metric_rank_and_nullspace": exact_metric_null(Fv, Hv),
        "tttt_metric_rank_and_nullspace": metric_t,
        "mixed_recoupling_matrix": [[str(x) for x in C.row(i)] for i in range(3)],
        "mixed_orthogonal_exact": True,
        "positive_TTT_trace_recoupling_match": True,
        "single_block_permutation_rows_checked": single_checks,
        "identity_rows_checked": 30,
        "beta_from_isoscalar": "(d_R/(d_A*d_B))^(1/4)*lambda_iso(A tensor B -> R)",
        "beta_from_unit_invariant": "lambda_3j/(d_A*d_B*d_R)^(1/4)",
        "spin_scope": "Exact group factors; scalar triple checks have ell=0. For ell>0 separately match spacetime block normalization."
    }
    out = Path(__file__).with_name("group_normalization_checks.json")
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
