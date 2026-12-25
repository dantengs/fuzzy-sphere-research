"""Build the normalization-conversion tables (2026-11-08). Run: python -I build_tables.py
Target convention "f": single-component coefficient, <phi_i phi_j O> = f * (natural invariant tensor),
 <phi_i phi_j> = delta_ij, <O O> unit (t: <t_ij t_kl> = projector T_{ij,kl}); identical to
 Zhou-Hu-Zhu-He (arXiv 2306.16435, App. C eq. 36/55) and to the bootstrap row of arXiv 2606.09985 Table 2.
Writes ../conversion_factors_key.csv, ../vsinglet_vst_by_rep.csv, ../free_theory_reference.csv, ../check_L23.csv
"""
import csv, math, os

OUT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
r5, r14, r10 = math.sqrt(5), 14 ** 0.25, 10 ** 0.25

# quantity: (exchange, v_singlet_raw->f (expr, value), vst_raw->f, FS stored field, FS field->f, lambda_iso->f)
KEY = [
    ("s  (phi phi -> singlet scalar)", "SO5 1, l=0",
     ("1/sqrt(5)", 1 / r5), ("1", 1.0),
     "ope3_named phi_phi_S_Gamma2 (also phi_phi_S_Os route)", ("1", 1.0), ("1/sqrt(5)", 1 / r5)),
    ("t  (phi phi -> 14 scalar)", "SO5 14, l=0",
     ("1/sqrt(14)", 1 / math.sqrt(14)), ("(25/14)^(1/4)", (25 / 14) ** 0.25),
     "ope3_named phi_phi_T14_Gamma2", ("1", 1.0), ("1", 1.0)),
    ("J  (phi phi -> SO5 current)", "SO5 10, l=1",
     ("1/sqrt(20)", 1 / math.sqrt(20)), ("(5/8)^(1/4)", (5 / 8) ** 0.25),
     "ope.toml f_phi_phi_J", ("1", 1.0), ("1/sqrt(2)", 1 / math.sqrt(2))),
    ("T  (phi phi -> stress tensor)", "SO5 1, l=2, Delta=3",
     ("1/sqrt(5)", 1 / r5), ("1", 1.0),
     "ope3_named phi_phi_stress_canonical (production f_phiphistress = 1/2 of it: multiply that by 2)",
     ("1", 1.0), ("1/sqrt(5)", 1 / r5)),
]
with open(os.path.join(OUT, "conversion_factors_key.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["quantity", "exchange", "f = vsinglet_raw x (exact)", "factor", "f = vst_raw x (exact)", "factor",
                "fuzzy-sphere stored field", "f = field x", "f = lambda_iso x (exact)", "factor",
                "vst_raw = vsinglet_raw x", "note"])
    for q, ex, vs, vst, fld, ff, iso in KEY:
        w.writerow([q, ex, vs[0], "%.10f" % vs[1], vst[0], "%.10f" % vst[1], fld, ff[0], iso[0], "%.10f" % iso[1],
                    "%.10f" % (vs[1] / vst[1]),
                    "no spin factor h_l for l>=2 (solver blocks are STF-leading)" if q.startswith("T") else ""])

with open(os.path.join(OUT, "vsinglet_vst_by_rep.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["vv exchange rep (autoboot label)", "d_R", "lambda_vst = lambda_vsinglet x (exact)", "factor",
                "lambda_vst^2 = lambda_vsinglet^2 x"])
    for lab, d in [("singlet S (v[0,0])", 1), ("traceless symmetric T (v[2,0]) = 14", 14),
                   ("antisymmetric A (v[1,1]) = 10", 10)]:
        fac = 1 / (r5 * d ** 0.25)
        w.writerow([lab, d, "1/(sqrt(5) d_R^(1/4))", "%.10f" % fac, "%.10f" % fac ** 2])

# free O(5) theory: phi_i, s = phi.phi/sqrt(10), t_A = phi E_A phi/sqrt(2), Delta_phi = 1/2
free_f = {"s": math.sqrt(2 / 5), "t": math.sqrt(2), "J": 1 / math.sqrt(2), "T": math.sqrt(3 / 40)}
fac = {q: (k[2][1], k[3][1]) for q, k in zip("stJT", KEY)}  # (vsinglet->f, vst->f)
num_vs = {"s": 1.3964128, "t": 5.2726704, "J": 3.1631087, "T": 0.6125513}  # L27 Dv=0.5001 free point
# vst L15 navigator free point (job 6909; Dv=0.5001, Dt=1.0002 fixed, Ds=1.00175366 found), v3 EFM full sqrt(M_vv,vv):
# s, t from the 5x5 V$theta block; J at Delta=2.00036; T at Delta=3 (rank-1 vector there would give 0.129569)
num_vst = {"s": 0.631267723, "t": 1.222556842, "J": 0.795161162, "T": 0.273949712}
with open(os.path.join(OUT, "free_theory_reference.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["quantity", "f (exact)", "f", "vst_raw", "vsinglet_raw", "vsinglet numeric free point L27 (Dv=0.5001)",
                "numeric/exact", "2606 Table-2 factor vsinglet_raw->f used",
                "vst numeric free point L15 (job 6909, full sqrt(M_vv,vv))", "vst numeric/exact"])
    exprs = {"s": "sqrt(2/5)", "t": "sqrt(2)", "J": "1/sqrt(2)", "T": "sqrt(3/40)"}
    used = {"s": "1/sqrt(5) (analytic; numeric point would give 0.452907)", "t": "sqrt(2)/5.2726704 = 0.268215",
            "J": "(1/sqrt2)/3.1631087 = 0.223549", "T": "either (0.447084 numeric, 0.447214 analytic)"}
    for q in "stJT":
        vsr = free_f[q] / fac[q][0]
        vstr = free_f[q] / fac[q][1]
        w.writerow([q, exprs[q], "%.8f" % free_f[q], "%.8f" % vstr, "%.8f" % vsr,
                    num_vs[q], "%.6f" % (num_vs[q] / vsr), used[q], num_vst[q], "%.6f" % (num_vst[q] / vstr)])

# L23 cross-check: vst ver4 (v3 EFM) and v singlet Gst44, raw values in their own conventions
L23 = {"s": (0.319503, 0.714262), "t": (1.085837, 4.696444), "J": (0.863643, 3.4385893871),
       "T": (0.349994, 0.7814076652)}
with open(os.path.join(OUT, "check_L23.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["quantity", "vst_raw L23 ver4", "vsinglet_raw L23 Gst44", "vst -> f", "vsinglet -> f",
                "relative difference", "2606 Table 2 bootstrap (vsinglet L27)"])
    t2 = {"s": 0.320, "t": 1.260, "J": 0.765, "T": 0.351}
    for q in "stJT":
        a, b = L23[q][0] * fac[q][1], L23[q][1] * fac[q][0]
        w.writerow([q, L23[q][0], L23[q][1], "%.6f" % a, "%.6f" % b, "%.2e" % (a / b - 1), t2[q]])
print("written to", OUT)
