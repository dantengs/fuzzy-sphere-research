"""T07: phi-phi-T (T = 14|L0|P+1) from three routes, N5-12.
  prod     : production value named:phi_phi_T14_Gamma2 (physics/N*/ope3.toml of the audit store) and manifest f_phi_phi_T_half
  integer  : blind_v9 ope_curves, route phi, rank 0, X=14|L0|P+1|b1, Z=5|L0|P-1|b1, integer_exact_blind_vectors
  half     : blind_v9 ope_curves, route T,   rank 0, X=Z=5|L0|P-1|b1, half_exact_blind_vectors (T inserted between two phi)"""
import pandas as pd, pathlib, re, tomllib
PH = pathlib.Path(r"X:\research\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\blind\inputs\physics")
V9 = pathlib.Path(r"X:\research\fuzzy sphere计算优化\analysis\blind_v9_N12half_export_20261112\runs\blind_v9\run")
pd.set_option("display.width", 220)
prod = {}
for N in range(5, 13):
    p = PH / f"N{N}" / "ope3.toml"
    if p.exists():
        d = tomllib.loads(p.read_text(encoding="utf-8")); prod[N] = d.get("named:phi_phi_T14_Gamma2")
    m = PH / f"N{N}" / "manifest.toml"
    if m.exists():
        mm = re.search(r"f_phi_phi_T_half\s*=\s*([-0-9.eE+]+)", m.read_text(encoding="utf-8"))
        prod[(N, "half")] = float(mm.group(1)) if mm else None
c = pd.read_csv(V9 / "ope_curves.csv")
ci = c[(c.route == "phi") & (c["rank"] == 0) & (c.X_blind_name == "14|L0|P+1|b1") & (c.Z_blind_name == "5|L0|P-1|b1") & (c.source == "integer_exact_blind_vectors")]
ch = c[(c.route == "T") & (c["rank"] == 0) & (c.X_blind_name == "5|L0|P-1|b1") & (c.Z_blind_name == "5|L0|P-1|b1") & (c.source == "half_exact_blind_vectors")]
assert len(ci) == 1 and len(ch) == 1, (len(ci), len(ch))
ci, ch = ci.iloc[0], ch.iloc[0]
rows = []
for N in range(5, 13):
    a, b = ci.get(f"lambda_iso_N{N}"), ch.get(f"lambda_iso_N{N}")
    rows.append(dict(N=N, prod_named=prod.get(N), prod_manifest_half=prod.get((N, "half")), integer=a, half=b,
                     half_over_integer=b / a if pd.notna(a) and pd.notna(b) else None,
                     integer_minus_prod=a - prod[N] if prod.get(N) is not None and pd.notna(a) else None))
t = pd.DataFrame(rows); print(t.to_string(index=False, float_format=lambda x: f"{x:.10g}"))
for name, r in (("integer", ci), ("half", ch)):
    print(f"{name}: fit {r.iso_fit_status} Ns={r.iso_fit_Ns} intercept {r.iso_intercept:.6f} err_main {r.iso_err_main:.6f} quad {r.iso_quadratic_intercept:.6f} phase {r.phase_convention}")
t.to_csv("phiphiT_three_routes.csv", index=False)
