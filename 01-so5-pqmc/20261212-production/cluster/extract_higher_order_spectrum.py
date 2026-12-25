"""Extract and analyze both existing higher-dimension channels and new A100 higher-order SO(5) spectra.

Outputs:
  - results/higher_order_a100/higher_order_summary.json
  - Formatted comparison tables against exact diagonalization (N=5..12) and beyond-ED scaling (N=16, 20, 24).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
ED_REF_PATH = ROOT / "results" / "tcc_reference" / "tcc_higher_order_N5_12.json"
A100_DIR = ROOT / "results" / "higher_order_a100"
PROJ_DIR = ROOT / "results" / "n5_12_projection_scaled"
EPYC_DIR = ROOT / "results" / "cluster_epyc9755"

NEW_CHANNELS = [
    ("hook_21", 6, 1, -1, "[2,1]"),
    ("t3", 9, 0, -1, "[3,0]"),
    ("dt3", 9, 1, -1, "d[3,0]"),
    ("hook_31", 10, 1, 1, "[3,1]"),
    ("t4", 14, 0, 1, "[4,0]"),
    ("dt4", 14, 1, 1, "d[4,0]"),
    ("t5", 20, 0, -1, "[5,0]"),
]

STD_HIGHER_DIM = [
    ("dphi", 2, 1, -1, "d[1,0]"),
    ("ddphi", 2, 2, -1, "dd[1,0]"),
    ("dT", 5, 1, 1, "d[2,0]"),
    ("dJ", 3, 2, 1, "dJ"),
    ("singlet_S", 0, 0, 1, "S"),
    ("stress_Tmn", 0, 2, 1, "T_mn"),
    ("rho_odd_L2", 0, 2, -1, "P-odd L=2"),
]

ANCHORS = [
    ("phi_perp", 2, 0, -1, "phi"),
    ("current_J", 3, 1, 1, "J"),
    ("tensor_T", 5, 0, 1, "T"),
]

ED_KEY_MAP = {"phi_perp": "phi"}


def load_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def fmt_val_se(val: float | None, se: float | None, digits: int = 4) -> str:
    if val is None or se is None or not (math.isfinite(val) and math.isfinite(se)):
        return "—"
    return f"{val:.{digits}f}({se:.{digits}f})"


def z_score(val: float | None, se: float | None, ref: float | None) -> float | None:
    if val is None or se is None or ref is None or se <= 0:
        return None
    if not (math.isfinite(val) and math.isfinite(se) and math.isfinite(ref)):
        return None
    return (val - ref) / se


def extract_single_run(data: dict[str, Any], channels: list[str]) -> dict[str, dict[str, Any]]:
    corr = data.get("correlators", {})
    chs = corr.get("channels", {})
    dims = corr.get("self_calibrated", {}).get("dimensions", {})
    out: dict[str, dict[str, Any]] = {}
    for ch in channels:
        if ch not in chs:
            continue
        c = chs[ch]
        d = dims.get(ch, {})
        out[ch] = {
            "gap": c.get("gap"),
            "gap_se": c.get("gap_se"),
            "Delta": d.get("Delta"),
            "Delta_se": d.get("Delta_se"),
            "chi2_dof": c.get("chi2_dof"),
            "win": c.get("fit_window_taus", []),
        }
    return out


def extract_richardson(data: dict[str, Any], channels: list[str]) -> dict[str, dict[str, Any]]:
    gaps = data.get("gaps", {})
    dims = data.get("dimensions", {})
    out: dict[str, dict[str, Any]] = {}
    for ch in channels:
        g = gaps.get(ch, {})
        d = dims.get(ch, {})
        out[ch] = {
            "gap": g.get("value"),
            "gap_se": g.get("se"),
            "gap_status": g.get("status"),
            "Delta": d.get("value"),
            "Delta_se": d.get("se"),
            "Delta_status": d.get("status"),
        }
    return out


def compare_against_ed(
    extracted: dict[str, dict[str, Any]],
    ed_entry: dict[str, Any],
    channels: list[str],
) -> dict[str, dict[str, Any]]:
    ed_chs = ed_entry["channels"]
    rows: dict[str, dict[str, Any]] = {}
    for ch in channels:
        ed_key = ED_KEY_MAP.get(ch, ch)
        ed_c = ed_chs.get(ed_key)
        q = extracted.get(ch, {})
        row = dict(q)
        if ed_c is not None:
            row["ed_gap"] = ed_c["gap"]
            row["ed_Delta"] = ed_c["Delta"]
            row["z_gap"] = z_score(q.get("gap"), q.get("gap_se"), ed_c["gap"])
            row["z_Delta"] = z_score(q.get("Delta"), q.get("Delta_se"), ed_c["Delta"])
        rows[ch] = row
    return rows


def main() -> None:
    ed_all = load_json(ED_REF_PATH)

    summary: dict[str, Any] = {
        "ed_reference": str(ED_REF_PATH.relative_to(ROOT)).replace("\\", "/"),
        "existing_higher_dim": {},
        "a100_ed_benchmarks": {},
        "a100_beyond_ed": {},
        "cft_checks": {},
    }

    # ------------------------------------------------------------------
    # PART A: Existing datasets (higher-dimension channels already in repo)
    # ------------------------------------------------------------------
    std_names = [x[0] for x in ANCHORS] + [x[0] for x in STD_HIGHER_DIM]
    print("=" * 108)
    print("PART A: EXISTING HIGHER-DIMENSION CHANNELS IN REPO (CPU projection_scaled & EPYC 9755)")
    print("=" * 108)

    existing_files = [
        ("CPU_N05_dt02", PROJ_DIR / "N05_gstar_dt02.json"),
        ("CPU_N08_Th0656_dt04", PROJ_DIR / "N08_gstar_dt04.json"),
        ("CPU_N11_Th0600_dt04", PROJ_DIR / "N11_gstar_Th0600_dt04.json"),
        ("EPYC_N16_g100", EPYC_DIR / "B_N16_g100_spec.json"),
        ("EPYC_N24_g100", EPYC_DIR / "B_N24_g100_spec.json"),
        ("EPYC_N32_g100", EPYC_DIR / "B_N32_g100_spec.json"),
        ("EPYC_N48_g100", EPYC_DIR / "C_N48_flagship_g100.json"),
    ]
    for tag, path in existing_files:
        if not path.exists():
            continue
        d = load_json(path)
        n = d["n"]
        ext = extract_single_run(d, std_names)
        if str(n) in ed_all:
            ext = compare_against_ed(ext, ed_all[str(n)], std_names)
        summary["existing_higher_dim"][tag] = {
            "path": str(path.relative_to(ROOT)).replace("\\", "/"),
            "N": n,
            "g": d["g"],
            "theta": d["theta"],
            "dt": d["dt"],
            "channels": ext,
        }
        parts = []
        for ch in ("ddphi", "dT", "dJ", "singlet_S", "stress_Tmn", "rho_odd_L2"):
            c = ext.get(ch, {})
            s = fmt_val_se(c.get("Delta"), c.get("Delta_se"), 3)
            if c.get("ed_Delta") is not None:
                s += f"[ED {c['ed_Delta']:.3f}]"
            parts.append(f"{ch}={s}")
        print(f"  {tag:20s} (N={n:2d}, Th={d['theta']:.2f}, dt={d['dt']:.2f}): " + " | ".join(parts))

    # ------------------------------------------------------------------
    # PART B: New USTC0 A100 Higher-Order Spectrum (N=5, 8, 12 vs ED)
    # ------------------------------------------------------------------
    all_target_chs = [x[0] for x in ANCHORS] + [x[0] for x in NEW_CHANNELS] + [x[0] for x in STD_HIGHER_DIM]
    core_chs = [x[0] for x in ANCHORS] + [x[0] for x in NEW_CHANNELS]

    print("\n" + "=" * 108)
    print("PART B: NEW USTC0 A100 HIGHER-ORDER SPECTRUM vs EXACT DIAGONALIZATION (N=5, 8, 12)")
    print("=" * 108)

    bench_specs = [
        ("N05_hess_richardson", 5, "richardson", A100_DIR / "N05_hess_richardson.json", "N=5 dt->0 (0.02+0.01, Hess)"),
        ("N05_richardson", 5, "richardson", A100_DIR / "N05_richardson.json", "N=5 dt->0 (0.02+0.01, C=1024/512)"),
        ("N08_richardson", 8, "richardson", A100_DIR / "N08_richardson.json", "N=8 dt->0 (0.04+0.02, C=1024/512)"),
        ("N08_gstar_dt04_hess", 8, "single", A100_DIR / "N08_gstar_dt04_hess.json", "N=8 dt=0.04 (Th=6.56, Hess incl. t5)"),
        ("N12_Th0624_hess_richardson", 12, "richardson", A100_DIR / "N12_Th0624_hess_richardson.json", "N=12 dt->0 (Th=6.24, Hess incl. t5)"),
        ("N12_gstar_Th0624_dt04_hess", 12, "single", A100_DIR / "N12_gstar_Th0624_dt04_hess.json", "N=12 dt=0.04 (Th=6.24, Hess)"),
        ("N12_gstar_Th0800_dt04", 12, "single", A100_DIR / "N12_gstar_dt04.json", "N=12 dt=0.04 (Th=8.00, aniso=0.0032)"),
    ]

    for tag, n, kind, path, desc in bench_specs:
        if not path.exists():
            continue
        d = load_json(path)
        ext = extract_richardson(d, all_target_chs) if kind == "richardson" else extract_single_run(d, all_target_chs)
        comp = compare_against_ed(ext, ed_all[str(n)], all_target_chs)
        meta: dict[str, Any] = {"path": str(path.relative_to(ROOT)).replace("\\", "/"), "N": n, "kind": kind, "desc": desc}
        if kind == "single":
            meta.update(
                theta=d["theta"],
                dt=d["dt"],
                chains=d["chains"],
                sweeps=d["sweeps"],
                wall_seconds=d["wall_seconds"],
                aniso=d.get("multipoles", {}).get("so5_rel_anisotropy"),
                cross_err=d.get("cross_slice_max_err"),
                E0=d.get("energy"),
                E0_se=d.get("energy_se"),
                ed_E0=ed_all[str(n)]["E0"],
            )
        else:
            e0 = d.get("energy", {})
            meta.update(E0=e0.get("value"), E0_se=e0.get("se"), ed_E0=ed_all[str(n)]["E0"])
        summary["a100_ed_benchmarks"][tag] = {"meta": meta, "channels": comp}

        print(f"\n--- {desc} [{tag}] ---")
        print(f"  {'channel':10s} | {'QMC gap':18s} | {'ED gap':8s} | {'z_gap':7s} | {'QMC Delta':18s} | {'ED Delta':8s} | {'z_Del':7s}")
        for ch in core_chs:
            r = comp[ch]
            zg = f"{r['z_gap']:+6.2f}s" if r.get("z_gap") is not None else "    —  "
            zd = f"{r['z_Delta']:+6.2f}s" if r.get("z_Delta") is not None else "    —  "
            eg = f"{r['ed_gap']:8.4f}" if r.get("ed_gap") is not None else "    —   "
            ed = f"{r['ed_Delta']:8.4f}" if r.get("ed_Delta") is not None else "    —   "
            print(f"  {ch:10s} | {fmt_val_se(r.get('gap'), r.get('gap_se')):18s} | {eg} | {zg} | {fmt_val_se(r.get('Delta'), r.get('Delta_se')):18s} | {ed} | {zd}")

    # Also check standard higher-dim channels from A100 Richardson runs (N=5, 8, 12)
    print("\n--- Standard Higher-Dim Channels from New A100 Runs (vs ED) ---")
    for tag in ("N05_hess_richardson", "N08_richardson", "N12_gstar_Th0800_dt04"):
        if tag not in summary["a100_ed_benchmarks"]:
            continue
        comp = summary["a100_ed_benchmarks"][tag]["channels"]
        print(f"  [{tag}]")
        for ch in ("dT", "ddphi", "dJ", "singlet_S", "stress_Tmn", "rho_odd_L2"):
            r = comp[ch]
            zd = f"{r['z_Delta']:+6.2f}s" if r.get("z_Delta") is not None else "   —  "
            ed = f"{r['ed_Delta']:.4f}" if r.get("ed_Delta") is not None else "  —   "
            print(f"    {ch:11s}: gap={fmt_val_se(r.get('gap'), r.get('gap_se')):18s} | Delta={fmt_val_se(r.get('Delta'), r.get('Delta_se')):18s} | ED={ed} | z={zd}")

    # ------------------------------------------------------------------
    # PART C: Beyond-ED Large Spheres (N=16, 20, 24 at g=1.0, Th=7.20, dt=0.04)
    # ------------------------------------------------------------------
    print("\n" + "=" * 108)
    print("PART C: BEYOND-ED LARGE SPHERES (USTC0 A100 Hessenberg-protected, g=1.00, Th=7.20, dt=0.04)")
    print("=" * 108)
    beyond_files = [
        ("N16_g100_Th0720_dt04_hess", A100_DIR / "N16_g100_Th0720_dt04_hess.json"),
        ("N20_g100_Th0720_dt04_hess", A100_DIR / "N20_g100_Th0720_dt04_hess.json"),
        ("N24_g100_Th0720_dt04_hess", A100_DIR / "N24_g100_Th0720_dt04_hess.json"),
    ]
    for tag, path in beyond_files:
        if not path.exists():
            continue
        d = load_json(path)
        ext = extract_single_run(d, all_target_chs)
        n = d["n"]
        # CFT descendant spacings (using jackknife-uncorrelated upper-bound SE for quick print; exact ratio diff)
        dt3_gap_diff = ext["dt3"]["Delta"] - ext["t3"]["Delta"]
        dt3_se = math.hypot(ext["dt3"]["Delta_se"], ext["t3"]["Delta_se"])
        dt4_gap_diff = ext["dt4"]["Delta"] - ext["t4"]["Delta"]
        dt4_se = math.hypot(ext["dt4"]["Delta_se"], ext["t4"]["Delta_se"])
        dT_diff = ext["dT"]["Delta"] - ext["tensor_T"]["Delta"] if ext["dT"]["Delta"] is not None else None
        summary["a100_beyond_ed"][tag] = {
            "meta": {
                "path": str(path.relative_to(ROOT)).replace("\\", "/"),
                "N": n,
                "g": d["g"],
                "theta": d["theta"],
                "dt": d["dt"],
                "chains": d["chains"],
                "sweeps": d["sweeps"],
                "wall_seconds": d["wall_seconds"],
                "peak_cuda_mem_mib": d.get("peak_cuda_mem_mib"),
                "aniso": d.get("multipoles", {}).get("so5_rel_anisotropy"),
                "cross_err": d.get("cross_slice_max_err"),
                "E0": d["energy"],
                "E0_se": d["energy_se"],
            },
            "channels": ext,
            "cft_spacings": {
                "Delta_dt3_minus_t3": dt3_gap_diff,
                "Delta_dt3_minus_t3_se_uncorr": dt3_se,
                "Delta_dt4_minus_t4": dt4_gap_diff,
                "Delta_dt4_minus_t4_se_uncorr": dt4_se,
                "Delta_dT_minus_T": dT_diff,
            },
        }
        print(
            f"\n--- N={n} (g={d['g']:.2f}, Th={d['theta']:.2f}, dt={d['dt']:.2f}, C={d['chains']}, s={d['sweeps']}, "
            f"wall={d['wall_seconds']:.1f}s, mem={d.get('peak_cuda_mem_mib', 0):.0f}MiB, "
            f"aniso={d.get('multipoles', {}).get('so5_rel_anisotropy', float('nan')):.4f}, cross={d.get('cross_slice_max_err', float('nan')):.2e}) ---"
        )
        for ch in core_chs + ["dT", "ddphi", "dJ", "singlet_S", "stress_Tmn", "rho_odd_L2"]:
            r = ext.get(ch, {})
            print(f"  {ch:11s}: gap={fmt_val_se(r.get('gap'), r.get('gap_se')):18s} | Delta={fmt_val_se(r.get('Delta'), r.get('Delta_se')):18s} | win={r.get('win')}")
        print(f"  CFT descendant check: Delta(dt3)-Delta(t3) = {dt3_gap_diff:.4f} (expected ~1), Delta(dt4)-Delta(t4) = {dt4_gap_diff:.4f} (expected ~1)")

    # ------------------------------------------------------------------
    # PART D: Compact Cross-N Table of Symmetric-Traceless t_1..t_5 & Hooks
    # ------------------------------------------------------------------
    print("\n" + "=" * 108)
    print("PART D: CROSS-N HIGHER-ORDER SCALING DIMENSIONS Delta_O (N=5..24)")
    print("=" * 108)
    rows_cross_n = [
        ("N=5 ED", ed_all["5"]["channels"], True),
        ("N=5 A100 dt->0 (Hess)", summary["a100_ed_benchmarks"]["N05_hess_richardson"]["channels"], False),
        ("N=8 ED", ed_all["8"]["channels"], True),
        ("N=8 A100 dt->0 (t5:dt04)", {
            **summary["a100_ed_benchmarks"]["N08_richardson"]["channels"],
            "t5": summary["a100_ed_benchmarks"]["N08_gstar_dt04_hess"]["channels"]["t5"],
        }, False),
        ("N=12 ED", ed_all["12"]["channels"], True),
        ("N=12 A100 Th=8.0 dt04", summary["a100_ed_benchmarks"]["N12_gstar_Th0800_dt04"]["channels"], False),
        ("N=12 A100 Th=6.24 dt->0", summary["a100_ed_benchmarks"]["N12_Th0624_hess_richardson"]["channels"], False),
        ("N=16 A100 g=1.0 dt04", summary["a100_beyond_ed"]["N16_g100_Th0720_dt04_hess"]["channels"], False),
        ("N=20 A100 g=1.0 dt04", summary["a100_beyond_ed"]["N20_g100_Th0720_dt04_hess"]["channels"], False),
        ("N=24 A100 g=1.0 dt04", summary["a100_beyond_ed"]["N24_g100_Th0720_dt04_hess"]["channels"], False),
    ]
    cols = ["phi_perp", "tensor_T", "t3", "t4", "t5", "dt3", "dt4", "hook_21", "hook_31"]
    header = f"  {'Dataset':25s} | " + " | ".join(f"{c:13s}" for c in cols)
    print(header)
    print("  " + "-" * (len(header) - 2))
    for label, src, is_ed in rows_cross_n:
        vals = []
        for c in cols:
            if is_ed:
                ek = ED_KEY_MAP.get(c, c)
                v = src[ek]["Delta"]
                vals.append(f"{v:13.4f}")
            else:
                r = src.get(c, {})
                vals.append(f"{fmt_val_se(r.get('Delta'), r.get('Delta_se'), 3):>13s}")
        print(f"  {label:25s} | " + " | ".join(vals))

    # Convexity / large-charge check for t_r (r=1..5)
    print("\n--- Large-Charge Convexity Check Delta(t_r) & Ratios Delta(t_r)/r ---")
    for label, src, is_ed in [
        ("N=5 ED", ed_all["5"]["channels"], True),
        ("N=12 ED", ed_all["12"]["channels"], True),
        ("N=16 A100", summary["a100_beyond_ed"]["N16_g100_Th0720_dt04_hess"]["channels"], False),
        ("N=20 A100", summary["a100_beyond_ed"]["N20_g100_Th0720_dt04_hess"]["channels"], False),
        ("N=24 A100", summary["a100_beyond_ed"]["N24_g100_Th0720_dt04_hess"]["channels"], False),
    ]:
        seq = []
        for r_idx, ch in enumerate(("phi_perp", "tensor_T", "t3", "t4", "t5"), start=1):
            ek = ED_KEY_MAP.get(ch, ch)
            v = src[ek]["Delta"] if is_ed else src[ch]["Delta"]
            seq.append((r_idx, v))
        diffs = [seq[i + 1][1] - seq[i][1] for i in range(4)]
        summary["cft_checks"][label] = {
            "Delta_tr": {f"t{r}": v for r, v in seq},
            "first_diffs": diffs,
            "strictly_convex": all(diffs[i + 1] > diffs[i] for i in range(3)),
        }
        print(
            f"  {label:12s}: t1..t5 = {[round(v, 3) for _, v in seq]} | "
            f"step diffs = {[round(x, 3) for x in diffs]} | convex={all(diffs[i+1] > diffs[i] for i in range(3))}"
        )

    out_path = A100_DIR / "higher_order_summary.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved structured summary to {out_path}")


if __name__ == "__main__":
    main()
