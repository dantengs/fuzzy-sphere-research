"""Extract authoritative Tcc v0.2.7 spectra and g-scan observables for N=5..12."""

import csv
import json
from pathlib import Path

TCC_ROOT = Path(r"E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\data")
OUT_PATH = Path(r"e:\AntigravityFiles\DQCP_PQMC\results\tcc_reference\tcc_unified_N5_12.json")

# Quantum number definitions (L, C2, P, skip_ground) for all 9 QMC spectroscopic channels
CHANNEL_QN = {
    "phi": (0, 2, -1, False),
    "dphi": (1, 2, -1, False),
    "ddphi": (2, 2, -1, False),
    "current_J": (1, 3, 1, False),
    "dJ": (2, 3, 1, False),
    "tensor_T": (0, 5, 1, False),
    "dT": (1, 5, 1, False),
    "singlet_S": (0, 0, 1, True),   # first excited (0,0,+1) above ground state
    "stress_Tmn": (2, 0, 1, False),
    "rho_odd_L2": (2, 0, -1, False),
}


def read_csv_rows(path):
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def extract_one_n(n):
    u_dir = TCC_ROOT / f"N{n:02d}" / "unified"
    cal_rows = read_csv_rows(u_dir / "calibration.csv")
    cal = cal_rows[0]
    g_star = float(cal["g"])
    alpha = float(cal["alpha"])
    e0 = float(cal["E0"])
    e_curr = float(cal["E_current"])

    levels = read_csv_rows(u_dir / "levels_dedup.csv")
    parsed_levels = []
    for r in levels:
        parsed_levels.append({
            "L": int(float(r["L"])),
            "C2": int(round(float(r["C2"]))),
            "P": int(round(float(r["P"]))),
            "energy": float(r["energy"]),
            "Delta": float(r["Delta"]),
        })
    parsed_levels.sort(key=lambda x: x["energy"])

    channels = {}
    for name, (ell, c2, par, skip_first) in CHANNEL_QN.items():
        matches = [x for x in parsed_levels if x["L"] == ell and x["C2"] == c2 and x["P"] == par]
        idx = 1 if skip_first else 0
        if len(matches) > idx:
            st = matches[idx]
            channels[name] = {
                "L": ell,
                "C2": c2,
                "P": par,
                "energy": st["energy"],
                "gap": st["energy"] - e0,
                "Delta": st["Delta"],
                "second_energy": matches[idx + 1]["energy"] if len(matches) > idx + 1 else None,
                "second_gap": (matches[idx + 1]["energy"] - e0) if len(matches) > idx + 1 else None,
            }
        else:
            channels[name] = None

    # m^2_component at g_star and across fixed-g grid from gscan_fig3.csv
    fig3_rows = read_csv_rows(u_dir / "gscan_fig3.csv")
    g_scan = {}
    m2_gstar = None
    for r in fig3_rows:
        gv = float(r["g"])
        if r.get("is_gstar", "").lower() == "true" or abs(gv - g_star) < 1e-6:
            m2_gstar = float(r["m2_component"])
        g_key = f"{gv:.4f}"
        if any(abs(gv - tgt) < 1e-5 for tgt in (0.6, 0.8, 0.9, 1.0, 1.1, 1.2)):
            g_scan[f"{round(gv, 2):.2f}"] = {
                "g": gv,
                "E0": float(r["E0"]),
                "E_phi": float(r["E_phi"]),
                "gap_phi": float(r["gap_phi"]),
                "m2_component": float(r["m2_component"]),
                "operators": {},
            }

    # Detailed fixed-g spectrum from gscan_stfig5.csv
    st5_path = u_dir / "gscan_stfig5.csv"
    if st5_path.exists():
        for r in read_csv_rows(st5_path):
            gv = float(r["g"])
            matched = [tgt for tgt in (0.6, 0.8, 0.9, 1.0, 1.1, 1.2) if abs(gv - tgt) < 1e-5]
            if not matched:
                continue
            gk = f"{matched[0]:.2f}"
            if gk not in g_scan:
                g_scan[gk] = {"g": gv, "E0": None, "operators": {}}
            op_name = r["operator"]
            e_val = float(r["E"])
            d_val = float(r["Delta"])
            if op_name == "E0":
                g_scan[gk]["E0"] = e_val
            else:
                g_scan[gk]["operators"][op_name] = {
                    "energy": e_val,
                    "Delta": d_val,
                }
        for gk, item in g_scan.items():
            e0_g = item.get("E0")
            if e0_g is not None:
                for op_name, op_d in item["operators"].items():
                    op_d["gap"] = op_d["energy"] - e0_g
                if "J" in item["operators"] and item["operators"]["J"]["gap"] > 0:
                    item["alpha"] = 2.0 / item["operators"]["J"]["gap"]

    return {
        "N": n,
        "g_star": g_star,
        "alpha": alpha,
        "E0": e0,
        "E_current": e_curr,
        "m2_component": m2_gstar,
        "channels_gstar": channels,
        "g_scan": g_scan,
    }


def main():
    out = {"source": str(TCC_ROOT), "sizes": {}}
    for n in range(5, 13):
        info = extract_one_n(n)
        out["sizes"][str(n)] = info
        ch = info["channels_gstar"]
        print(
            f"N={n:2d} g*={info['g_star']:.6f} E0={info['E0']:.6f} m2={info['m2_component']:.6f} "
            f"alpha={info['alpha']:.6f} | dE_phi={ch['phi']['gap']:.4f} dE_J={ch['current_J']['gap']:.4f} "
            f"dE_T={ch['tensor_T']['gap']:.4f} dE_S={ch['singlet_S']['gap']:.4f} "
            f"(Delta_S={ch['singlet_S']['Delta']:.4f})"
        )
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
