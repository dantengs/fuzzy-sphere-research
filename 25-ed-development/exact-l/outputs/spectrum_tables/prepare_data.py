import csv
import json
from pathlib import Path

ROOT = Path(r"X:\research\fuzzy sphere计算优化\outputs\spectrum_tables")
SPEC = Path(r"X:\research\fuzzy sphere计算优化\.agent-worktrees\So5SpectrumExtrapolation_20260925\analysis\so5_spectrum_extrapolation_20260925\results")
OPE = Path(r"X:\research\fuzzy sphere计算优化\.agent-worktrees\ope-extrapolation-20260925\review\ope_extrapolation_20260925")


def rows(path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def num(value):
    if value is None or value == "":
        return None
    return float(value)


identity = rows(SPEC / "identity_and_sensitivity.csv")
comparison = {r["key"]: r for r in rows(SPEC / "comparison.csv")}
levels = {(r["key"], int(r["n"])): r for r in rows(SPEC / "channel_levels.csv")}
n5 = {r["key"]: r for r in rows(SPEC / "n5_core_sensitivity.csv")}

labels = {
    "C2=2|L=0|r=001": "φ",
    "C2=5|L=0|r=001": "T14",
    "C2=0|L=0|r=002": "S",
    "C2=2|L=1|r=003": "高激发 C2=2,L=1,r3",
    "C2=5|L=0|r=003": "高激发 C2=5,L=0,r3",
    "C2=0|L=0|r=001": "基态（标定）",
    "C2=3|L=1|r=001": "J（标定）",
    "C2=0|L=2|r=001": "应力态（调耦合）",
}
main_keys = list(labels)
tier_order = {
    "A_symmetry_supported_narrow": 0,
    "B_symmetry_supported_model_sensitive": 1,
    "C_symmetry_supported_unstable_fit": 2,
    "order_statistic_only_no_N11_parity_or_track_identity": 3,
    "calibration_anchor_not_independent": 4,
}
tier_zh = {
    "A_symmetry_supported_narrow": "A：低态相对稳定",
    "B_symmetry_supported_model_sensitive": "B：身份支持、拟合敏感",
    "C_symmetry_supported_unstable_fit": "C：身份支持、外推不稳",
    "order_statistic_only_no_N11_parity_or_track_identity": "仅能量序统计量",
    "calibration_anchor_not_independent": "标定量，非独立检验",
}


def spectrum_record(r):
    key = r["key"]
    c = comparison[key]
    record = {
        "name": labels.get(key, key),
        "key": key,
        "tier": tier_zh[r["tier"]],
        "tier_code": r["tier"],
        "reason": r["reason"].replace(";", "；"),
        "c2": int(c["c2"]),
        "L": int(c["L"]),
        "ordinal": int(c["ordinal"]),
        "N5_conditional": num(n5.get(key, {}).get("delta_N5")),
        "N5_note": "条件验收，仅敏感性" if key in n5 else "",
        "N10": num(c["delta_N10"]),
        "N11": num(r["delta_N11"]),
        "invN_le10": num(r["Nle10_linear_intercept"]),
        "invN_le11": num(r["Nle11_linear_intercept"]),
        "invSqrt_le11": num(r["Nle11_sqrt_intercept"]),
        "new_point_shift": num(r["N11_intercept_shift"]),
        "heldout_N11_error": num(r["N11_prediction_error"]),
        "cross_low": num(r["cross_model_envelope_low"]),
        "cross_high": num(r["cross_model_envelope_high"]),
        "cross_width": num(r["cross_model_envelope_width"]),
        "parity_old": r["v4_parity"],
        "parity_N11": "未测" if r["N11_physical_parity"] == "unmeasured" else r["N11_physical_parity"],
        "old_K_supported": r["N6to10_K_primary_supported"] == "True",
        "min_gap_E": num(r["min_same_channel_gap_E"]),
    }
    for n in range(6, 12):
        rec = levels.get((key, n))
        if rec is None:
            raise ValueError(f"Missing N={n} for {key}")
        record[f"N{n}"] = num(rec["delta"])
    if abs(record["N10"] - num(c["delta_N10"])) > 1e-10:
        raise ValueError(f"N10 join mismatch for {key}")
    return record


spectra = [spectrum_record(r) for r in identity]
spectra.sort(key=lambda r: (tier_order[r["tier_code"]], r["N11"], r["key"]))
by_key = {r["key"]: r for r in spectra}
main_spectrum = [by_key[key] for key in main_keys]

ope_points = rows(OPE / "input_points.csv")
ope_fit_rows = rows(OPE / "fit_results.csv")
ope_predictions = rows(OPE / "n11_predictions.csv")
ope_names = {
    "phi_phi_S": "fφφS",
    "phi_phi_J": "fφφJ",
    "phi_phi_T14": "fφφT14",
    "phi_phi_stress": "fφφ应力",
    "phi_phi_S_over_T14": "fφφS / fφφT14",
}
fits = {(r["channel"], int(r["endpoint_N"]), r["model"], r["sizes"]): r for r in ope_fit_rows}
pred = {(r["channel"], r["model"], r["training_sizes"]): r for r in ope_predictions}
points = {(r["channel"], int(r["N"])): r for r in ope_points}
ope = []
for channel, name in ope_names.items():
    record = {"channel": channel, "name": name, "N5_note": "敏感性，不入主拟合"}
    for n in range(5, 12):
        record[f"N{n}"] = num(points[(channel, n)]["value"])
    for model, alias in (("a+b/N", "invN"), ("a+b/sqrt(N)", "invSqrt")):
        for endpoint in (10, 11):
            sizes = ";".join(str(n) for n in range(6, endpoint + 1))
            fit = fits[(channel, endpoint, model, sizes)]
            record[f"{alias}_le{endpoint}"] = num(fit["a_infinity"])
            record[f"{alias}_rmse_le{endpoint}"] = num(fit["rmse"])
        p = pred[(channel, model, "6;7;8;9;10")]
        record[f"{alias}_heldout_N11_error"] = num(p["n11_residual"])
    record["model_gap_le11"] = record["invSqrt_le11"] - record["invN_le11"]
    ope.append(record)

unfitted = [
    {"name": "SSS", "type": "OPE", "N10": 0.24773865736933945, "N11": 0.3101597140128405,
     "status": "不能外推", "reason": "N6–9旧局域算符校准错误；只有N10/11可信点"},
    {"name": "STT（singlet对角）", "type": "OPE", "N10": 0.791736378547114, "N11": 0.7813589849700264,
     "status": "不能外推", "reason": "N6–9旧应力响应校准错误；只有N10/11可信点"},
    {"name": "STT（张量交叉）", "type": "OPE", "N10": 0.777605463269052, "N11": 0.772858057530762,
     "status": "不能外推", "reason": "缺N6–9同定义安全复核"},
    {"name": "TTT（trace约定）", "type": "OPE", "N10": 2.64425518847265, "N11": 2.60292190372325,
     "status": "不能可靠外推", "reason": "旧N6–9张量路径缺同尺寸安全重放"},
    {"name": "TTT（isometric约定）", "type": "OPE", "N10": 3.07234689242314, "N11": 3.02432195537959,
     "status": "不能可靠外推", "reason": "与trace只差固定约定因子，不是独立系数"},
]
snapshot_path = Path(r"X:\research\SO5 DQCP fuzzy sphere\optimization\n10_publication_bundle_inputs_20260909\v4\ope\input_snapshot.csv")
snapshot = {int(r["nm"]): r for r in rows(snapshot_path)}
for name, kind, column, status, reason in [
    ("ΔT′（投影）", "谱诊断", "delta_tprime_projected", "无N11对照",
     "旧投影态并非精确H本征态；N11缺对应KK投影"),
    ("fφφT′（投影）", "OPE", "f_phi_phi_tprime_projected", "无N11对照",
     "N6–10旧投影OPE存在；N11缺对应KK投影"),
]:
    rec = {"name": name, "type": kind, "N11": None, "status": status, "reason": reason}
    for n in range(6, 11):
        rec[f"N{n}"] = num(snapshot[n][column])
    unfitted.append(rec)

if len(spectra) != 88 or len(ope) != 5:
    raise ValueError(f"Unexpected counts: spectra={len(spectra)}, OPE={len(ope)}")
for key in ("C2=2|L=0|r=001", "C2=5|L=0|r=001", "C2=0|L=0|r=002"):
    assert by_key[key]["N11"] is not None

out = {
    "spectra": spectra,
    "main_spectrum": main_spectrum,
    "ope": ope,
    "unfitted_ope": unfitted,
    "source_paths": {
        "spectrum": str(SPEC / "identity_and_sensitivity.csv"),
        "spectrum_levels": str(SPEC / "channel_levels.csv"),
        "spectrum_n5": str(SPEC / "n5_core_sensitivity.csv"),
        "ope_points": str(OPE / "input_points.csv"),
        "ope_fits": str(OPE / "fit_results.csv"),
        "ope_predictions": str(OPE / "n11_predictions.csv"),
        "historical_tprime": str(snapshot_path),
    },
}
(ROOT / "workbook_data.json").write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
print(f"spectra={len(spectra)} main={len(main_spectrum)} ope={len(ope)}")
