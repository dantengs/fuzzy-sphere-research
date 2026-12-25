"""Cross-check projected-primary identity, separate from raw energy levels.

Uses the public, frozen continuation implementation without changing its source.
No fits. Energy continuation is evidence for identity, not an overlap proof.
"""
from pathlib import Path
import importlib.util
import hashlib
import json
from collections import defaultdict, Counter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
PIPE = Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline")
SRC = PIPE / "results/blind_v0.3.4_20261023"
CORE = tuple(range(7, 12))


def true(x):
    return str(x).lower() in ("true", "1", "1.0")


def run():
    manifest = json.loads((SRC / "MANIFEST.json").read_text(encoding="utf-8"))
    checks = {}
    for name, expected in manifest["outputs"].items():
        path = SRC / name
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Frozen output SHA mismatch: {name}")
        checks[name] = actual
    (ROOT / "input_checks.json").write_text(json.dumps({"source": str(SRC), "pipeline_version": manifest["pipeline_version"], "all_output_sha_verified": True, "sha256": checks}, indent=2), encoding="utf-8")

    engine_path = PIPE / "publication_v2/raw_tracking.py"
    spec = importlib.util.spec_from_file_location("continuation_engine", engine_path)
    engine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    engine.CORE, engine.SIZES = CORE, tuple(range(5, 12))
    prim = pd.read_csv(SRC / "primaries_per_N.csv")
    modes = pd.read_csv(SRC / "primary_modes_all_copies.csv")
    tracks = pd.read_csv(SRC / "primary_tracks.csv")
    eligible = prim[prim.Delta <= 6.5].copy()
    assert not eligible.phys_id.duplicated().any()
    by_sector = defaultdict(lambda: defaultdict(list))
    for row in eligible.to_dict("records"):
        row["phys_level_key"] = row["phys_id"]
        sector = tuple(int(row[k]) for k in ("C2", "L", "P"))
        by_sector[sector][int(row["N"])].append(row)
    schemes = {}
    for reverse in (False, True):
        for power in (1.0, 0.5):
            tag = f"{'reverse' if reverse else 'forward'}_power{power}"
            terminal = {}
            for by_n in by_sector.values():
                paths, _ = engine._continue_sector(by_n, reverse, power)
                for path in paths:
                    if 11 in path["points"]:
                        terminal[path["points"][11]["phys_level_key"]] = path
            schemes[tag] = terminal

    by_phys = {k: g for k, g in modes.groupby("phys_id")}
    result = []
    for tr in tracks.to_dict("records"):
        group = eligible[eligible.track_id == tr["track_id"]]
        by_n = {int(r["N"]): r for r in group.to_dict("records")}
        reasons = []
        gaps = []
        if not set(CORE).issubset(by_n):
            reasons.append("incomplete_N7_N11")
        else:
            terminal_id = by_n[11]["phys_id"]
            expected = tuple(by_n[n]["phys_id"] for n in CORE)
            for tag, paths in schemes.items():
                path = paths.get(terminal_id, {})
                points = path.get("points", {})
                actual = tuple(points.get(n, {}).get("phys_level_key") for n in CORE)
                if actual != expected:
                    reasons.append(f"identity_disagrees_{tag}")
                    continue
                core_edges = [e for e in path["edges"] if e["from_N"] in CORE and e["to_N"] in CORE]
                assert len(core_edges) == len(CORE)-1
                gaps.extend(float(e["alternative_gap"]) for e in core_edges)
                if any(e["alternative_gap"] <= .05 for e in core_edges):
                    reasons.append(f"alternative_assignment_close_{tag}")
            for n in CORE:
                r = by_n[n]
                copies = by_phys[r["phys_id"]]
                if not copies.stable_kappa_x3.map(true).all():
                    reasons.append(f"kappa_sensitive_N{n}")
                if not copies.in_window.map(true).all() or float(r["Delta"]) > 6.25:
                    reasons.append(f"outside_common_window_N{n}")
        if "{" in str(tr["rep"]):
            reasons.append("SO5_representation_not_uniquely_resolved")
        result.append({
            "track_id": tr["track_id"], "blind_name": tr["blind_name"],
            "rep": tr["rep"], "C2": int(tr["C2"]), "L": int(tr["L"]), "P": int(tr["P"]),
            "accepted_N7_N11": not reasons, "reasons": sorted(set(reasons)),
            "minimum_global_alternative_gap": min(gaps) if gaps else None,
            "frozen_any_ambiguous": true(tr["any_ambiguous"]),
            "per_N": {str(n): {"phys_id": r["phys_id"], "Delta_mode": float(r["Delta"]),
                       "sigma_Delta": float(r["sigma_Delta"]),
                       "dominant_weight": float(r["dominant_weight"]),
                       "stable_kappa_x3": true(r["stable_kappa_x3"])} for n,r in by_n.items()},
        })
    out = {"source": str(SRC), "core": CORE,
           "continuation_source_sha256": hashlib.sha256(engine_path.read_bytes()).hexdigest(),
           "method": "Four energy/QN continuation schemes and global forbidden-edge alternatives; projected modes, not raw eigenlevels",
           "limitation": "No common-Hilbert-space cross-N overlap proof is available; acceptance is diagnostic consistency under these continuation rules",
           "counts": dict(Counter("accepted" if x["accepted_N7_N11"] else "excluded" for x in result)),
           "tracks": result}
    (ROOT / "primary_identity_audit.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(out["counts"])
    print("anchor decisions", {r["blind_name"]: r["reasons"] for r in result if r["blind_name"] in ("5|L0|P-1|b1", "14|L0|P+1|b1", "1|L0|P+1|b2")})


if __name__ == "__main__":
    run()
