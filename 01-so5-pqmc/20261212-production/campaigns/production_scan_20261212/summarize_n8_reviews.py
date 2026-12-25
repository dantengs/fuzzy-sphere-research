"""Exploratory comparison of completed N=8 pilot groups; not a production gate."""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILES = {
    "0.5": "n8_g0p5_8groups_20261212.json",
    "0.7": "n8_g0p7_8groups_20261212.json",
    "0.9": "n8_g0p9_8groups_20261212.json",
    "1.0": "n8_8groups_fullreview_20261212.json",
    "1.1": "n8_g1p1_8groups_20261212.json",
}
PAIRS = [("h18", "c18"), ("h23", "c23"), ("h18", "h23"),
         ("c18", "c23"), ("h18", "hd18"), ("c18", "cd18")]
TARGETS = ["energy", "m2", "current_J|0.48:0.8", "phi_perp|0.48:0.8",
           "tensor_T|0.48:0.8"]


def main():
    rows = []
    for coupling, name in FILES.items():
        path = ROOT / "analysis_reports" / name
        report = json.loads(path.read_text(encoding="utf-8"))
        fingerprint = hashlib.sha256(path.read_bytes()).hexdigest()
        for base, other in PAIRS:
            comparison = report["comparisons"][f"{other}_minus_{base}"]
            group = report["groups"][base]
            for target in TARGETS:
                item = comparison.get(target)
                if target in ("energy", "m2"):
                    center = group["scalar_blocks"]["all"][target]["real"]
                else:
                    channel, window = target.split("|")
                    center = group["curves"]["all"][channel]["windows"][window]["gap"]
                if item is None or item.get("se") is None or center in (None, 0):
                    delta = err = z = relative = None
                    state = "UNRESOLVED"
                else:
                    delta, err = item["delta"], item["se"]
                    z = abs(delta) / err if err else None
                    relative = (abs(delta) + 2 * err) / abs(center)
                    state = "PASS" if z is not None and z <= 2.5 and relative <= 0.05 else "UNRESOLVED"
                rows.append(dict(g=coupling, baseline=base, comparison=other,
                    target=target, baseline_value=center, difference=delta, se=err,
                    abs_z=z, upper_fraction=relative, screen=state, source_sha256=fingerprint))
    target = ROOT / "analysis_reports" / "n8_exploratory_5percent_checks.csv"
    if target.exists():
        raise FileExistsError(target)
    with target.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} rows to {target}")


if __name__ == "__main__":
    main()
