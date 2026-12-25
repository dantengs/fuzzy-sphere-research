"""Validate and jointly analyze fss_production + fss_high_g_n12_32 equal-time runs."""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import run_cpp_high_rank_spectrum as hr
from cluster.fss_g_cal_analysis import analyze_calibration


def load_dir_validated(directory: Path):
    rows = []
    for path_str in sorted(glob.glob(str(directory / "N*.json"))):
        path = Path(path_str)
        data = json.loads(path.read_text(encoding="utf-8"))
        task = (data.get("provenance") or {}).get("task")
        ops = (data.get("provenance") or {}).get("operators", [])
        if not isinstance(task, dict):
            raise ValueError(f"missing provenance.task in {path}")
        expected = hr.fingerprint(task, ops)
        validated = hr.load_validated(path, expected)
        rows.append(validated)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base-dir", type=Path, required=True)
    parser.add_argument("--extra-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--expect-extra", type=int, default=30)
    parser.add_argument("--expect-base", type=int, default=0)
    parser.add_argument("--collapse-n-min", type=int, default=16)
    parser.add_argument("--bootstrap", type=int, default=200)
    args = parser.parse_args(argv)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    extra_rows = load_dir_validated(args.extra_dir)
    if args.expect_extra and len(extra_rows) < args.expect_extra:
        raise RuntimeError(f"expected >= {args.expect_extra} validated extra rows, found {len(extra_rows)}")
    base_rows = load_dir_validated(args.base_dir) if args.base_dir.is_dir() else []
    if args.expect_base and len(base_rows) < args.expect_base:
        raise RuntimeError(f"expected >= {args.expect_base} validated base rows, found {len(base_rows)}")

    seen = {}
    for row in base_rows + extra_rows:
        t = row["provenance"]["task"]
        key = (int(t["n"]), float(t["g"]), str(t["propagator"]), float(t["dt"]))
        if key in seen:
            raise ValueError(f"duplicate (N, g, prop, dt) entry: {key}")
        seen[key] = row
    all_rows = list(seen.values())
    n12_32_rows = [r for r in all_rows if int(r["provenance"]["task"]["n"]) <= 32]

    summary_index = {
        "base_count": len(base_rows),
        "extra_count": len(extra_rows),
        "combined_count": len(all_rows),
        "n12_32_count": len(n12_32_rows),
        "reports": {},
    }
    for thr, tag in ((0.01, "thr001"), (0.03, "thr003"), (0.05, "thr005")):
        for label, subset in (("all", all_rows), ("n12_32", n12_32_rows), ("high_g_only", extra_rows)):
            if len(subset) < 6:
                continue
            rep = analyze_calibration(
                subset,
                bootstrap=args.bootstrap,
                anisotropy_threshold=thr,
                collapse_n_min=args.collapse_n_min,
            )
            fname = f"fss_frozen_{label}_{tag}.json"
            hr.atomic_json(args.out_dir / fname, rep)
            s = rep.get("summary", {})
            summary_index["reports"][f"{label}_{tag}"] = {
                "file": fname,
                "n_points_total": len(subset),
                "n_points_valid": len(rep.get("points", [])),
                "n_points_excluded": len(rep.get("excluded", [])),
                "status": s.get("status"),
                "gc": s.get("gc"),
                "gc_stat": s.get("gc_stat"),
                "dg": s.get("dg"),
                "invnu": s.get("invnu"),
                "DeltaPhi": s.get("DeltaPhi"),
            }
    hr.atomic_json(args.out_dir / "combined_summary_index.json", summary_index)
    print(json.dumps(summary_index, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
