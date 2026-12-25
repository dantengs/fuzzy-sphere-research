"""Verify Unix LF on shell/sbatch scripts and generate task-by-task resource predictions."""

import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from cluster.run_epyc9755_campaign import build_tasks
from so5_sphere_qmc.resources import predict_resources


def main():
    for rel in ("cluster/epyc9755_pqmc.sbatch", "cluster/run_remote_tests.sh"):
        p = ROOT / rel
        txt = p.read_text(encoding="utf-8").replace("\r\n", "\n")
        p.write_bytes(txt.encode("utf-8"))
        assert b"\r" not in p.read_bytes(), f"CR found in {p}"

    tcc = json.loads((ROOT / "results/tcc_reference/tcc_unified_N5_12.json").read_text(encoding="utf-8"))["sizes"]
    sm = json.loads((ROOT / "results/local_scaling/scaling_model.json").read_text(encoding="utf-8"))["scaling_model"]
    tasks = build_tasks(tcc, workers=256)

    preds = []
    tot_w = 0.0
    tot_ch = 0.0
    max_ram = 0.0
    for t in tasks:
        pr = predict_resources(
            sm,
            n=t["n"],
            slices=t["slices"],
            warmup=t["warmup"],
            sweeps=t["sweeps"],
            chains=t["chains"],
            workers=t["workers"],
            n_taus=len(t["tau_steps"]) if t["tau_steps"] else 0,
            n_anchors=t["n_anchors"],
            measure_every=t["measure_every"],
            method=t["method"],
            core_speed_factor=0.85,
        )
        pr["task_id"] = t["task_id"]
        pr["campaign"] = t["campaign"]
        preds.append(pr)
        tot_w += pr["predicted_wall_seconds"]
        tot_ch += pr["predicted_core_hours"]
        max_ram = max(max_ram, pr["predicted_aggregate_rss_gib"])

    out = {
        "total_tasks": len(tasks),
        "predicted_wall_minutes": round(tot_w / 60.0, 2),
        "predicted_core_hours": round(tot_ch, 2),
        "predicted_peak_aggregate_rss_gib": round(max_ram, 2),
        "tasks": preds,
    }
    (ROOT / "cluster/campaign_predictions.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(
        f"LF verified! tasks={len(tasks)}, projected_wall={tot_w / 60.0:.2f} min, "
        f"core_h={tot_ch:.2f}, peak_agg_RAM={max_ram:.2f} GiB / 367 GiB"
    )
    for pr in preds:
        if pr["predicted_wall_seconds"] > 80 or pr["n"] >= 24:
            print(
                f"  {pr['task_id']:24s}: wall={pr['predicted_wall_seconds']/60.0:5.2f} min  "
                f"core_h={pr['predicted_core_hours']:6.2f}  RAM={pr['predicted_aggregate_rss_gib']:5.2f} GiB"
            )


if __name__ == "__main__":
    main()
