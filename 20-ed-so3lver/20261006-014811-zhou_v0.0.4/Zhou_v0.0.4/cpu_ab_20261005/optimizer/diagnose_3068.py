"""Summarize recorded CPU stages without double-counting nested prepare_all."""
from pathlib import Path
import csv
import json
from collections import defaultdict

HERE = Path(__file__).resolve().parent
RECEIPTS = HERE.parent / "receipts"
rows = list(csv.DictReader((RECEIPTS / "perf_stages.tsv").open(encoding="utf-8"), delimiter="\t"))
groups = defaultdict(list)
for row in rows:
    label = row["label"]
    family = next((prefix for prefix in ("pair_", "space_", "composite_", "eig_", "validate_H_", "validate_C2_") if label.startswith(prefix)), label)
    groups[family].append(row)

def summarize(rs):
    wall = sum(float(r["wall_seconds"]) for r in rs)
    cpu = sum(float(r["process_cpu_seconds"]) for r in rs)
    return dict(count=len(rs), wall_seconds=wall, process_cpu_seconds=cpu,
        average_busy_cores=cpu/wall if wall else None,
        percent_of_256=100*cpu/wall/256 if wall else None,
        gc_seconds=sum(float(r["gc_seconds"]) for r in rs),
        allocated_gib=sum(float(r["allocated_bytes"]) for r in rs)/1024**3,
        selected_workers=sorted({int(r["selected_workers"]) for r in rs}))

summary = {k: summarize(v) for k, v in groups.items()}
children = [r for r in rows if r["label"].startswith(("pair_", "space_", "composite_"))]
child = summarize(children)
prepare = summary["prepare_all"]
gap = dict(wall_seconds=prepare["wall_seconds"]-child["wall_seconds"],
    process_cpu_seconds=prepare["process_cpu_seconds"]-child["process_cpu_seconds"],
    interpretation="Unassigned to child timers; includes build_terms, cache/setup, compilation and timing boundaries. Causal split not measured.")
result = dict(stage_families=summary, prepare_children=child, prepare_unassigned=gap,
    whole_process=json.loads((RECEIPTS/"job3068-scan.json").read_text(encoding="utf-8")),
    caveat="Do not sum prepare_all and its children. Process CPU includes GC, compiler, native workers and possible spin; selected-worker fraction is not useful-work efficiency.")
(HERE/"diagnosis_3068.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps(result,indent=2))
