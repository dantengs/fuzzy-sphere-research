from collections import defaultdict
from pathlib import Path
from statistics import median


ROOT = Path(__file__).with_name("results_2850")


def read(variant):
    stages = defaultdict(list)
    order = []
    finals = []
    for line in (ROOT / f"2850-{variant}.tsv").read_text().splitlines():
        fields = line.split("\t")
        if fields[0] == "STAGE":
            _, run, name, wall, cpu, rss, hwm, allocated, exact, physical = fields
            if name not in stages:
                order.append(name)
            stages[name].append(
                dict(run=run, wall=float(wall), cpu=float(cpu), rss=int(rss),
                     hwm=int(hwm), allocated=int(allocated), exact=exact,
                     physical=physical)
            )
        elif fields[0] == "FINAL":
            finals.append(fields[1:])
    return stages, order, finals


old, order, old_final = read("original")
new, new_order, new_final = read("patched")
assert order == new_order, "stage order differs"
assert [x[0] for x in old_final] == ["warmup", "1", "2", "3"]
assert [x[0] for x in new_final] == ["warmup", "1", "2", "3"]
assert [x[1:] for x in old_final] == [x[1:] for x in new_final]

print("stage\told_ms\tnew_ms\tspeedup\told_cpu_s\tnew_cpu_s\tphysical_hash_equal\texact_hash_equal")
physical_mismatches = []
exact_mismatches = []
for name in order:
    a = {row["run"]: row for row in old[name]}
    b = {row["run"]: row for row in new[name]}
    assert set(a) == set(b) == {"warmup", "1", "2", "3"}, name
    physical_equal = all(a[k]["physical"] == b[k]["physical"] for k in a)
    exact_equal = all(a[k]["exact"] == b[k]["exact"] for k in a)
    if not physical_equal:
        physical_mismatches.append(name)
    if not exact_equal:
        exact_mismatches.append(name)
    aa = [a[str(i)] for i in range(1, 4)]
    bb = [b[str(i)] for i in range(1, 4)]
    wall_a = median(x["wall"] for x in aa)
    wall_b = median(x["wall"] for x in bb)
    cpu_a = median(x["cpu"] for x in aa)
    cpu_b = median(x["cpu"] for x in bb)
    print(f"{name}\t{wall_a*1000:.3f}\t{wall_b*1000:.3f}\t{wall_a/wall_b:.2f}\t{cpu_a:.3f}\t{cpu_b:.3f}\t{physical_equal}\t{exact_equal}")

for variant, stages in (("original", old), ("patched", new)):
    for run in ("1", "2", "3"):
        selected = [next(row for row in stages[name] if row["run"] == run) for name in order]
        print(f"SUMMARY\t{variant}\trun={run}\tstage_wall_s={sum(x['wall'] for x in selected):.3f}"
              f"\tstage_cpu_s={sum(x['cpu'] for x in selected):.3f}"
              f"\tmax_rss_kib={max(x['rss'] for x in selected)}"
              f"\tmax_hwm_kib={max(x['hwm'] for x in selected)}")

print("PHYSICAL_MISMATCHES", physical_mismatches)
print("EXACT_MISMATCHES", exact_mismatches)
