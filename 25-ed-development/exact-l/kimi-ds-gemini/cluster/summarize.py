#!/usr/bin/env python3
"""Python 3.9: summarize.py CAMPAIGN_ROOT [--output DIR].

Read resources.json and selected top-level runner summary.toml fields. Missing
jobs retain partial measured usage, never complete-run speedups. No dependencies.
"""
import argparse
import csv
import json
from pathlib import Path
import re

SCIENCE_KEYS = {"N", "Ne", "nev", "mode", "workers", "repetitions", "V0_workload",
    "total_completed_valid", "total_requested", "median_batch_wall_seconds",
    "median_batch_cpu_seconds", "median_batch_cpu_utilization_fraction",
    "median_action_wall_seconds", "full_dimension", "compact_dimension", "two_L",
    "q1", "q2", "discrete_sector", "julia_threads", "allocated_cores"}


def science_scalars(path):
    """Only selected top-level JSON-compatible TOML values; not a general parser."""
    values = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if stripped.startswith("["):
            break
        matched = re.fullmatch(r"([A-Za-z_][A-Za-z_0-9]*)\s*=\s*(.+)", stripped)
        if matched and matched[1] in SCIENCE_KEYS:
            values[matched[1]] = json.loads(matched[2])
    return values


def result_row(directory):
    row = dict(job=directory.name, mode="unknown", allocated_cores="", status="missing",
        wall_seconds="", core_seconds="", child_cpu_seconds="", cpu_efficiency="",
        peak_rss_gib="", sampled_tree_rss_peak_gib="",
        sampled_tree_rss_available=False, getrusage_children_maxrss_raw="",
        getrusage_children_maxrss_unit="", getrusage_children_maxrss_available=False,
        median_batch_wall_seconds="", median_batch_cpu_seconds="",
        median_batch_cpu_utilization_fraction="", median_action_wall_seconds="",
        wall_speedup="", batch_speedup="", baseline="", total_completed_valid="",
        total_requested="", N="", Ne="", nev="", two_L="", q1="", q2="",
        discrete_sector="", full_dimension="", compact_dimension="", notes="")
    match = re.fullmatch(r"(inner|outer|batch_inner)_c(\d+)", directory.name)
    if match:
        row.update(mode=match[1], allocated_cores=int(match[2]))
    science, notes = {}, []
    if (directory/"resources.json").exists():
        try:
            resources = json.loads((directory/"resources.json").read_text(encoding="utf-8"))
            for key in ("status", "allocated_cores", "wall_seconds", "core_seconds",
                        "child_cpu_seconds", "cpu_efficiency"):
                row[key] = resources.get(key) if resources.get(key) is not None else ""
            metrics = resources.get("metrics")
            sampled = metrics.get("rss_sampled_tree_peak") if isinstance(metrics, dict) else None
            if isinstance(sampled, dict):
                sampled_value = sampled.get("value")
                sampled_available = sampled.get("available") is True
                row["sampled_tree_rss_available"] = sampled_available
                if (sampled_available and isinstance(sampled_value, (int, float)) and
                        not isinstance(sampled_value, bool) and sampled.get("unit") == "bytes"):
                    row["sampled_tree_rss_peak_gib"] = sampled_value/2**30
                elif sampled_available:
                    notes.append("sampled-tree RSS metric is available but has an unsupported value or unit")
            else:
                # Compatibility for resources.json written before structured metrics.
                sampled_value = resources.get("peak_sampled_aggregate_rss_bytes")
                sampled_available = sampled_value is not None
                row["sampled_tree_rss_available"] = sampled_available
                if (sampled_available and isinstance(sampled_value, (int, float)) and
                        not isinstance(sampled_value, bool)):
                    row["sampled_tree_rss_peak_gib"] = sampled_value/2**30
            # Retain the historical summary column as an alias for sampled /proc tree RSS.
            row["peak_rss_gib"] = row["sampled_tree_rss_peak_gib"]

            high_water = (metrics.get("rss_getrusage_children_high_water")
                if isinstance(metrics, dict) else None)
            if isinstance(high_water, dict):
                raw = high_water.get("value")
                available = high_water.get("available") is True
                unit = high_water.get("unit", "")
            else:
                # Older reports keep the raw value under children_rusage_after.
                after = resources.get("children_rusage_after")
                raw = after.get("maxrss_raw") if isinstance(after, dict) else None
                available = raw is not None
                unit = resources.get("ru_maxrss_units", "")
            row["getrusage_children_maxrss_available"] = available
            if (available and isinstance(raw, (int, float)) and not isinstance(raw, bool)):
                row["getrusage_children_maxrss_raw"] = raw
                row["getrusage_children_maxrss_unit"] = unit
            elif available:
                notes.append("getrusage child high-water metric is marked available but has no numeric value")
            notes.extend(resources.get("warnings", []))
        except (OSError, ValueError, TypeError) as error:
            row["status"] = "unreadable"
            notes.append(str(error))
    if (directory/"summary.toml").exists():
        try:
            science = science_scalars(directory/"summary.toml")
            for key in SCIENCE_KEYS.intersection(row)-{"allocated_cores"}:
                if key in science:
                    row[key] = science[key]
        except (OSError, ValueError, TypeError) as error:
            notes.append("science summary unreadable: " + str(error))
    valid, requested = row["total_completed_valid"], row["total_requested"]
    if row["status"] == "complete" and not (isinstance(valid, int) and
            isinstance(requested, int) and requested > 0 and valid == requested):
        row["status"] = "science_incomplete"
        notes.append("No complete valid/requested scientific count; no speedup computed.")
    row["notes"] = " | ".join(notes)
    row["_signature"] = (row["mode"], science.get("N"), science.get("nev"),
        science.get("repetitions"), tuple(science.get("V0_workload", [])))
    return row


def ratio(a, b):
    return a/b if isinstance(a, (int, float)) and isinstance(b, (int, float)) and b > 0 else ""


def display(value):
    return format(value, ".5g") if isinstance(value, float) else str(value)


def summarize(root, destination):
    directories = {p.parent for name in ("resources.json", "summary.toml") for p in root.rglob(name)}
    directories.update(p for p in root.iterdir() if p.is_dir() and
                       re.fullmatch(r"(inner|outer|batch_inner)_c\d+", p.name))
    rows = [result_row(p) for p in sorted(directories)]
    for row in rows:
        if row["status"] != "complete":
            continue
        baseline = next((b for b in rows if b["status"] == "complete" and
            b["allocated_cores"] == 1 and b["_signature"] == row["_signature"]), None)
        if baseline is None:
            row["notes"] += " No completed one-core baseline with matching mode and workload."
            continue
        row["baseline"] = baseline["job"]
        row["wall_speedup"] = ratio(baseline["wall_seconds"], row["wall_seconds"])
        row["batch_speedup"] = ratio(baseline["median_batch_wall_seconds"], row["median_batch_wall_seconds"])
    destination.mkdir(parents=True, exist_ok=True)
    columns = [k for k in rows[0] if not k.startswith("_")] if rows else ["job", "mode", "status"]
    with (destination/"summary.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    lines = ["# N9 campaign measurements", "",
        "Modes are separate. Scaling speedups require a completed one-core baseline with",
        "matching mode, N, state count, repetitions and coupling workload. Blank means unavailable.",
        "Non-complete rows show partial observed resource usage only. Core-seconds = cores × wall.",
        "RSS metrics are distinct: /proc reports the one-second sampled peak of summed live-tree RSS;",
        "getrusage RUSAGE_CHILDREN reports a cumulative child high-water mark, not a tree sum or delta.",
        "Missing metrics are unavailable, never zero; sampled RSS can miss short peaks and double-count shared pages.", ""]
    for mode in sorted({r["mode"] for r in rows}):
        lines += ["## " + mode, "",
            "| Job | Status | Cores | Wall s | Core-s | CPU efficiency | /proc tree RSS GiB | /proc available | RUSAGE_CHILDREN maxrss | RUSAGE available | Wall speedup | Batch median s | Batch speedup | Valid/requested |",
            "|---|---|---:|---:|---:|---:|---:|---|---:|---|---:|---:|---:|---|"]
        for row in rows:
            if row["mode"] != mode:
                continue
            keys = ("job", "status", "allocated_cores", "wall_seconds", "core_seconds",
                "cpu_efficiency", "sampled_tree_rss_peak_gib", "sampled_tree_rss_available")
            values = [display(row[k]) for k in keys]
            rusage_value = row["getrusage_children_maxrss_raw"]
            rusage_unit = row["getrusage_children_maxrss_unit"]
            rusage_display = (display(rusage_value) + " " + str(rusage_unit)
                if row["getrusage_children_maxrss_available"] else "")
            values.extend([rusage_display, display(row["getrusage_children_maxrss_available"]),
                display(row["wall_speedup"]), display(row["median_batch_wall_seconds"]),
                display(row["batch_speedup"])])
            values.append(str(row["total_completed_valid"])+"/"+str(row["total_requested"]))
            lines.append("| " + " | ".join(values) + " |")
        lines.append("")
    lines += ["## Equal-workload strategy comparison", "",
        "This compares batch_inner and outer at equal cores and workload, separately from scaling speedups.", ""]
    matched = False
    for inner in rows:
        if inner["mode"] != "batch_inner" or inner["status"] != "complete":
            continue
        outer = next((o for o in rows if o["mode"] == "outer" and o["status"] == "complete" and
            o["allocated_cores"] == inner["allocated_cores"] and
            o["_signature"][1:] == inner["_signature"][1:]), None)
        if outer:
            matched = True
            lines.append("- %s / %s: whole-process wall ratio %s; median batch wall ratio %s." %
                (inner["job"], outer["job"], display(ratio(inner["wall_seconds"],outer["wall_seconds"])),
                 display(ratio(inner["median_batch_wall_seconds"],outer["median_batch_wall_seconds"]))))
    if not matched:
        lines.append("No completed matched pair available.")
    lines.append("")
    for row in rows:
        if row["notes"]:
            lines.append("- " + row["job"] + ": " + row["notes"])
    (destination/"summary.md").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print("Wrote", destination/"summary.csv", "and", destination/"summary.md")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    summarize(args.root, args.output or args.root)
