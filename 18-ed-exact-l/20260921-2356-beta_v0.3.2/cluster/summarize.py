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
        peak_rss_gib="", median_batch_wall_seconds="", median_batch_cpu_seconds="",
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
            rss = resources.get("peak_sampled_aggregate_rss_bytes")
            row["peak_rss_gib"] = rss/2**30 if rss is not None else ""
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
        "RSS is sampled aggregate RSS; short peaks can be missed and shared pages counted twice.", ""]
    for mode in sorted({r["mode"] for r in rows}):
        lines += ["## " + mode, "",
            "| Job | Status | Cores | Wall s | Core-s | CPU efficiency | RSS GiB | Wall speedup | Batch median s | Batch speedup | Valid/requested |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
        for row in rows:
            if row["mode"] != mode:
                continue
            keys = ("job", "status", "allocated_cores", "wall_seconds", "core_seconds",
                "cpu_efficiency", "peak_rss_gib", "wall_speedup", "median_batch_wall_seconds", "batch_speedup")
            values = [display(row[k]) for k in keys]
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
