"""Reanalyse the pinned dual-operator archive. No blind or ED output format."""
import argparse
import csv
from pathlib import Path
from time import perf_counter

from frontend import archive, crossfit, protocol
from frontend.masked import STATUS
from . import crossfit_archive

PIN = "92c10e6319b33d822c9872dc9164627f6124df052a6c2c39b6a57d694e12da47"


def _gain(base, new):
    if (base["se"] and new["se"] and
            all("unresolved_error" not in r["warnings"] for r in (base, new))):
        return (base["se"]/new["se"])**2


def _rows(info, result):
    cost = info["wall_s"]/(info["wall_s"]+info["probe_s"])
    proj = result["projection"]
    families = [("center", proj["center"]), ("uniform", proj["uniform"]),
                ("odd_control", {k: info["odd_control"][k] for k in ("raw", "corrected")}),
                ("spectrum", result["spectrum"])]
    for family, methods in families:
        spectral = family == "spectrum"
        for name, row in methods.items():
            baseline = methods["half_K2_full" if spectral else "raw"]
            gain = _gain(baseline, row)
            paid = not spectral and name not in ("raw", "raw_gls")
            metric = row.get("prediction" if spectral else "drift", dict(value=None, se=None))
            yield dict(n=info["n"], channel=info["channel"], family=family, method=name,
                       value=row["value"], se=row["se"], delta=row["minus_baseline"]["value"],
                       delta_se=row["minus_baseline"]["se"], fold_diff=row["fold_difference"]["value"],
                       fold_diff_se=row["fold_difference"]["se"], variance_gain=gain,
                       time_gain=gain*cost if gain and paid else gain,
                       gain_vs_gevp=_gain(methods["gevp"], row) if "gevp" in methods else None,
                       drift=None if spectral else metric["value"], prediction=metric["value"] if spectral else None,
                       metric_se=metric["se"], failed_deletes=len(row["failed_deletes"]),
                       failed_pipeline_rows=len(row["failed_rows"]) if spectral else None,
                       warned_pipeline_rows=len(row["warned_rows"]) if spectral else None,
                       warnings="|".join(row["warnings"]), status=STATUS)


def run(source, destination):
    source = source.resolve(strict=True)

    def writer(folder):
        start = perf_counter()
        inputs = crossfit_archive.load(source, PIN)
        report = dict(status=STATUS, schema="cf1-archive/1", manifest=PIN, runtime=protocol.runtime(),
                      sources={p.name: archive.digest(p) for p in
                               (Path(__file__), Path(crossfit_archive.__file__),
                                protocol.SOURCE/"docs"/"crossfit_protocol.md")},
                      import_seconds=perf_counter()-start, units="V0 except fits and v4_per_step",
                      samples="A,B in hash order, 16 contiguous deletion groups each", cases=[])
        rows = []
        for info, c, w in inputs:
            name = f"n{info['n']}_{info['channel']}.json"
            before = perf_counter()
            result = crossfit.analyze(c, w, info["dt"])
            seconds = perf_counter()-before
            rows.extend(_rows(info, result))
            archive.write_json(folder/name, dict(status=STATUS, input=info, **result))
            report["cases"].append(dict(file=name, sha256=archive.digest(folder/name), seconds=seconds))
            print(name, round(seconds, 2), flush=True)
        table = folder/"summary.csv"
        with table.open("x", encoding="utf-8", newline="") as stream:
            out = csv.DictWriter(stream, fieldnames=list(rows[0]))
            out.writeheader()
            out.writerows(rows)
        report.update(summary_sha256=archive.digest(table), elapsed_seconds=perf_counter()-start)
        archive.write_json(folder/"report.json", report)
        pin = archive.digest(folder/"report.json")
        archive.atomic(folder/"COMPLETE", pin.encode())
        return pin

    return protocol.publish(destination, writer, source)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    print(run(args.archive, args.out))
