"""Run both supplementary CF2 diagnostics, without model or window selection."""
import argparse
import csv
from pathlib import Path

import numpy as np

from frontend import archive, protocol, time_filter, time_pencil
from frontend.masked import STATUS
from . import crossfit_archive, crossfit_synthetic as synth
from .crossfit import PIN


def evaluate(c, w, dt, *, nested=False):
    return dict(single=time_filter.analyze(c[:, 1:, 0, 0], w, dt, nested=nested),
                pencil=time_pencil.analyze(c, w, dt))


def _synthetic():
    summary = {}
    for case, (levels, _) in synth.CASES.items():
        trials = []
        for i in range(6):
            c, w = synth.generate(case, i)
            out = evaluate(c, w, synth.DT)
            # Only score after both estimators have finished.
            l, r = out["single"]["indices"]
            y = synth._signal(case)[:, 0, 0]
            target = np.log(y[l]/y[r])/((r-l)*synth.DT)
            scores = {k: synth._score(out["single"][k], target) for k in ("raw", "filtered")}
            for k in ("two", "three"):
                for t in ("early", "late"):
                    scores[k+"_"+t] = synth._score(out["pencil"][k][t], levels[0])
            trials.append(dict(repeat=i, scores=scores, **out))
        stats = {name: synth._summary([t["scores"][name] for t in trials]) for name in trials[0]["scores"]}
        summary[case] = dict(finite_target=float(target), lowest=levels[0], stats=stats, trials=trials)
    return summary


def _summary(info, data):
    single, pencil = data["single"], data["pencil"]
    row = dict(status=STATUS, n=info["n"], channel=info["channel"], dt=info["dt"],
               chains=info["chains"], gain=single["variance_gain"],
               log_gain_se=(single["log_variance_gain"] or {}).get("se"))
    for key, est in (("raw", single["raw"]), ("filtered", single["filtered"]),
                     ("shift", single["filtered"]["minus_baseline"]),
                     ("drift_change", pencil["three"]["drift"]["minus_baseline"])):
        row[key], row[key+"_se"] = est["value"], est["se"]
    row["filter_warnings"] = "|".join(single["filtered"]["warnings"])
    for method in ("two", "three"):
        for target in ("early", "late", "drift"):
            key = method+"_"+target
            est = pencil[method][target]
            row[key], row[key+"_se"] = est["value"], est["se"]
            row[key+"_failed_deletes"] = len(est["failed_deletes"])
        row[method+"_warnings"] = "|".join(pencil[method]["warnings"])
    return row


def run(source, destination):
    def writer(folder):
        report = dict(schema="cf2/1", status=STATUS, runtime=protocol.runtime(), manifest=PIN,
                      sources={p.name: archive.digest(p) for p in
                               (Path(__file__), Path(crossfit_archive.__file__), Path(synth.__file__),
                                protocol.SOURCE/"docs"/"time_protocol.md")}, cases=[])
        table = []
        for info, c, w in crossfit_archive.load(source, PIN):
            name = f"n{info['n']}_{info['channel']}.json"
            data = evaluate(c, w, info["dt"], nested=True)
            table.append(_summary(info, data))
            archive.write_json(folder/name, dict(status=STATUS, input=info, **data))
            report["cases"].append(dict(file=name, sha256=archive.digest(folder/name)))
        with (folder/"summary.csv").open("x", encoding="utf8", newline="") as stream:
            writer_csv = csv.DictWriter(stream, fieldnames=list(table[0]))
            writer_csv.writeheader()
            writer_csv.writerows(table)
        report["summary_sha256"] = archive.digest(folder/"summary.csv")
        path = folder/"synthetic.json"
        archive.write_json(path, dict(status="SYNTHETIC_ONLY", cases=_synthetic()))
        report.update(synthetic_sha256=archive.digest(path))
        archive.write_json(folder/"report.json", report)
        pin = archive.digest(folder/"report.json")
        archive.atomic(folder/"COMPLETE", pin.encode())
        return pin
    return protocol.publish(destination, writer, source.resolve(strict=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    print(run(args.source, args.destination))
