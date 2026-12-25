"""Timing, memory and tail diagnostics kept outside all numerical pass conditions."""
import csv
from pathlib import Path
import math
import numpy as np

from curves import ROOT, save, read
import usage

MC = ROOT/"mc"


def timings():
    usage.root = MC
    # The original report requires a fully concurrent sample. If the launches
    # had no common slot, keep lower-coverage observed totals explicitly separate.
    slots = {}
    for p in range(5):
        with (MC/f"run{p}.rss.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                if row["sample"]=="periodic":
                    slots.setdefault(row["slot_ns"],{})[p] = row
    if not any(len(s)==5 for s in slots.values()):
        seen = [dict(utc=next(iter(s.values()))["scheduled_utc"], nodes=len(s),
                     rss_kib=sum(int(x["rss_kib"]) for x in s.values())) for s in slots.values()]
        usage.traces = lambda: dict(common_slots=0, peak_common=None, slots=len(slots),
                 peak_observed=max(seen,key=lambda s:s["rss_kib"],default=None),
                 note="Incomplete overlap. Shared pages repeat. Sampling may miss peaks.")
    report = usage.report()
    for stage in ("continuum","step","c","gate","mc","mc/aggregate","mc/pred","raw","spectra"):
        for source in (ROOT/stage).glob("*.time.json"):
            if source.name.startswith("run") or source.name in ("aggregate.time.json","predict.time.json"):
                continue
            v = read(source)
            report["phase"][str(source.relative_to(ROOT))] = dict(
                wall_s=v["wall_s"], cpu_s=v["cpu_sys_s"]+v["cpu_user_s"],rusage_maxrss_kib=v["rss_kib"])
    save(ROOT/"resources/report.json",report)


def tail():
    with (ROOT/"raw/elements.csv").open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["family"]=="True"]
    meta = read(MC/"aggregate/meta.json")
    data = {k:meta[k] for k in ("chains","measurements","unique_fields","mean_weight",
                                  "chain_kish","kish","mean_acceptance")}
    for field,scale in (("largest_h2_share",None), ("split_rhat",None), ("median_tau_int",None),
                        ("short_chains",None), ("jk_bias","SE"), ("max_loo_shift","SE"),
                        ("third_minus_first","third_se")):
        values = []
        for r in rows:
            if not r[field] or (scale and (not r[scale] or float(r[scale])<=0)):
                continue
            value = abs(float(r[field]))/(float(r[scale]) if scale else 1.)
            if math.isfinite(value):
                values.append((value, r))
        key = field+("_over_"+scale if scale else "")
        if not values:
            data[key] = dict(count=0)
            continue
        peak,r = max(values,key=lambda x:x[0])
        data[key] = dict(count=len(values),median=float(np.median([v for v,_ in values])),
                         maximum=peak,at=[r["channel"],r["part"],r["tau"]])
    save(ROOT/"resources/tails.json", dict(diagnostic_only=True,fields=data))


if __name__=="__main__":
    timings()
    tail()
