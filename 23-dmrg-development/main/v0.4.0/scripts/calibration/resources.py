"""Summarize a locally archived batch of Slurm receipts and per-process samples.

Run in a directory containing one or more named archives. No solver dependencies.
All intervals are in seconds. Report the sampled concurrent RSS separately from
the larger of each worker's wait4 and /proc high-water marks and their active sum.
"""
import csv
import hashlib
from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
import re
import sys

CST = timezone(timedelta(hours=8))


def require(p, error):
    if not p:
        raise ValueError(error)


def stamp(t):
    return datetime.fromtimestamp(t, CST).isoformat(timespec="seconds")


def validate_archive(folder):
    """Check the original file list and all submitted jobs before aggregating times."""
    manifest = folder/"receipts.sha256"
    expected = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        checksum, name = line.split("  ", 1)
        path = folder/name
        require(path.resolve().is_relative_to(folder.resolve()) and path not in expected,
                f"invalid archive member {name}")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == checksum,
                f"receipt mismatch {path}")
        expected.add(path)
    actual = {p for p in folder.rglob("*") if p.is_file() and p != manifest}
    require(actual == expected, f"unlisted or missing files in {folder}: {actual ^ expected}")
    ids = []
    for line in (folder/"submissions").read_text().splitlines():
        fields = line.split()
        # The small independent QA list has no timestamp.
        job = fields[0] if fields[0].isdigit() else fields[1]
        require(job.isdigit() and job not in ids, f"invalid job or duplicate submission {line}")
        ids.append(job)
    require(ids, f"empty archive {folder}")
    return set(ids)


def load(folder, *, exceptions=None):
    """Verify all receipts. Failed attempts require an explicit job, state and exit code."""
    submitted = validate_archive(folder)
    exceptions = exceptions or {}
    require(set(exceptions)<=submitted and all(s!="COMPLETED" for s,_ in exceptions.values()),
            "unrecognized attempt list")
    results = []
    for file in sorted(folder.glob("**/logs/[0-9]*.final")):
        raw = file.read_text()
        meta = dict(re.findall(r"(?:^|\s)([a-zA-Z/]+)=([^\s]*)",raw.split(" Command=")[0]))
        job = meta["JobId"]
        state,code = exceptions.get(job,("COMPLETED","0:0"))
        require(job == file.stem and meta["JobState"] == state and
                meta["ExitCode"] == code, f"inspect incomplete job {file}")
        def ts(key):
            return datetime.fromisoformat(meta[key]).replace(tzinfo=CST).timestamp()
        sub, start, end = [ts(k) for k in ("SubmitTime","StartTime","EndTime")]
        cores = int(meta["CPUs/Task"])
        stages = []
        for timing in sorted(file.parent.glob(job+"-*.json")):
            s = json.loads(timing.read_text())
            require(s["job"] == job and (s["returncode"] == 0 or job in exceptions) and s["node"] == meta["BatchHost"]
                    and s["cores"] == cores and start-5 <= s["start"] <= s["finish"] <= end+5
                    and abs(s["finish"]-s["start"]-s["elapsed"]) < 2., f"stage mismatch {timing}")
            samples = [tuple(map(float,x.split())) for x in timing.with_suffix(".rss").read_text().splitlines()]
            require(samples and all(s["start"]-.01 <= t <= s["finish"]+.01 and rss <= peak
                                   for t,rss,peak in samples), f"bad VmRSS samples {timing}")
            # Linux wait4 and /proc can disagree slightly, including VmRSS > ru_maxrss.
            # Keep both readings and never place a recorded RSS above its reported maximum.
            s["ru_peak_kib"] = s["peak_kib"]
            s["proc_hwm_kib"] = int(max(hwm for _,_,hwm in samples))
            s["peak_kib"] = max(s["ru_peak_kib"],s["proc_hwm_kib"])
            s["samples"] = samples
            stages.append(s)
        require(stages or job in exceptions, "missing stage receipts for "+job)
        stages.sort(key=lambda x:x["start"])
        require(all(a["finish"] <= b["start"] for a,b in zip(stages,stages[1:])), job)
        summary = dict(batch=folder.name, job=job, name=meta["JobName"], node=meta["BatchHost"],
                       ncores=cores, slurm_cpu=int(meta["NumCPUs"]), submitted=stamp(sub),
                       start=stamp(start), end=stamp(end), queued_s=int(start-sub),
                       elapsed_s=int(end-start), physical_core_s=int((end-start)*cores),
                       peak_kib=max((x["peak_kib"] for x in stages),default=None),
                       peak_stage=max(stages,key=lambda x:x["peak_kib"])["stage"] if stages else None,
                       cpu_s=sum(x["cpu_s"] for x in stages),
                       stage_s=sum(x["elapsed"] for x in stages),
                       read_blocks=sum(x["input_blocks"] for x in stages),
                       write_blocks=sum(x["output_blocks"] for x in stages))
        if exceptions:
            summary.update(state=state, exit_code=code, worker_record=bool(stages))
        if not stages:
            for k in ("cpu_s","stage_s","read_blocks","write_blocks"):
                summary[k] = None
        results.append((summary, sub, start, end, stages))
    completed = {r[0]["job"] for r in results}
    require(completed == submitted and len(results) == len(submitted),
            f"missing or extra final receipts in {folder}: {completed ^ submitted}")
    return results


def union_length(segments):
    elapsed, last = 0., 0.
    for a,b in sorted(segments):
        elapsed += max(b-max(a,last),0.)
        last = max(last,b)
    return elapsed


def trace(stages):
    # Zero-order hold of each worker's RSS. Stop counting as soon as the process exits.
    events = []
    for i,s in enumerate(stages):
        begin, end = s["start"], s["finish"]
        events.append((begin,i,0,0,s["peak_kib"],s["cores"]))
        # Sample timestamps are rounded to milliseconds. Never extend RSS beyond a worker's lifetime.
        events.extend((min(end,max(begin,t)),i,1,rss,s["peak_kib"],s["cores"])
                      for t,rss,_ in s["samples"])
        events.append((end,i,2,0,0,0))
    now = {}
    for t,i,_,rss,upper,cores in sorted(events):
        now[i] = (rss,upper,cores)
        yield (t, *(sum(x[j] for x in now.values()) for j in range(3)))


def summarize(jobs):
    stages = [s for _,_,_,_,items in jobs for s in items]
    peak, bound, max_cores, when = 0., 0., 0, None
    for t,total,upper,cores in trace(stages):
        if total > peak:
            peak, when = total, t
        bound = max(bound, upper)
        max_cores = max(max_cores,cores)
    require(peak <= bound, "RSS exceeded the combined recorded peaks")
    span_start, span_end = min(x[1] for x in jobs),max(x[3] for x in jobs)
    sample_gaps = [b-a for s in stages for a,b in zip(
        [s["start"]]+[x[0] for x in s["samples"]], [x[0] for x in s["samples"]]+[s["finish"]])]
    require(stages, "no worker measurements in this group")
    high = max(stages, key=lambda x:x["peak_kib"])
    return dict(jobs=sorted(int(x[0]["job"]) for x in jobs), submitted=stamp(span_start), end=stamp(span_end),
                submit_to_end_s=span_end-span_start, first_start_to_end_s=span_end-min(x[2] for x in jobs),
                slurm_active_union_s=union_length((x[2],x[3]) for x in jobs),
                all_job_s=sum(x[0]["elapsed_s"] for x in jobs),
                stage_union_s=union_length((s["start"],s["finish"]) for s in stages),
                stage_sum_s=sum(s["elapsed"] for s in stages), cpu_s=sum(s["cpu_s"] for s in stages),
                physical_core_h=sum(x[0]["physical_core_s"] for x in jobs)/3600,
                max_active_worker_cores=max_cores,
                max_process_gib=high["peak_kib"]/2**20, peak_job=high["job"], peak_stage=high["stage"],
                max_ru_peak_gib=max(s["ru_peak_kib"] for s in stages)/2**20,
                max_proc_hwm_gib=max(s["proc_hwm_kib"] for s in stages)/2**20,
                concurrent_sample_gib=peak/2**20, concurrent_stamp=stamp(when),
                concurrent_stage_bound_gib=bound/2**20, max_gap_s=max(sample_gaps),
                io_input_blocks=sum(x[0]["read_blocks"] for x in jobs) if all(x[-1] for x in jobs) else None,
                io_output_blocks=sum(x[0]["write_blocks"] for x in jobs) if all(x[-1] for x in jobs) else None)


def write_csv(path, entries):
    with path.open("x", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(entries[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(entries)


def main(out, *folders):
    jobs = sorted((x for f in folders for x in load(Path(f))),key=lambda x:int(x[0]["job"]))
    require(jobs and len(set(r[0]["job"] for r in jobs)) == len(jobs), "no jobs or duplicates")
    groups = {"all": jobs}
    for x in jobs:
        r = x[0]
        name = r["name"]
        groups.setdefault(r["batch"],[]).append(x)
        for s in ("lo", "hi", "confirm", "wider", "pilot"):
            if name in {f"{p}-{s}-{role}" for p in ("g10","gs6") for role in ("pair","current","stress")}:
                groups.setdefault("point_"+s,[]).append(x)
                if s not in ("wider","pilot"):
                    groups.setdefault("three_points",[]).append(x)
                if s in ("lo","hi"):
                    groups.setdefault("endpoints",[]).append(x)
        if name.startswith("g10-") and not name.startswith(("g10-pilot","g10-wider")):
            groups.setdefault("matching_and_checks",[]).append(x)
        if name.startswith("gs6-") and not name.startswith(("gs6-ov", "gs6-ed")):
            groups.setdefault("matching_and_checks",[]).append(x)
        if name.startswith("ged-") and name != "ged-pilot":
            groups.setdefault("reference_10",[]).append(x)
    aggregate = {k:summarize(v) for k,v in groups.items()}
    stages = [{k:s[k] for k in ("job","node","cores","stage","start","finish","elapsed","cpu_s",
                                 "peak_kib","ru_peak_kib","proc_hwm_kib","input_blocks","output_blocks")}
               for x in jobs for s in x[-1]]
    path = Path(out)
    path.mkdir(exist_ok=True)
    write_csv(path/"jobs.csv",[x[0] for x in jobs])
    write_csv(path/"stages.csv",stages)
    with (path/"cost.json").open("x",newline="\n") as dst:
        json.dump(aggregate,dst,allow_nan=False,indent=2)
    print("WORKERS",len(stages),"JOBS",len(jobs),aggregate["all"])


if __name__ == "__main__":
    main(*sys.argv[1:])
