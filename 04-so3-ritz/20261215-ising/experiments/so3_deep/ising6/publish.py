"""Format already released CSVs. Only released audit tables plus this test’s scheduler metadata."""
from collections import defaultdict
from datetime import datetime
from pathlib import Path
import csv
import json
import statistics as stats
import sys

HERE = Path(__file__).resolve().parent
RUN = "i6_precise_20261215_v2"
ROOT = HERE.parents[2]/"scratch"/"ising6"/RUN
OPEN = ROOT/"released"


def read(path):
    return json.loads(path.read_bytes())


def save(base, name, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with (base/(name+".csv")).open("x",encoding="utf-8",newline="") as stream:
        w = csv.DictWriter(stream, fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def grouped(levels):
    groups = defaultdict(list)
    for row in levels:
        rank = min(int(row["rank"]),3)
        sector = row["ell"]+("+" if row["X"]=="1" else "-")
        for n in ("all", row["N"]):
            for label, group in (("all","all"),("sector",sector),("rank",("1","2","3+")[rank-1])):
                groups[n,row["depth"],label,group].append(row)
    rows = []
    for (n,depth,axis,group), entries in groups.items():
        kept = [r for r in entries if r["covered"]=="True"]
        summary = dict(N=n,depth=depth,axis=axis,group=group,available=len(entries),
                       covered=len(kept),missing=len(entries)-len(kept),
                       resolved=sum(r["resolved"]=="True" for r in kept),
                       match=sum(r["match"]=="True" for r in kept),
                       strict=sum(r["strict"]=="True" for r in kept))
        for key in ("E","g","D"):
            test = [r for r in kept if r[key+"_match"] in ("True","False")]
            assert all((r[key+"_match"] in ("True","False")) == (key=="E" or (r["ell"],r["X"],r["rank"])!=("0","1","1")) for r in kept)
            summary[key+"_tested"] = len(test)
            if test:
                for field in ("match","sample","precision","bias_ok","replica","space","strict"):
                    summary[key+"_"+field] = sum(r[key+"_"+field]=="True" for r in test)
                shared = [r for r in test if r[key+"_stable"] in ("True","False")]
                summary[key+"_shared"] = len(shared)
                for field in ("paired","stable"):
                    summary[key+"_"+field] = sum(r[key+"_"+field]=="True" for r in shared)
                for field in ("error","truncation","sampling"):
                    x = [float(r[key+"_"+field]) for r in test]
                    prefix = key+"_"+field+"_"
                    summary[prefix+"mean"] = stats.mean(x)
                    summary[prefix+"mae"] = stats.mean(map(abs,x))
                    summary[prefix+"maxabs"] = max(map(abs,x))
                scale = [float(r[key+"_scale"]) for r in test]
                signed = [float(r[key+"_error"]) for r in test]
                w = [float(r[key+"_w"]) for r in test]
                summary[key+"_high"] = sum(x>b for x,b in zip(signed,w))
                summary[key+"_low"] = sum(x< -b for x,b in zip(signed,w))
                if min(scale)>0.:
                    summary[key+"_mean_abs_scaled"] = stats.mean(abs(x)/s for x,s in zip(signed,scale))
                    summary[key+"_max_abs_scaled"] = max(abs(x)/s for x,s in zip(signed,scale))
        rows.append(summary)
    return rows


def collect_job(tables,n,role,attempt,root):
    tag = role+str(n)
    receipt = read(root/tag/"receipt.json")
    job = receipt["job"]
    slurm = read(root/(job+".slurm.json"))
    cpu = read(root/(job+".cpu.json"))
    assert cpu["JobId"]==job and cpu["NodeList"]==slurm["NodeList"]
    assert job==slurm["JobId"] and slurm["JobName"]=="i6_"+tag
    if attempt=="precision":
        product = read(OPEN/tag/"performance.json")
        assert product["ok"] and product["job"]==job and product["manifest"]==receipt["manifest"]
        assert slurm["JobState"]=="COMPLETED" and slurm["ExitCode"]=="0:0"
    delay = datetime.fromisoformat(slurm["StartTime"])-datetime.fromisoformat(slurm["SubmitTime"])
    tables["jobs"].append(dict(N=n,attempt=attempt,role=role,job=job,node=slurm["NodeList"],
                              queue_s=delay.total_seconds(),elapsed_hms=slurm["RunTime"],
                              requested=cpu["ReqTRES"],allocated=cpu["AllocTRES"],
                              threads_per_core=cpu["ThreadsPerCore"],status=slurm["JobState"],
                              wall_s=receipt["wall"],self_kib=receipt["self_kb"],
                              child_kib=receipt["child_kb"],exit_code=slurm["ExitCode"]))


def process(out):
    assert OPEN.is_dir()
    tables = defaultdict(list)
    for n in range(4,9):
        audit = OPEN/f"audit{n}"
        assert audit.is_dir(), "Do not pool incomplete campaigns"
        for table in ("levels","scales","coverage","diagnostics","diagnostic_flags"):
            with (audit/(table+".csv")).open(encoding="utf-8",newline="") as f:
                rows = list(csv.DictReader(f))
            assert rows and all(int(row["N"])==n for row in rows)
            if table=="levels":
                measures = {k:sum(r[k]=="True" for r in rows) for k in ("match","strict","covered")}
                measures["total"] = len(rows)
            tables[table].extend(rows)
        report = read(audit/"score.json")
        evidence = read(audit/"verified.json")
        assert measures==report["summary"]
        assert report["n"]==n and evidence["n"]==n and evidence["ok"]
        for attempt,run_id,roles in (
            ("original","i6_all_20261215_b7a892a",("mc","ref","audit")),
            ("loader","i6_precise_20261215_v1",("mc","ref")),
            ("precision",RUN,("mc","ref","audit"))):
            for role in roles:
                collect_job(tables,n,role,attempt,ROOT.parent/run_id)
        legacy = evidence["archived_comparison"]
        assert evidence["precision_solves"]==259 and evidence["precision_dps"]==50
        for j, obj in enumerate(legacy["bias_ratios"]):
            tables["precision"].append(dict(N=n,group=("pooled","rep1","rep2")[j],
                archived_failure=legacy["failed"],**obj,
                new_ratio=max(v for k,v in evidence["max_over_tolerance"].items() if k.startswith("precision_")),
                center_maxabs=max(v for k,v in evidence["max_abs"].items() if k.startswith("producer center"))))
        c = report["cost"]
        stats_row = dict(N=n,critical=report["critical"],
                         refine_s=evidence["precision_mc_s"],refine_cpu=evidence["precision_mc_cpu"],
                         independent_s=evidence["precision_audit_s"],
                         **{k:v for k,v in c.items() if not isinstance(v,list)},
                         uncached_s=c["seconds"][0][0],cached_s=c["seconds"][1][0],
                         ratio=c["speed"][0],ratio_se=c["speed_se"][0],
                         m0=evidence["m0dim"],m1=evidence["m1dim"],
                         draws0=evidence["draws"],draws1=evidence["draws1"],
                         unique0=evidence["observed_words"],unique1=evidence["observed_words1"],
                         max_ratio=max(evidence["max_over_tolerance"].values()))
        tables["resources"].append(stats_row)
    assert len(tables["resources"])==5
    tables["groups"] = grouped(tables["levels"])
    out.mkdir(exist_ok=False)
    for name, rows in tables.items():
        save(out,name,rows)


if __name__=="__main__":
    if not __debug__ or not sys.flags.isolated or not sys.flags.dont_write_bytecode or sys.argv[1:]!=["--released"]:
        raise ValueError("requires explicit post-release formatting")
    process(HERE/"tables")
