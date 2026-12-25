"""Export already-released, sealed benchmarks without fitting or rerunning solvers."""
import csv
import hashlib
import json
import re
import sys
import tarfile
from datetime import datetime
from pathlib import Path

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def load_archive(path):
    run = path.stem
    require(re.fullmatch(r"[a-z0-9_]+", run), "invalid run ID")
    with path.open("rb") as src:
        check = hashlib.sha256()
        for chunk in iter(lambda: src.read(1 << 20), b""):
            check.update(chunk)
    expected_file = path.with_suffix(".tar.sha256").read_text(encoding="ascii").split()
    require([check.hexdigest(), path.name] == expected_file, "archive SHA-256 mismatch")
    with tarfile.open(path) as ar:
        names = [f.name for f in ar if f.isfile()]
        require(len(names) == len(set(names)), "duplicate member")
        def content(name):
            return ar.extractfile(name).read()
        def digest(name):
            with ar.extractfile(name) as src:
                h = hashlib.sha256()
                for chunk in iter(lambda: src.read(1 << 20), b''):
                    h.update(chunk)
            return h.hexdigest()
        for fname in names:
            if fname.endswith("/seal"):
                prefix = fname[:-4]
                covered = set()
                for line in content(fname).decode().splitlines():
                    expected, member = line.split("  ", 1)
                    require(digest(prefix + member) == expected, "corrupted sealed file")
                    covered.add(prefix+member)
                require(all(n in covered for n in names if n.startswith(prefix+"run/")),
                        "unsealed output")
                for line in content(prefix+"bind").decode().splitlines():
                    expected, member = line.split("  ", 1)
                    require(digest(member) == expected, "input binding mismatch")
            if fname.startswith("locks/") and fname.endswith(".sha"):
                for line in content(fname).decode().splitlines():
                    expected, member = line.split("  ", 1)
                    if member.startswith("locks/"):
                        require(digest(member) == expected, "source snapshot mismatch")
        def file(tag, member):
            root = f"jobs/{run}{tag}/"
            require(root+"seal" in names,"missing seal")
            return root+"run/"+member
        def get(tag, member):
            return json.loads(content(file(tag, member)))
        plan = "locks/" + run + ".plan"
        receipts = path.parent/run
        if receipts.is_dir():
            for name in [f for f in names if f.startswith("locks/") and f.endswith((".plan", ".sha"))]:
                require((receipts/Path(name).name).read_bytes() == content(name), "freeze receipt changed")
        start = datetime.fromisoformat(content(plan).decode().splitlines()[0])
        timeline = []
        for tag in ("mc", "ed", "cmp"):
            d = "jobs/" + run + tag + "/"
            began, details = content(d+"identity").decode().splitlines()
            ended = content(d+"finished").decode().strip()
            if receipts.is_dir():
                require((receipts/(run+tag+".seal")).read_bytes() == content(d+"seal"),
                        "pre-comparison seal changed")
            job, host, threads = details.split()
            if d+"layout" in names:
                layout = content(d+"layout").decode().strip()
                allocations = json.loads(content(d+"run/allocation.json"))
                hosts = allocations["hosts"]
                counts = allocations["counts"]
                require(host == hosts[0] and sum(counts) == int(threads)
                        and layout == ",".join(f"{h}:{c}" for h,c in zip(hosts,counts)),
                        "allocation mismatch")
                host = " ".join(hosts)
            require(start <= datetime.fromisoformat(began) <= datetime.fromisoformat(ended),
                    "execution order not established")
            start = datetime.fromisoformat(ended)
            timeline.append([run,tag,job,host,threads,began,ended,digest(plan),digest(d+"seal")])
        report = get("cmp", "comparison.json")
        for key,tag,member in (("estimate_sha256","mc","estimate.json"),
                               ("reference_sha256","ed","ref/reference.json")):
            require(report[key] == digest(file(tag, member)), "comparison used different inputs")
        refs = get("ed","ref/reference.json")
        meta = get("mc","raw.bin.json")
        est = get("mc","estimate.json")
        require(all(est["raw_metadata"][k] == v for k, v in meta.items()), "metadata mismatch")
        require(meta["N"] == refs["N"] == report["point"]["N"], "size mismatch")
        require(len(report["rows"]) == len(est["rows"]) == 2, "missing rows")
        n = meta["N"]
        def size(member):
            return ar.getmember(file("mc", member)).size
        require(size("raw.bin.paths")==meta["paths"]*16*n*n*16, "history size")
        require(size("raw.bin")==meta["edges"]*2*4*2*8*8, "kernel size")
        stats, pool_stages = [], []
        for tag,label in (("mc","mc"),("mc","analysis"),("ed","ed")):
            record = get(tag,"usage/"+label+".json")
            require(record["status"] == 0, "process failed")
            if label == "mc" and "offsets" in meta:
                require(meta["offsets"] == record["offsets"], "worker offsets")
                require(meta["threads"] == sum(v for h,v in record["nodes"]), "worker team")
                require(len(meta["offsets"]) == len(record["nodes"]), "worker count")
                for off,(host,count) in zip(meta["offsets"],record["nodes"]):
                    topo = get("mc","topology."+host+".json")
                    require(topo["logical"] == topo["physical"] == count, "placement")
                    worker = get("mc","raw.bin.part."+str(off)+".json")
                    require(worker["threads"] == count and worker["offset"] == off, "team mismatch")
                    for key in ("setup_s","load_s","controls_s","project_s","worker_s"):
                        pool_stages.append([run,n,host,key,worker[key]])
                prep = get("mc","raw.bin.prepare.json")
                for key in ("setup_s","propagate_s","save_histories_s","prepare_s"):
                    pool_stages.append([run,n,"leader",key,prep[key]])
                for key in ("prepare_wall_s","project_wall_s","merge_wall_s"):
                    pool_stages.append([run,n,"cluster",key,record[key]])
            stats.append([run,n,label,meta["threads"] if label=="mc" else 1,
                          record["wall_s"],record["user_s"],record["sys_s"],
                          record["maxrss_kib"],record["maxrss_kib"]/1024,
                          record.get("maxrss_sum_bound_kib",record["maxrss_kib"])/1024,
                          refs["timing"]["solve_s"] if label=="ed" else ""])
        detail = []
        for e in est["rows"]:
            detail.append([run,n,e["beta"],meta["paths"],meta["blocks"],meta["width"],
                           meta["edges"],meta["width"]**2,meta["matchings"]*meta["width"],
                           meta["rotations"],meta["channels"],e["gram_min"],
                           e["min_gram_including_deletions"],e["max_gram_condition_including_deletions"],
                           e["max_residual_including_deletions"],refs["diagnostics"]["dim_M0_plus"],
                           refs["diagnostics"]["dim_scalar"]])
        stages = [[run,n,solver,key,values[key]] for solver,values,keys in [
                    ("mc",meta,("setup_s","propagate_s","save_histories_s","controls_s","project_s","solver_s")),
                    ("ED",refs["timing"],("setup_s","warmup_s","build_s","eigensolver_s","project_s","verify_s","solve_s"))]
                  for key in keys if key in values] + pool_stages
        return run, report, stats, detail, stages, timeline

def entries(run, report):
    for row in report["rows"]:
        items = [(mat+"_"+name,val) for mat in ("G","K") for name,val in row[mat]["entries"].items()]
        items += [(k,row[k]) for k in ("E0","E1","gap")]
        for key,x in items:
            yield [run,report["point"]["N"],row["beta"],key,x["mc"],x["se"],x["finite"],
                   x["mc_minus_finite"]["signed"],x["halfwidth"],x["finite_pass"],
                   x.get("true"),x.get("finite_minus_true",{}).get("signed"),
                   x.get("mc_minus_true",{}).get("signed"),x.get("mc_minus_true",{}).get("relative"),
                   x.get("budget_relative"),x.get("budget_pass"),report["paths"],report["blocks"]]

def main(target, archives):
    cases=[load_archive(p) for p in archives]
    target.mkdir(parents=True,exist_ok=True)
    def write(name,header,rows):
        with (target/name).open("x",encoding="utf-8-sig",newline="") as f:
            w=csv.writer(f)
            w.writerow(header.split())
            w.writerows(rows)
    write("comparison.csv","批次 N 总投影β 量 MC MC标准误 同β_ED MC减同β_ED 同时区间半宽 同β通过 ED本征值 同β_ED减本征 MC减本征 相对误差绝对值_比例 总预算_比例 预算通过 独立路径数 统计块",
          (r for run,report,*_ in cases for r in entries(run,report)))
    write("cost.csv","批次 N 环节 线程 墙钟秒 用户CPU秒 系统CPU秒 最大单进程峰值RSS_KiB 最大单进程峰值RSS_MiB 并发进程RSS合计上界_MiB ED热运行秒",
          (r for case in cases for r in case[2]))
    write("statistics.csv","批次 N 总投影β 独立路径数 统计块 每块路径数 块对数 每块对控制项等效路径对 每块对余项实算路径对 SO3节点数 辅助场通道数 G最小本征值 含删块G最小本征值 含删块G最大条件数 含删块最大本征残差 ED_M0正宇称维数 ED_偶标量维数",
          (r for case in cases for r in case[3]))
    write("timing.csv","批次 N 方法 环节 秒", (r for case in cases for r in case[4]))
    write("order.csv","批次 环节 作业号 节点 申请核数 开始时间 封存前记录时间 冻结方案SHA256 结果封印SHA256",
          (r for case in cases for r in case[5]))
    print(len(cases),"verified archives")

if __name__=="__main__":
    main(Path(sys.argv[1]),[Path(p) for p in sys.argv[2:]])
