"""Verify released replay archives and report the paired results. No estimator fitting."""
import csv
import hashlib
import json
import re
import sys
import tarfile
from contextlib import ExitStack
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024*1024), b''):
        h.update(chunk)
    return h.hexdigest()


def extract(stack, archives):
    blobs = {}
    for p in archives:
        with p.open("rb") as f:
            require([digest(f), p.name] == p.with_suffix(".tar.sha256").read_text().split(), "tar hash")
        ar = stack.enter_context(tarfile.open(p))
        for rec in ar:
            if not rec.isfile():
                continue
            if rec.name in blobs:
                old,oldrec=blobs[rec.name]
                require(digest(old.extractfile(oldrec)) == digest(ar.extractfile(rec)), "duplicate conflict")
            blobs[rec.name]=(ar,rec)
    # The follow-up archives omit the second storage of byte-identical histories.
    # The original history is required to satisfy BOTH the old and new SHA-256.
    for src in list(blobs):
        m = re.fullmatch(r"jobs/[a-z0-9_]*([56])(?:freplay|measure)/seal",src)
        if m:
            name = src[:-4]+"run/raw.bin.paths"
            blobs.setdefault(name,blobs["jobs/r"+m[1]+"mc/run/raw.bin.paths"])

    def stream(path):
        ar,rec=blobs[path]
        return ar.extractfile(rec)

    def content(path):
        with stream(path) as f:
            return f.read()

    hashes = {}
    def sha(path):
        if path not in hashes:
            with stream(path) as f:
                hashes[path] = digest(f)
        return hashes[path]
    for k in blobs:
        if k.endswith(("/seal","/bind")) or k in ("locks/allow6","locks/fast6"):
            root = k[:-4] if k.endswith("/seal") else ""
            listed=set()
            for line in content(k).decode().splitlines():
                expected,member=line.split("  ",1)
                require(expected==sha(root+member), "hash "+root+member)
                listed.add(root+member)
            if root:
                require(all(n in listed for n in blobs if n.startswith(root+"run/")),"unsealed "+k)
    def read(job, filename):
        return json.loads(content("jobs/"+job+"/run/"+filename))
    return read


def report(read, runs, out):
    def write(file, columns, rows):
        with (out/file).open("x",newline="",encoding="utf-8-sig") as stream:
            w=csv.writer(stream)
            w.writerow(columns.split())
            w.writerows(rows)

    times, diffs, paired=[],[],[]
    for run in runs:
        n=int(run[-1])
        old=read(f"r{n}mc","usage/mc.json")
        stage="freplay" if run.startswith("f") else "measure"
        replay=read(run+stage,"usage/mc.json")
        reduction=read(run+stage,"usage/analysis.json")
        base=read(f"r{n}mc","raw.bin.json")
        info=read(run+stage,"raw.bin.json")
        require(all(info[k]==base[k] for k in ["N","Ne","h","V0","V1","seed","paths","edges","matchings","width","dt"]), "identity")
        speeds=[]
        if run.startswith("f"):
            for h,c in replay["nodes"]:
                bench=read(run+"fbench","synthetic."+h+"/bench.json")
                require(bench["threads"]==c and bench["pass"] is True,"synthetic test")
                speeds.append(bench["speedup"])
            verified=read(run+"fverify","verification.json")
            checks=verified["comparisons"]
            require(verified["passed"] and all(x["passed"] for x in checks.values()),"identity test")
            categories = [("分片","raw[.]bin"),("全部删块与修正复本","beta.*"),
                          ("最终矩阵",r"summary[.]rows[.][01][.][GK]"),
                          ("最终能级与能隙",r"summary[.]rows[.][01][.](E0|E1|gap)"),
                          ("最终标准误",r"summary[.]rows[.][01][.]se[.].*"),
                          ("联合协方差",r"summary[.]covariance")]
            for label, pattern in categories:
                xs=[v for k,v in checks.items() if re.fullmatch(pattern,k)]
                require(xs,"missing "+label)
                diffs.append([run,n,label,sum(x["entries"] for x in xs),sum(x["bit_different"] for x in xs),
                              max(x["max_abs"] for x in xs),max(x["max_scaled"] for x in xs),verified["passed"]])
        else:
            result=read(run+"match","paired.json")
            require(result["previous"]==read("r5cmp","comparison.json"),"reference binding")
            for i,row in enumerate(result["paired_rows"]):
                for key,val in row["items"].items():
                    def entry(part):
                        ref=result[part]["rows"][i]
                        if "." not in key:
                            return ref[key]
                        mat,index=key.split(".")
                        return ref[mat]["entries"][index]
                    a,b=entry("previous"),entry("candidate")
                    paired.append([run,n,row["beta"],key,a["mc"],a["se"],b["mc"],b["se"],val["delta"],
                                   val["paired_se"],b["finite"],b["finite_pass"],val["se_not_larger"],
                                   val["finite_error_not_larger"],b.get("true"),b.get("budget_relative"),
                                   result["precision_pass"]])
        comparable = old.get("nodes")==replay["nodes"] and bool(speeds)
        times.append([run,n,info["paths"],info["threads"],replay["prepare_wall_s"],replay["project_wall_s"],
                      replay["merge_wall_s"],replay["wall_s"],reduction["wall_s"],replay["wall_s"]+reduction["wall_s"],
                      (replay["user_s"]+replay["sys_s"]+reduction["user_s"]+reduction["sys_s"])/3600,
                      replay["maxrss_kib"]/1024,replay["maxrss_sum_bound_kib"]/1024,
                      min(speeds) if speeds else "",max(speeds) if speeds else "",
                      old["project_wall_s"]/replay["project_wall_s"] if comparable else ""])
    write("replay_cost.csv","批次 N 原半程路径数 物理核 校验路径秒 并行测量秒 合并秒 离线复算秒 分析秒 离线复算及分析秒 CPU核时 单进程峰值MiB 并发峰值合计上界MiB 同核合成最小加速比 同核合成最大加速比 同核真实测量加速比",times)
    write("replay_errors.csv","批次 N 项目 元素数 字节不同数 最大绝对差 最大差值除以不小于1的幅值 通过",diffs)
    if paired:
        write("oneside.csv","批次 N 总投影β 量 原双侧MC 原双侧SE 单侧MC 单侧SE 单减双 配对差SE 同β_ED 单侧同β检验 SE不升 同β绝对偏差不升 ED本征值 单侧预算比例 本批精度不降",paired)


if __name__ == "__main__":
    runs=sys.argv[2:]
    paths=[Path("evidence")/(run+".tar") for run in ["r5","r6"]+runs]
    target=Path(sys.argv[1])
    target.mkdir(exist_ok=True)
    with ExitStack() as stack:
        read=extract(stack,paths)
        report(read,runs,target)
    print("verified:", " ".join(runs))
