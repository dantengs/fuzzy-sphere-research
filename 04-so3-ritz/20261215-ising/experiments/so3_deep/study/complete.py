"""Make a single sealed delivery without modifying either original study."""
import csv
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
BASE = HERE.parent
FILTERED = BASE/"filtered"
ROOT = BASE.parents[1]
DEST = ROOT/"scratch"/"so3_deep"
sys.path.insert(0,str(BASE))
from artifacts import bundle, chart, csv_data, digest, f, markdown, need, source_hashes

SUP = ROOT/"scratch"/"so3_filtered"
CODE = "so3-spectrum-2.0.0.zip"
TRIAL = "so3-symmetry-check-1.0.1.zip"
MAIN = "S-study-2.0.0.zip"
EXTRA = "Filtered-results.zip"
DIPOLE = "Dipole-results.zip"
FKEYS = ("DeltaS_J DeltaS_T scale_ratio verified_low_modes depth2_matches flags s j t").split()


def git(*args):
    return subprocess.run(["git","--no-replace-objects",*args],cwd=ROOT,check=True,
                          capture_output=True).stdout


def get(archive,member):
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        need(z.testzip() is None and len(z.namelist())==len(set(z.namelist())))
        expected = json.loads(z.read("sources.json"))["files"][member]
        result = z.read(member)
        need(digest(result)==expected)
        return result


def table(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))


def join(files):
    rows = table(get(files[MAIN],"DeltaS.csv"))
    extra = table(get(files[EXTRA],"dimensions.csv"))
    first = table(get(files[EXTRA],"original.csv"))
    need([r["N"] for r in rows]==list(map(str,range(2,13))))
    need([r["N"] for r in first]==[r["N"] for r in extra]==list(map(str,range(3,8))))
    head = list(rows[0])+["filtered_"+k for k in FKEYS]
    lines = [head]
    pairs = {q["N"]:(q,item) for q,item in zip(first,extra)}
    for r in rows:
        keep = list(r.values())
        n = r["N"]
        addition = [""]*len(FKEYS)
        if n in pairs:
            old,z = pairs[n]
            need([old[k] for k in FKEYS[:6]]==[r[k] for k in
                 ("deep_J","deep_T","deep_ratio","verified_low_modes","depth2_matches","flags")])
            need(z["verified_low_modes"]==str(not z["flags"]))
            addition = [z[k] for k in FKEYS]
        lines.append(keep+addition)
    return csv_data(lines)


def figures(rows):
    full,part = list(range(3,13)),list(range(3,8))
    def series(field):
        return [(int(v["N"]),v[field] or None) for v in rows]
    def controls(prefix,field,flag):
        return [(int(v["N"]),v[field] or None) for v in rows
                if v[prefix+"verified_low_modes"]==str(flag)]
    def paired(pref,j,t):
        return [(unit+suffix,controls(pref,k,flag))
                for flag,suffix in ((True,", pass"),(False,", flagged"))
                for unit,k in (("J",j),("T",t)) if controls(pref,k,flag)]
    def panel(title,y,sizes,items,baseline=False):
        return title,"Orbitals  N",y,sizes,baseline,items
    y = r"Finite-size  $\widehat{\Delta}_S$"
    panels = [
        panel("Short trial spaces",y,full,[("Current J",series("DeltaS_J2")),
              ("Stress tensor T",series("DeltaS_T2"))]),
        panel("Energy widths in the short trial",r"$\|(H-E)\psi\|$ / gap",full,
              [("Vacuum",series("r0_over_s")),("Scalar",series("rS_over_s")),
               ("J",series("rJ_over_j2")),("T",series("rT_over_t2"))]),
        panel("Original small-shell calculation",y,part,paired("","deep_J","deep_T")),
        panel("Small shells with symmetry projection",y,part,
              paired("filtered_","filtered_DeltaS_J","filtered_DeltaS_T"))]
    return chart("summary",panels,"Singlet scalar    /    Finite-size dimensions",
                 "Half filling   ·   g = 1   ·   The short trial and both explicit checks use different levels of approximation.",
                 "Lower panels show both calibrations for each attempt. Pass means the finite-shell tests succeeded. Energy widths are not statistical errors.")


def report(rows):
    def numbers(row,*fields):
        return [f(row[k] or None,6) for k in fields]
    def flag(x):
        return {"True":"通过","False":"未通过"}[x]
    main = [[x["N"],*numbers(x,"DeltaS_J2","DeltaS_T2","scale_T2_over_J2",
             "r0_over_s","rS_over_s","rJ_over_j2","rT_over_t2")] for x in rows]
    deep = [[x["N"],flag(x["verified_low_modes"]),*numbers(x,"deep_J","deep_T"),
             flag(x["filtered_verified_low_modes"]),*numbers(x,"filtered_DeltaS_J","filtered_DeltaS_T",
             "filtered_scale_ratio")] for x in rows if x["filtered_verified_low_modes"]]
    need(len(deep)==5)
    j,t,r = main[-1][1:4]
    v0,vs,vj,vt = main[-1][4:]
    body = [
        "# S 的标度维数",
        f"**N = 12 的有限子空间估计**　按守恒流 J 定标为 {j}，按应力张量 T 定标为 {t}。"
        f"两种能量单位的比值 ρ 为 {r}。不能据此给出连续极限的标度维数。",
        f"完整 H 的能量残差与能隙之比为真空 {v0}、S {vs}、J {vj}、T {vt}。"
        "这些比值衡量态内的能量分散。若残差与定标能隙相当，当前数值不能用来判定 S 是否相关。",
        "N 是每味轨道数。模糊球半填充，粒子数为 2N，g = V₀ = 1。"
        "S 取总角动量 ℓ = 0、内部 SO(5) 单态、物理粒子空穴偶扇区最低两个能级中的激发态。"
        "J 是 ℓ = 1 的伴随态，T 是 ℓ = 2 的内部单态。通道的最低根只是相应算符的候选。",
        "![S 的两种定标和收敛性](summary.png)",
        "## 小系统直接核对",
        markdown(["N","原低态","原 J","原 T","追加低态","追加 J","追加 T","追加 ρ"],deep),
        "两次小系统试探计算都从相同的解析态出发，以同一个改进真空计算三个能隙。"
        "追加检验是在原组的稳定性检查后提出的。它在每次扩展时显式保持量子数，原结果和失败标记均保留。"
        "两组都显式枚举中性基底，用隔离的直接对角化对照量子数、能量、全空间残差与连通权重。"
        "没有把参考谱或本征态用于制备。通过只表示有限体系低态核对达标。未通过的行只作诊断。",
        "## 固定深度的主计算",
        markdown(["N","J 定标","T 定标","ρ","r₀/s","rₛ/s","rⱼ/j₂","rₜ/t₂"],main),
        "在三维共形场论的球柱对应中，若标尺态身份成立，能隙对应 (v/R)Δ。"
        "v 是速度，R 是球半径。令 s 是首个单态激发相对真空的间距，j、t 是两种参考能隙。"
        "按保护维数取 2s/j 和 3s/t，ρ = (t/3)/(j/2)，相容时应接近 1。"
        "见 [Simmons-Duffin §6.3](https://arxiv.org/pdf/1602.07982#page=31) 和"
        "[守恒算符维数](https://arxiv.org/pdf/1602.07982#page=40)。",
        "主表只取 shared2 最低两根之差。j₂、t₂ 的分母使用二列参考真空。"
        "换用 shared2 真空的结果和另外两种标量空间的比较都在 DeltaS-all.csv。"
        "N = 2 的试探空间没有第二个标量根，另保存在表内。N = 3 缺少独立的第二列 T。"
        "短横线表示缺失或无法和舍入区分。r 表示完整 H 的能量残差 ‖(H−E)ψ‖，每个态都已归一化。"
        "能量残差大时投影还不充分，残差本身不能给出能隙或维数的误差棒。它也不能排除遗漏更低态。",
        "N > 7 没有显式低态核验。固定深度算法在较大尺寸的两套求和共享部分实现。标量四阶矩的独立显式基底检查至 N = 6，J、T 至 N = 7。"
        "所有值均为确定性能量比，没有蒙特卡洛标准误差。没有假定 g = 1 确切临界，没有拟合无限尺寸极限。",
        "## 对初级态的额外检查",
        "见 [偶极与局域跃迁诊断](diagnostics.csv) 和 Dipole-results.zip。"
        "能量偶极在真空及候选 S 上的作用检查升降算符关系。局域配对密度的跃迁矩阵元提供相邻尺寸斜率。"
        "两者使用同一组解析种子试探态。斜率还要求两个相邻低态均通过参考核查。"
        "这些诊断不能代替原两种保护算符定标，未用于挑选尺寸、调整参数或外推。",
        "## 文件与复算",
        "1. S-study-2.0.0.zip 含主程序、四组计算的矩阵与核验汇总、图表、说明和标准库复查程序。"
        "解压后运行 `python -I -B -S readback.py` 即可从根和原表核查换算。",
        "2. Filtered-results.zip 保留追加组的核验记录及逐项比较，全部门槛和状态见其 README.md。",
        "3. so3-spectrum-2.0.0.zip 可直接从 N 求固定深度结果。解压进入顶层，用 "
        "`python -I -B -S so3_deep/run.py --n 3 4 12 --out sample.zip`。",
        "4. so3-symmetry-check-1.0.1.zip 是追加试探端的源码。其显式基底随 N 指数增长，"
        "建议在支持扩展精度的 Linux 环境用 `python -I -B trial.py --n 3 4 --out checks.zip`。"
        "该入口不带参考谱和独立核验程序。其输出本身不颁发低态通过标记。1.0.1 增加源文件与深度序列检查，算法与 1.0.0 相同。"
        "trial-output.zip 保存该入口在 N = 3、4 的原始输出。其试探历史与另一组试探作业的结果按规范化序列化摘要核对。"
        "一次加密组件加载失败发生在求解写盘后，原文件被隔离保留，复跑时再次校验其输出摘要。",
        "5. DeltaS-all.csv 保留原始列，并以 filtered_ 为前缀加入追加组的数值和标记。"
        "未运行独立对照的行保持空白。复核来源时先用外部记录的 SHA-256 验证本完整归档。"]
    return ("\n\n".join(body)+"\n").encode()



def check(script,ticket):
    result = subprocess.run([sys.executable,"-I","-B","-S",str(script),ticket],
                            capture_output=True,cwd=ROOT,timeout=240,check=True)
    need(result.stdout.startswith(b"PASS ") and not result.stderr)


def smoke(files,paths):
    doc = json.loads(get(files[EXTRA],"raw/fsverify.json"))
    cols = [dict(n=a["n"],dim=a["basis"],paths=a["trial_paths"],
                 termination=a["termination"],connected=a["connected"],
                 quadrupoles=a["quadrupoles"]) for a in doc["assessments"]]
    need([x["n"] for x in cols]==[3,4])
    raw = json.dumps(cols,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    expected = digest(raw)
    rows = []
    for i in (1,3):
        p = FILTERED/("portable"+str(i)+".json")
        paths.append(p)
        entry = json.loads(p.read_bytes())
        info,meta = entry["status"],entry["slurm"]
        need(info["trial"]==expected and info["rows"]==20 and info["sizes"]==[3,4])
        need(meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0")
        need(meta["NumTasks"]==meta["CPUs/Task"]=="1" and info["no_overwrite"] is True)
        need(info["job"]==entry["launch"]["job"])
        rows.append(info)
    need(rows[0]["job"]!=rows[1]["job"] and rows[1]["archive"]==digest(files[TRIAL]))
    for key in ("table","zip_sha256","trial"):
        need(rows[0][key]==rows[1][key])
    paths.append(FILTERED/"portable2_failed.json")
    stopped=json.loads(paths[-1].read_bytes())
    need(stopped["raw_preserved"] is True and stopped["digest"]==rows[1]["zip_sha256"])
    paths.extend(FILTERED/k for k in ("release_smoke.py","portable3_job.json","collect_smoke.py",
                 "smoke_trial.sh","smoke_trial.py","reviews/portable3.md","reviews/portable3.json",
                 "reviews/verified-filtered1.md"))
    source_hashes(ROOT,git,paths)
    sys.path.insert(0,str(FILTERED))
    from release_smoke import release
    files["trial-output.zip"]=release(expected)
    return dict(kind="trial-check",jobs=[r["job"] for r in rows],trial=expected)


def publish(ticket):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch(r"complete[1-9][0-9]*",ticket))
    dest,receipt = DEST/ticket,HERE/(ticket+".json")
    need(not dest.exists() and not receipt.exists())
    paths = [HERE/"complete.py",BASE/"artifacts.py"]
    files,groups = {},[]
    for name,root,receipts,tag in (
            (MAIN,DEST,HERE,"study1"),(EXTRA,SUP,FILTERED,"filtered1"),
            (DIPOLE,ROOT/"scratch/so3_tower",BASE/"tower","tower1"),
            (CODE,DEST,BASE,"release2"),(TRIAL,SUP,FILTERED,"release3")):
        proof = receipts/(tag+".json")
        paths.append(proof)
        meta = json.loads(proof.read_bytes())
        files[name] = (root/tag/name).read_bytes()
        if name in (MAIN,EXTRA,DIPOLE):
            need(meta["ticket"]==tag and meta["archive"]==name)
            sha = meta["sha256"]
            verify = receipts/"verify_release.py"
            paths.append(verify)
            check(verify,tag)
        else:
            sha = meta["archive"]
        need(digest(files[name])==sha)
        groups.append(dict(archive=name,ticket=tag,sha256=sha))
    need(get(files[MAIN],CODE)==files[CODE])
    groups.append(smoke(files,paths))
    files["diagnostics.csv"] = get(files[DIPOLE],"diagnostics.csv")
    files["DeltaS-all.csv"] = join(files)
    rows = table(files["DeltaS-all.csv"])[1:]
    files.update(figures(rows))
    files["README.md"] = report(rows)
    h = bundle(dest,receipt,"S-dimensions.zip",source_hashes(ROOT,git,paths),files,groups)
    print("COMPLETE VERIFIED",ticket,h)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("DELIVERY BLOCKED")
