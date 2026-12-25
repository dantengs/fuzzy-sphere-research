"""Assemble one user-facing study package from the independent verified tables."""
import csv
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import zipfile

assert __debug__ and sys.flags.isolated and sys.dont_write_bytecode
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = HERE.parent
DEST = ROOT/"scratch/so3_deep"
sys.path[:0] = [str(HERE),str(BASE)]
from readback import make, table, ORDER
from artifacts import bundle, chart, digest, f, markdown, need, source_hashes


def git(*args):
    return subprocess.run(["git",*args],cwd=ROOT,capture_output=True,check=True).stdout


def check(script,*tickets):
    env = dict(os.environ,PYTHONUTF8="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
               OMP_NUM_THREADS="1")
    res = subprocess.run([sys.executable,"-I","-B",str(script),*tickets],
                         cwd=ROOT,env=env,timeout=180,capture_output=True,check=True)
    need(res.stdout.startswith((b"PASS ",b"VERIFIED ")) and not res.stderr)


def figures(rows):
    def series(field,verified=None):
        return [(int(x["N"]),x[field] or None) for x in rows
                if verified is None or x["verified_low_modes"]==verified]
    def deep(*pairs):
        plotted = [(label,series(field,"True")) for label,field in pairs]
        flagged = [p for label,field in pairs for p in series(field,"False")]
        if flagged:
            plotted.append(("Flagged",flagged))
        return plotted
    def panel(title,y,series,reference=False):
        return title,"Orbitals  N",y,list(range(3,13)),reference,series
    label = r"Finite-size  $\widehat{\Delta}_S$"
    panels = [
        panel("Primary estimates and deeper checks",label,
              [("J",series("DeltaS_J2")),("T",series("DeltaS_T2")),
               *deep(("Deep J","deep_J"),("Deep T","deep_T"))]),
        panel("Reference energy units",r"$(t/3)/(j/2)$",
              [("V2",series("scale_T2_over_J2")),*deep(("Deep","deep_ratio"))],True),
        panel("Full energy widths of scalar states",r"$\|(H-E)\psi\| / s$",
              [("Vacuum",series("r0_over_s")),("Scalar",series("rS_over_s"))]),
        panel("Energy widths at the reference scales",r"$\|(H-E)\psi\|$ / gap",
              [(r"$J/j_2$",series("rJ_over_j2")),(r"$T/t_2$",series("rT_over_t2")),
               (r"Vacuum / $j_2$",series("rPairVac_over_j2")),
               (r"Vacuum / $t_2$",series("rPairVac_over_t2"))])]
    return chart("DeltaS",panels,"Singlet scalar    /    Conditional finite-size dimensions",
                 "Half filling   ·   g = 1   ·   Deep checks at N = 3 to 7. Flagged cases retain both available estimates.",
                 "The energy widths quantify mixing in each trial state. They are not statistical uncertainties. Unresolved ratios are omitted.")


def report(rows):
    def show(x,*fields):
        return [x["N"]]+[f(x[k] or None,7) for k in fields]
    primary = [show(x,"DeltaS_J2","DeltaS_T2","scale_T2_over_J2","DeltaS_Jblock",
                    "DeltaS_Tblock","pair_J2","all2_J2") for x in rows]
    diagnostics = [show(x,"r0_over_s","rS_over_s","rJ_over_j2","rT_over_t2",
                        "rPairVac_over_j2","rPairVac_over_t2") for x in rows]
    deep = []
    for x in rows:
        if x["verified_low_modes"]:
            deep.append([*show(x,"deep_J","deep_T","deep_ratio"),
                         "通过" if x["verified_low_modes"]=="True" else "未通过",
                         "一致" if x["depth2_matches"]=="True" else "不一致",
                         x["flags"].replace("|","、") or "无"])
    need(len(deep)==5)
    last = rows[-1]
    need(last["N"]=="12")
    main,alt,rho = (f(last[k] or None,7) for k in ("DeltaS_J2","DeltaS_T2","scale_T2_over_J2"))
    body = [
        "# S 的有限尺寸标度维数估计与收敛检验",
        "SO(3) Block Ritz 2.0.0　·　半填充　·　每味 N 个轨道　·　g = V₀ = 1",
        f"**N = 12**　按守恒流候选 J 定标得到 {main}，按应力张量候选 T 定标得到 {alt}。"
        f"两种能量单位之比 ρ 为 {rho}。这些数值描述有限试探子空间，尚不能作为无限尺寸标度维数。即使变分能量有上界，能隙差和维数比也没有同样的上界保证。",
        "S 取总角动量 ℓ = 0、内部 SO(5) 单态、粒子空穴偶扇区的首个非真空候选。"
        "三维共形场论的球柱对应给出 E−E₀ = (v/R)Δ，v 是速度，R 是球半径。"
        "若 J 和 T 已正确识别，受保护的维数分别为 2、3。令 s 为标量最低两根之差，"
        "j₂、t₂ 为对应通道二列最低根减去二列基准真空。主值采用 2s/j₂，交叉值采用 3s/t₂。"
        "ρ = (t₂/3)/(j₂/2)，标尺相容时应接近 1。"
        "参见 [Simmons-Duffin §6.3](https://arxiv.org/pdf/1602.07982#page=31)"
        " 与[守恒算符维数](https://arxiv.org/pdf/1602.07982#page=40)。",
        "![标度维数与能量宽度](DeltaS.png)",
        "## 逐尺寸估计",
        markdown(["N","J₂ 主值","T₂ 交叉值","ρ","J 换真空","T 换真空","pair 用 J₂","all2 用 J₂"],primary),
        "主标量空间 shared2 同时保留解析真空 A、所有独立去接触标量及各自的一次完整 H 作用。"
        "换真空的两列还把分母中的真空替换成 shared2 的最低根。pair 仅保留 A 和 HA，"
        "all2 再加入额外接触方向的 H 像。N = 2 在规定试探空间中缺少第二个独立标量态，另留在 DeltaS.csv。"
        "N = 3 的 T 两列不独立，T₂ 定标缺失。N = 3、4 的 pair 和 shared2 空间相同，二者吻合不表明收敛。"
        "破折号表示未定义或未能从舍入中分辨，不能当作零。"
        "表格保留各列状态。MISSING_S 表示标量根不足，MISSING_SCALE 表示定标缺失，"
        "NONPOSITIVE_SCALE 表示分母非正，CONDITIONAL 表示可计算的条件估计。",
        "## 小尺寸独立控制",
        markdown(["N","深投影 J","深投影 T","ρ","低态核对","同深度复算","标记"],deep),
        "小尺寸试探端以解析种子生成多步 Krylov 子空间。两条标尺都使用同一个改进真空。"
        "深投影列保留所有最终尝试，未通过行只供诊断，图中若有此类行则另标 Flagged。"
        "同深度复算只检查第 2 步的空间秩和能级，低态核对检验最终能级、量子数、残差与独立参考谱。独立参考端使用显式多体基底对角化，"
        "在双方封存后比对能谱、量子数与权重。参考本征矢没有进入可扩展求解器或试探端。",
        "## 完整能量残差",
        markdown(["N","r₀/s","rₛ/s","rⱼ/j₂","rₜ/t₂","rᵦ/j₂","rᵦ/t₂"],diagnostics),
        "r = ‖(H−E)ψ‖ 是归一化试探态的能量标准差。0、S 指 shared2 最低两态，"
        "b 指 pair 基准真空，J、T 指相应二列问题最低态。完整残差可揭示试探空间外的分量。"
        "它不等于统计误差，也不能单独判断是否漏掉更低态。所有能级均为确定性计算。"
        "共享作用核时两次迹核验有共同的系统误差。独立显式四阶矩对照在标量通道到 N = 6，"
        "在 J、T 到 N = 7。没有假定 g = 1 处于临界点，也没有作无限尺寸拟合。",
        "## 复算",
        "1. 解开 so3-spectrum-2.0.0.zip，在解出的顶层目录运行 "
        "\x60python -I -B -S so3_deep/run.py --n 3 4 12 --out study.zip\x60。"
        "主程序只依赖 Python 3.9 以上的标准库。N 是互不重复的整数，N ≥ 2，运算量随尺寸增长。",
        "2. 保持四个结果压缩包原样，在本目录运行 \x60python -I -B -S readback.py\x60。"
        "脚本依据随包清单核对摘要，逐行从原始根换算比值、检查所有同深度对照及能量宽度表。"
        "若需验证来源，先用工作树中独立保存的 SHA-256 核对外层归档。"
        "它不承担从算符重算矩阵的工作。",
        "3. Block-results.zip 保存分数矩阵、系数和所有定标。Control-results.zip 保存独立基底控制、"
        "深度序列和所有标记。Residual-results.zip 和 Scales-results.zip 分别保存标量和参考通道的"
        "完整作用矩阵、各支残差与核验。每包内都有来源表 sources.json。"
        "外层归档的摘要由工作树内对应回执另行保存。"]
    return ("\n\n".join(body)+"\n").encode()


def publish(ticket,block="block1",control="control1",residual="residual1",scales="scales1"):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch(r"study[1-9][0-9]*",ticket))
    dest,receipt = DEST/ticket,HERE/(ticket+".json")
    need(not dest.exists() and not receipt.exists())
    code = "so3-spectrum-2.0.0.zip"
    files = {code:(DEST/"release2"/code).read_bytes(),"readback.py":(HERE/"readback.py").read_bytes()}
    need(digest(files[code])==json.loads((BASE/"release2.json").read_bytes())["archive"])
    paths = [BASE/"release2.json",BASE/"artifacts.py",HERE/"readback.py",HERE/"publish.py"]
    groups = []
    for kind,tag in zip(ORDER,(block,control,residual,scales)):
        lower = kind.lower()
        need(re.fullmatch(lower+r"[1-9][0-9]*",tag))
        base = BASE if kind=="Block" else BASE/lower
        folder = DEST if kind=="Block" else ROOT/"scratch"/("so3_"+lower)
        name = kind+"-results.zip"
        doc = base/(tag+".json")
        entry = json.loads(doc.read_bytes())
        need(entry["ticket"]==tag and entry["archive"]==name)
        files[name] = (folder/tag/name).read_bytes()
        need(digest(files[name])==entry["sha256"])
        script = base/"verify_release.py"
        args = [block] if kind=="Block" else [block,control]
        if kind in ("Residual","Scales"):
            args.append(tag)
        check(script,*args)
        paths += [script,doc]
        groups.append(dict(kind=kind,ticket=tag,archive=name,sha256=entry["sha256"]))
    files["DeltaS.csv"] = make(files)
    rows = table(files["DeltaS.csv"])[1:]
    need([int(r["N"]) for r in rows]==list(range(3,13)))
    files.update(figures(rows))
    files["README.md"] = report(rows)
    h = bundle(dest,receipt,"S-study-2.0.0.zip",source_hashes(ROOT,git,paths),files,groups)
    check(dest/"readback.py")
    print("STUDY VERIFIED",ticket,h)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException:
        sys.exit("STUDY BLOCKED")
