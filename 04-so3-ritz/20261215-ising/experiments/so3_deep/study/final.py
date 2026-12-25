"""Merge individually approved archives, keeping the independent trial and reference separate."""
import csv
from io import BytesIO, StringIO
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import zipfile

if not (__debug__ and sys.flags.dont_write_bytecode and sys.flags.isolated):
    raise RuntimeError("use python -I -B")
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
ROOT=BASE.parents[1]
DEST=ROOT/"scratch/so3_deep"
CAP=BASE/"capped"
EXT=BASE/"extension"
CAPOUT=ROOT/"scratch/so3_capped"
EXTOUT=ROOT/"scratch/so3_extension"
sys.path[:0]=[str(HERE),str(BASE)]
from artifacts import bundle, csv_data, digest, f, markdown, need, source_hashes
from cap_chart import figure

ORIGINAL="S-dimensions.zip"
NEW="Capped-results.zip"
LARGE="Extra-shell.zip"
SOURCE="so3-capped-2.1.0.zip"
TRIAL="check.zip"
RESP="Response-results.zip"
RESPDIR=BASE/"response"
RET=CAP/"retention"
CASES=("DeltaS_J","DeltaS_T","ratio")
WIDTH=("r0_over_s","rS_over_s","rJ_over_j","rT_over_t")
SIGNED=("r2_0","r2_S","r2_J","r2_T")


def git(*args):
    return subprocess.run(["git","--no-replace-objects",*args],cwd=ROOT,check=True,
                          capture_output=True).stdout


def table(data):
    return list(csv.DictReader(StringIO(data.decode("utf-8-sig"))))


def inside(data,name):
    with zipfile.ZipFile(BytesIO(data)) as z:
        meta=json.loads(z.read("sources.json"))
        need(sorted([*meta["files"],"sources.json"])==z.namelist())
        result=z.read(name)
        need(digest(result)==meta["files"][name])
    return result


def csv_dict(rows):
    columns=list(rows[0])
    need(all(list(r)==columns for r in rows))
    return csv_data([columns]+[list(r.values()) for r in rows])


def join(files):
    """No interpolation, reflection of flags into physics choices, or fitted gap."""
    original=table(inside(files[ORIGINAL],"DeltaS-all.csv"))
    need([int(r["N"]) for r in original]==list(range(2,13)))
    filtered=inside(files[ORIGINAL],"Filtered-results.zip")
    check=table(inside(filtered,"dimensions.csv"))+table(inside(files[LARGE],"dimensions.csv"))
    need([int(r["N"]) for r in check]==list(range(3,9)))
    cartan=table(files["cartan/filtered.csv"])+table(files["cartan/extension.csv"])
    for x,y in zip(check,cartan):
        need(all(x[k]==y[k] for k in ("N","verified_low_modes","flags")))
    need(len(cartan)==len(check))
    levels=table(inside(files[NEW],"dimensions.csv"))
    compare=table(inside(files[NEW],"sensitivity.csv"))
    need(len(levels)==240 and len(compare)==80)
    files["depths.csv"]=inside(files[NEW],"dimensions.csv")
    files["sensitivity.csv"]=inside(files[NEW],"sensitivity.csv")
    files["explicit.csv"]=csv_dict(check)
    files["Cartan.csv"]=csv_dict(cartan)
    out=[]
    for old in original[1:]:
        n=int(old["N"])
        def primary(d):
            item,=[q for q in levels if int(q["N"])==n and int(q["depth"])==d and float(q["cut"])==1.e-8]
            return item
        d2,d7,d8=map(primary,(2,7,8))
        diag,=[r for r in compare if int(r["N"])==n and int(r["depth"])==8]
        x=check[n-3] if n<=8 else {}
        row={"N":n}
        for name,r in (("d8",d8),("d7",d7),("d2",d2)):
            for k in (*CASES,"s","j","t","flags"):
                row[name+"_"+k]=r[k]
        row["sensitivity"]=diag["sensitivity"]
        row.update({k:d8[k] for k in (*WIDTH,*SIGNED,"rank_S","rank_J","rank_T")})
        for channel in ("J","T"):
            row["original_"+channel]=old["DeltaS_"+channel+"2"]
            row["shared2_"+channel]=old["DeltaS_"+channel+"block"]
        for k in CASES:
            row["explicit_"+k]=x.get("scale_ratio" if k=="ratio" else k,"")
        for k in ("s","j","t"):
            row["explicit_"+k]=x.get(k,"")
        for k in ("verified_low_modes","flags","depth2_matches"):
            row[k]=x.get(k,"")
        row["cartan_status"]=cartan[n-3]["status"] if n<=8 else ""
        for k in ("DeltaS_J","DeltaS_T"):
            for label,ref in (("d2",d2),("d7",d7),("explicit",x)):
                row[k+"_d8_minus_"+label]=(
                    float(d8[k])-float(ref[k]) if d8[k] and ref.get(k) else "")
        out.append(row)
    files["DeltaS.csv"]=csv_dict(out)
    return out


def signal(files,rows):
    """Post-release joins only. Keep the failed low-mode comparisons visible."""
    def index(data,name,key,select):
        entries=table(inside(data,name))
        ans={}
        for r in entries:
            if select(r):
                need(r[key] not in ans)
                ans[r[key]]=r
        return ans

    def fixed(r):
        return r["leg"]=="0" and float(r["cut"])==1.e-8

    response=files[RESP]
    current=index(response,"response.csv","N",lambda r:fixed(r) and r["depth"]=="8")
    previous=index(response,"response.csv","N",lambda r:fixed(r) and r["depth"]=="7")
    slopes=index(response,"adjacent.csv","Nhigh",lambda r:fixed(r) and r["depth"]=="8")
    small=inside(files[ORIGINAL],"Filtered-results.zip")
    explicit=index(small,"diagnostics.csv","N",lambda r:r["sector"]=="S")
    other=index(files[LARGE],"diagnostics.csv","N",lambda r:r["sector"]=="S")
    separate=index(files[ORIGINAL],"diagnostics.csv","N",lambda r:True)
    need(set(explicit)==set(separate)==set(map(str,range(3,8))) and set(other)=={"8"})
    explicit.update(other)
    need(set(current)==set(previous)==set(map(str,range(3,13))))
    need(set(slopes)==set(current)-{"3"})
    keys="N DeltaS_J DeltaS_T transformed_DeltaS_J transformed_DeltaS_T m connected weight cluster_weight r0_over_connected"
    checks=[]
    primary,comparison,nesting=[],[],[]
    for row in rows:
        n=str(row["N"])
        r=current[n]
        point=slopes.get(n,{})
        z=explicit.get(n,{})
        w=z.get("connected_weight","")
        b=z.get("connected_norm","")
        m=str(float(b)*math.sqrt(float(w))) if w and b else ""
        y=separate.get(n,{})
        direct=y.get("m_N","")
        if m and direct:
            need(abs(float(m)-float(direct))<=1.e-8*max(abs(float(m)),abs(float(direct))))
        for name in ("DeltaS_J","DeltaS_T"):
            ref=row["d8_"+name]
            need((not ref and not r[name]) or (ref and r[name] and
                 abs(float(ref)-float(r[name]))<=1.e-6*max(1.,abs(float(ref)),abs(float(r[name])))))
        out={k:r[k] for k in keys.split()}
        out.update(overlap_S_d7=previous[n]["overlap_S"],original_flags=r["original_flags"],
                   contact_flags=r["contact_flags"],point_slope=point.get("point_slope",""),
                   eligible=point.get("eligible",""),explicit_norm=b,explicit_weight=w,explicit_m=m,
                   verified_low_modes=row["verified_low_modes"],flags=row["flags"],separate_m=direct,
                   amplitude_ok=y.get("amplitude_ok",""))
        checks.append(out)
        def display(keys):
            return [f(out[k] or None,7) for k in keys.split()]
        primary.append([n,*display("m connected weight r0_over_connected overlap_S_d7"),
                        r["contact_flags"].replace("|",", ") or "—"])
        status={"True":"通过","False":"未通过","":"—"}[row["verified_low_modes"]]
        comparison.append([n,*display("DeltaS_J transformed_DeltaS_J DeltaS_T transformed_DeltaS_T "
                           "point_slope explicit_m explicit_weight"),status])
    files["contact.csv"]=csv_dict(checks)
    changes=table(files["retention/depth.csv"])
    need(len(changes)==1680)
    for r in changes:
        if fixed(r) and r["depth"]=="8" and r["sector"]=="S" and r["root"]=="0":
            nesting.append([r["N"],r["rank_old"],r["rank_new"],
                            *[f(r[k] or None,7) for k in ("loss","rise","margin")],r["flag"]])
    need([r[0] for r in nesting]==list(current))
    lines=[
        "# 标量态的算符检验与误差来源",
        "本页汇总固定于主阈值的第八层和同一阈值下第七层的检查。"
        "完整数值见 [contact.csv](contact.csv)，所有阈值与深度见 [Response-results.zip](Response-results.zip)。"
        "角动量、粒子空穴宇称和内部表示筛选确定了量子数，仍须判断候选态是否与所求局域算符对应。",
        "## 接触算符测到了多少信号",
        "V = −∂H/∂g 是调节耦合的接触算符。令 y = (V − ⟨V⟩₀)|0⟩，"
        "b = ‖y‖，m = |⟨S|y⟩|，w = m²/b²。w 是第一个非真空标量态所占的连通权重。"
        "r₀ 是变分真空的残差。重叠模方比较第七层与第八层的标量激发。"
        "残差平方为负时不取平方根，诊断保留。小 w 也可能受到微观高能分量的影响。",
        markdown(["N","m","b","w","r₀/b","七至八层重叠²","接触标记"],primary),
        "## 更换试探空间和直接计算跃迁",
        "变换列对每个扇区统一使用 (ΛI − D) 的正平方根，D = H − (2N − 1)I，Λ = 6(2N − 1)。"
        "只采用原始零、一、二次矩能复算变换后的能量。变换前后维数的差不具有误差上界的意义。"
        "点值列给出相邻尺寸的局域幅度对数斜率。固定磁长令 R² = (N − 1)/2，"
        "点值为 N²m / [(4πR²)²(2N − 1)]。斜率等于点值对 R 的对数差商取负。"
        "它会放大有限尺寸修正和态制备误差，不参与能隙定标。",
        "显式列取完整中性基底中独立试探的连通范数与单态权重，用二者还原 m。"
        "另在 N = 3 至 7 与已发布的直接跃迁逐项比较。N = 8 没有另一次直接跃迁作业。"
        "原低态标记未通过的尺寸仅供排查，所有缺失留空。显式作业不向受限空间提供输入。",
        markdown(["N","J 定标","变换 J","T 定标","变换 T","点值斜率","显式 m","显式 w","原低态检查"],comparison),
        "## 为什么加深一层后能量可能回升",
        "下表只列第七层走到第八层的真空。相对阈值会重新筛选方向。"
        "旧真空投进当前保留空间后，损失列是丢失部分的模方。回升量是新能量减旧能量，负值表示下降。"
        "余量为投影旧态的能量减去实际新能量，应在数值容差内非负。标记 1 表示原始能量回升超过规定阈值。",
        markdown(["N","旧秩","新秩","损失","回升量","余量","标记"],nesting),
        "这是发现能量回升后的追查。[原始记录](retention/depth.csv)保留两套求和、所有扇区和相邻层。"
        "第二根须同时投影旧的两根，并对投影后的二维空间取较高根作为上界。"
        "原始估计、物理标记和定标规则都不受此检查影响。详见[方案](retention/plan.md)和[复核](retention/review.md)。"]
    files["Signal.md"]=("\n\n".join(lines)+"\n").encode()


def report(rows):
    def values(v,*names):
        return [f(None if v[k] in (None,"") else v[k],7) for k in names]
    main,changes,small=[],[],[]
    for v in rows:
        n=v["N"]
        diag=v["d8_flags"].replace("|",", ") or "—"
        if v["sensitivity"]:
            diag=("层内敏感" if diag=="—" else diag+"，层内敏感")
        main.append([n,*values(v,"d8_DeltaS_J","d8_DeltaS_T","d8_ratio",*WIDTH),diag])
        changes.append([n,*values(v,"original_J","original_T","d2_DeltaS_J","d2_DeltaS_T",
                                 "d7_DeltaS_J","d7_DeltaS_T","d8_DeltaS_J","d8_DeltaS_T")])
        if v["verified_low_modes"]:
            status="通过" if v["verified_low_modes"]=="True" else "未通过"
            small.append([n,status,*values(v,"explicit_DeltaS_J","explicit_DeltaS_T",
                      "DeltaS_J_d8_minus_explicit","DeltaS_T_d8_minus_explicit"),
                      v["flags"].replace("|",", ") or "—",v["cartan_status"]])
    n=rows[-1]
    text=[
        "# 标量 S 的标度维数 · 有限球结果",
        "半填充，g = V₀ = 1，N 为每味轨道数，共 2N 个费米子。"
        "S 指总轨道角动量 ℓ = 0、内部 SO(5) 单态、粒子空穴偶扇区的首个非真空候选态。"
        "J 和 T 分别是 ℓ = 1 的内部伴随表示守恒流候选态和 ℓ = 2 的内部单态应力张量候选态。",
        "## N = 12 的主结果",
        ("用第 8 层相同真空得到 s = {}，j = {}，t = {}。以守恒流定标得到 **ΔS(J) = {}**，"
         "以应力张量定标得到 **ΔS(T) = {}**，能量单位之比 ρ = {}。"
         "这两个数共享标量和真空，不能平均成一个带统计误差的测量。").format(
            *values(n,"d8_s","d8_j","d8_t","d8_DeltaS_J","d8_DeltaS_T","d8_ratio")),
        "在共形场论的球面量子化中，真空以上的能量正比于标度维数，比例系数取决于球半径和速度。"
        "把三个扇区能量分别减去同一标量最低根，得到 s、j、t。若保护态身份成立，"
        "三维欧氏共形场论中的守恒流维数为 2、应力张量维数为 3。"
        "因此 ΔS(J) = 2s/j，ΔS(T) = 3s/t，ρ = (t/3)/(j/2)。"
        "这些数值仅用于输出定标。参阅 [Simmons-Duffin 讲义](https://arxiv.org/pdf/1602.07982) 中的圆柱量子化和幺正性界。",
        "![两种定标和残差](DeltaS.png)",
        "## 全部球的第 8 层估计",
        "主估计固定使用第一套求和、相对度量截断 10⁻⁸。r 为完整哈密顿量的能量残差范数。"
        "负的残差平方无法开方，表中对应相对宽度留空，原值在 DeltaS.csv 中。"
        "层内敏感表示另一个求和或度量阈值使有效秩改变或根、带符号方差或比值超过预设差异阈值。",
        markdown(["N","ΔS(J)","ΔS(T)","ρ","r₀/s","rS/s","rJ/j","rT/t","诊断"],main),
        "## 改变真空和试探空间",
        "原版是 2.0.0 的两种主标尺。它们以原有两列真空计算 j 和 t。"
        "2.1.0 的第 2 层改用与标量相同的真空，J、T 绝对根保持原约定。"
        "第 7 与第 8 层用于检查固定激发数上限下增加列数的影响。原版未满足全部秩条件的格子留空。",
        markdown(["N","原版 J","原版 T","二层 J","二层 T","七层 J","七层 T","八层 J","八层 T"],changes),
        "## 显式小球复核",
        "显式试探端从解析态开始，在完整中性多体基底逐步增加深度并投影。独立参考端另算低谱，"
        "仅在封存以后比较。表中给出的显式维数来自试探端最深一层。差值等于受限试探第 8 层减去显式试探结果。"
        "未通过的行保留供诊断，不应当作已验证低态。Cartan 列只复核简并电流子空间的总跃迁权重，不更改原标记。",
        markdown(["N","原判据","显式 J","显式 T","差 J","差 T","原标记","Cartan 复核"],small),
        "## 适用范围",
        "本次给出确定性的有限 N 估计。没有蒙卡统计误差。第 8 层仍有生成试探方向的激发上限。"
        "残差、改变定标或试探空间后的差异均不能解释成置信区间。固定总角动量和内部表示无法单独确认共形初级态。"
        "未进行临界参数扫描或受控无限尺寸外推。保留全部失败和低精度行，避免用数值贴近程度换根。",
        "另见[跃迁、变换定标和相邻层的检查](Signal.md)。当前截断内的稳定性不能保证向全空间收敛。"
        "这些结果不足以判断连续极限下 ΔS 与 3 的大小关系。",
        "主程序仅需要 N。压缩包内的 [2.1.0 源码](so3-capped-2.1.0.zip) 含编译和调用说明。"
        "[完整新计算](Capped-results.zip) 含所有矩阵、原始根和灵敏度表。[原版](S-dimensions.zip) 含历史确定性实验和 N ≤ 7 的对照。"
        "[N = 8](Extra-shell.zip) 为单独封存的显式对照。[入口复算](check.zip) 是独立目录运行的原始输出。"
        "所有文件摘要及来源写在 sources.json。",
        "解压后，可在含有 readback.py 的目录使用 Python 3.9 或更高版本运行 "
        "`python -I -B -S readback.py Capped-results.zip --show`，只用标准库从原始矩阵和各根系数复算。"
        "改用 check.zip 可核对独立入口的三个小球。若有外部可信的输入归档摘要，可追加 --sha256 和对应摘要。"
        "这项检验核对数值及换算，未重新对角化。"]
    return ("\n\n".join(text)+"\n").encode()


def publish(ticket):
    need(git("branch","--show-current").strip()==b"codex/fuzzy-sphere-so3-mc")
    need(re.fullmatch(r"final[1-9][0-9]*",ticket))
    dest,receipt=DEST/ticket,HERE/(ticket+".json")
    need(not dest.exists() and not receipt.exists())
    paths=[HERE/name for name in ("final.py","verify_final.py","cap_chart.py","cartan.py",
                                  "verify_cartan.py","cartan1.json","reviews/verified-complete1.md")]
    paths += [BASE/"artifacts.py",CAP/"reviews/verified-capped1.md",EXT/"reviews/verified-extension1.md"]
    paths += [CAP/k for k in ("reviews/cli1.md","reviews/cli1.json","reviews/release1.md","cli1_job.json",
                              "smoke.py","smoke.sh","portable.py","verify_release.py","readback.py")]
    paths.extend([RESPDIR/"reviews/verified-response1.md",CAP/"reviews/secondary.md"])
    paths.extend(RET/k for k in ("retention1.json","plan.md","review.md"))
    files,groups={},[]
    for name,root,where,tag in ((ORIGINAL,DEST,HERE,"complete1"),(NEW,CAPOUT,CAP,"capped1"),
                               (LARGE,EXTOUT,EXT,"extension1"),(SOURCE,CAPOUT,CAP,"release1"),
                               (TRIAL,CAPOUT,CAP,"cli1"),
                               (RESP,ROOT/"scratch/so3_response",RESPDIR,"response1")):
        path=where/(tag+".json")
        paths.append(path)
        stamp=json.loads(path.read_bytes())
        files[name]=(root/tag/name).read_bytes()
        if name in (NEW,LARGE,ORIGINAL,RESP):
            need(stamp["ticket"]==tag and stamp["archive"]==name)
            sha=stamp["sha256"]
        elif name==SOURCE:
            sha=stamp["archive"]
        else:
            sha=stamp["status"]["zip_sha256"]
        need(sha==digest(files[name]))
        groups.append(dict(archive=name,ticket=tag,sha256=sha))
    cartan=json.loads((HERE/"cartan1.json").read_bytes())
    for batch in ("filtered","extension"):
        raw=(DEST/"cartan1"/(batch+".csv")).read_bytes()
        need(cartan[batch]["sha"]==digest(raw))
        files["cartan/"+batch+".csv"]=raw
    for entry in ("retention1.json","plan.md","review.md"):
        files["retention/"+entry]=(RET/entry).read_bytes()
    proof=json.loads(files["retention/retention1.json"])
    trace=(CAPOUT/"retention1/depth.csv").read_bytes()
    need(digest(trace)==proof["files"]["depth.csv"]==proof["run"]["table"])
    need(proof["manifest"]["input_sha256"]==digest(files[NEW]))
    files["retention/depth.csv"]=trace
    sources=source_hashes(ROOT,git,paths)
    files["readback.py"]=(CAP/"readback.py").read_bytes()
    rows=join(files)
    signal(files,rows)
    files.update(figure(rows))
    files["README.md"]=report(rows)
    need(sources==source_hashes(ROOT,git,paths))
    value=bundle(dest,receipt,"S-scaling-2.1.0.zip",sources,files,groups)
    print("FINAL VERIFIED",ticket,len(rows),value)


if __name__=="__main__":
    try:
        publish(*sys.argv[1:])
    except BaseException as exc:
        import traceback
        print("BLOCKED",type(exc).__name__,[(Path(f.filename).name,f.lineno) for f in traceback.extract_tb(exc.__traceback__)])
        sys.exit(1)
