"""Render only the frozen, verified 2026-12-15 Ising 4 release.

Usage: python -I -B experiments/so3_deep/ising4/publish.py
Run after campaign.py release, exactly once, from the worktree root.
No physical solves and no control over selection, score or cuts.
"""
from pathlib import Path
from hashlib import sha256
import json
import io
import zipfile
from cryptography.fernet import Fernet

HERE = Path(__file__).resolve().parent
RUN = "i4_261215_kk01"
ROOT = HERE.parents[2]/"scratch"/"ising4"/RUN
LOCKS = {
    "freeze.json": "1cc44395307b53c36ed1c3043048b4f66bda7faa768838a0f9509fb58b8de45e",
    "pair.lock": "4fabca7b9a9fac81322559fa5b3d7b50e5277d9e696b1d79c58cbbf97990769e",
    "audit.lock": "ff18eef512a5c78d1c492ad02cd531844eff34a4581419771efc81b298b8ea5b",
}
LABELS = ("E0 Eσ Eε ET Edσ Edε gσ gε gT gdσ gdε h hε Δσ Δε ΔT hε/h "
          "wDσ wDε wKσ wKε wPσ wPε").split()


def flat(xs):
    if isinstance(xs, list):
        return [x for row in xs for x in flat(row)]
    return [xs]


def read(path):
    return json.loads(path.read_bytes())


def emit(lines, keys, rows):
    lines.extend(["", "|"+"|".join(keys)+"|", "|"+"---|"*len(keys)])
    for row in rows:
        lines.append("|"+"|".join(str(x) for x in row)+"|")
    lines.append("")


def main():
    for name, expected in LOCKS.items():
        if sha256((ROOT/name).read_bytes()).hexdigest() != expected:
            raise ValueError("unexpected release")
    config = read(ROOT/"freeze.json")
    pair = read(ROOT/"pair.lock")["receipts"]
    audit = read(ROOT/"audit.lock")["receipts"]
    lines = ["# Ising 4 揭盲数据表", "",
             "本页含物理数值，后续盲测禁止读取。独立预注册见 [plan.md](plan.md)。",
             "", "运行 "+RUN+"，提交 "+config["commit"]+"。固定文件 SHA-256 摘要如下。"]
    emit(lines, ["文件", "摘要"], LOCKS.items())
    lines.extend(["## 资源与覆盖", "",
                  "每个作业提交时请求单任务 1 CPU，数值段配置为单线程。Slurm 的 15 条 scontrol 记录均为 NumCPUs=2。核心秒数和峰值常驻内存来自进程自身。ED 包括完整对称性验证和跃迁，未含随后的同空间求和。"
                  "封存秒数从进入工作进程到密文写完，含各自子任务。内存为进程峰值，不能相加解释为同时峰值。"
                  "编译的一次性墙秒、用户秒、系统秒和峰值 KiB 为 "+config["build"]["wall_user_system_kb"]+"。"])
    scores, resources, cover, tasks = {}, [], [], []
    for n in config["sizes"]:
        complete = True
        for role in ("mc", "ref", "audit"):
            tag = role+str(n)
            receipt = (audit if role == "audit" else pair)[tag]
            tasks.append([tag, receipt["job"], receipt["ok"], f'{receipt["wall"]:.3f}',
                          receipt["self_kb"], receipt["child_kb"], receipt["sealed"][:16]])
            complete &= receipt["ok"]
        if not complete:
            lines.append(f"N={n} 的父任务未完成，保留密文并判失败。")
            continue
        folder = ROOT/("audit"+str(n))
        blob = (folder/"product.sealed").read_bytes()
        if sha256(blob).hexdigest() != audit[folder.name]["sealed"]:
            raise ValueError("audit envelope mismatch")
        released = ROOT/"released"/folder.name/"score.json"
        with zipfile.ZipFile(io.BytesIO(Fernet((folder/"seal.key").read_bytes()).decrypt(blob))) as z:
            if z.read("score.json") != released.read_bytes():
                raise ValueError("score changed after release")
        score = read(released)
        if not score["audit"]["ok"] or score["n"] != n:
            raise ValueError("unverified audit")
        scores[n] = score
        a, c = score["audit"], score["cost"]
        resources.append([n, *[f'{c[k]:.4f}' for k in ("mc_wall","mc_cpu","ed_wall","ed_cpu")],
                          c["mc_rss_kb"], c["ed_rss_kb"]])
        cover.append([n, a["draws"], a["observed_words"], a["m0dim"],
                      *[",".join(map(str, sizes)) for sizes in (*a["widths"], a["dims"])],
                      f'{max(a["max_over_tolerance"].values()):.3g}'])
    emit(lines, ["N","MC 墙秒","MC CPU 秒","ED 墙秒","ED CPU 秒","MC KiB","ED KiB"], resources)
    lines.append("维数顺序为 (0,+)、(0,−)、(2,+)、(1,−)、(1,+)。末列为机审记录的 max_over_tolerance 比较项的最大值。")
    emit(lines, ["N","抽样行","不同占据字","M=0 维数","A 秩","B 秩","完整扇区维数","最大容差比"], cover)
    emit(lines, ["任务","作业","封存成功","封存秒","主进程 KiB","子进程 KiB","密文摘要前 16 位"], tasks)
    lines.extend(["## 联合结果与逐项筛查", "",
                  "A 为诊断档，B 为主档。SE 为合并删块标准误，w 为多重比较半宽。S 为同试探空间确定性求和。"
                  "wD 是单家族权重，wK 只含向量降到标量的通道，wP 是标量低 Q 权重。"
                  "能标 h 来源于候选 dσ 间距，归属不明时维数仅为形式比值。失败量表中 bias 括号内为配对删块偏差估计，门槛为 0.5 SE 加 1e−8。完整复本、偏差、删块和协方差保存在独立封存产品中。"])
    for n, y in scores.items():
        fail = []
        for key, grid in y["checks"].items():
            vals = flat(grid)
            if not all(vals):
                fail.append(f"{key} {vals.count(False)}/{len(vals)}")
        lines.extend([f"### N={n}", "", "全部通过。" if y["passed"] else "未通过项及失败数 / 总数为 "+"，".join(fail)+"。"])
        detail = []
        for key, grid in y["checks"].items():
            vals = flat(grid)
            if all(vals):
                continue
            if len(vals) == 2*len(LABELS):
                for depth, flags in zip(("A", "B"),grid):
                    bad = [k for k, ok in zip(LABELS, flags) if not ok]
                    if key == "bias":
                        bias = y["bias"][0][int(depth == "B")]
                        bad = [f"{k} ({b:.4g})" for k,b,ok in zip(LABELS,bias,flags) if not ok]
                    if bad:
                        detail.append([key, depth, "、".join(bad)])
            elif key == "stable":
                detail.append([key, "B−A", "、".join(k for k, ok in zip(LABELS, vals) if not ok)])
            elif key == "independent_T":
                detail.append([key, "、".join(a for a, ok in zip(("A","B"), vals) if not ok), "ΔT"])
            else:
                raise ValueError("unexpected screen type in this pinned release")
        if detail:
            emit(lines, ["门槛", "档", "未通过的量"], detail)
        rows = []
        for j, label in enumerate(LABELS):
            data = []
            for depth in (0,1):
                data.extend([y["mc"][0][depth][j], y["se"][0][depth][j], y["w"][depth][j],
                             y["trial"][depth][j]])
            rows.append([label, *[f"{v:.8g}" for v in (*data, y["ref"][j])]])
        emit(lines, ["量","MC A","SE A","w A","S A","MC B","SE B","w B","S B","ED"], rows)
    path = HERE/"RESULTS.md"
    output = "\n".join(lines)
    if path.is_file():
        if path.read_text(encoding="utf8") != output:
            raise ValueError("published table differs")
        return
    with path.open("x", encoding="utf8", newline="\n") as f:
        f.write(output)


if __name__ == "__main__":
    main()
