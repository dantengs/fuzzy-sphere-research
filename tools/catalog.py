"""Build navigation from the two curated source inventories. Never imports archived code."""
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import quote
from collections import Counter, defaultdict

ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "index"
GROUPS = {
    1: ("SO(5) DQCP", "PQMC"), 2: ("SO(5) DQCP", "Independent MC"),
    3: ("Ising / GNY", "PQMC + ED"), 4: ("Ising / SO(5) DQCP", "SO(3) Ritz"),
    5: ("Ising", "Auxiliary field G/K"), 6: ("Ising", "Ground-state projection"),
    7: ("Ising", "Series / boundary sampling"), 8: ("Ising", "Even-sector GEVP"),
    9: ("Ising", "Determinant"), 10: ("Ising", "Transfer matrix"),
    11: ("Ising", "Block Lanczos"), 12: ("SO(5) DQCP", "Matched projection"),
    13: ("SO(5) DQCP", "Estimators"), 14: ("SO(5) DQCP", "Operators"),
    15: ("SO(5) DQCP", "Angular correlations"), 16: ("SO(5) DQCP", "DMRG"),
    17: ("SO(5) DQCP / O(5)", "ED"), 18: ("SO(5) DQCP / O(5)", "Exact L"),
    19: ("Ising", "ED"), 20: ("Ising / SO(5) DQCP", "ED / SO(3)lver"),
    21: ("SO(5) DQCP", "ED / Tcc"), 22: ("O(5) vector", "ED"),
    23: ("SO(5) DQCP", "DMRG"), 24: ("Shared", "MC / methods"),
    25: ("Shared", "ED / algorithms"), 26: ("SO(5) DQCP", "Spectroscopy"),
    27: ("SO(5) DQCP", "Published MC reanalysis"),
}


def classify(name):
    section = int(name[:2])
    model, method = GROUPS[section]
    lower = name.lower()
    if section in (3, 4, 17, 18, 20, 24, 25, 26):
        if "ising_transfer" in lower:
            model = "SO(5) DQCP / Ising"
        elif "gny" in lower or "ising_sphere_v2" in lower:
            model = "Ising GNY"
        elif "ising" in lower:
            model = "Ising"
        elif "so5" in lower or "dqcp" in lower and "/o5" not in lower:
            model = "SO(5) DQCP"
        elif "/o5" in lower or "_o5_" in lower:
            model = "O(5) vector"
    if section == 24 and "/learning/" in lower:
        method = "Model / methods"
    if section == 26 and "blind" in lower:
        method = "Spectral classification"
    return model, method


def rows():
    for name in ("files", "supplement"):
        with (INDEX / (name + ".csv")).open(encoding="utf8", newline="") as file:
            yield from csv.DictReader(file)


def catalog():
    papers = defaultdict(list)
    docs = []
    counts = Counter()
    entries = defaultdict(list)
    for row in rows():
        name = row["path"]
        section = name.split("/")[0]
        counts[section] += 1
        path = ROOT / name
        suffix = path.suffix.lower()
        if suffix not in {".md", ".rst", ".tex", ".pdf", ".txt", ".py", ".jl", ".wl", ".cpp", ".wls"}:
            continue
        doc = suffix in {".md", ".rst", ".tex", ".pdf", ".txt"}
        data = path.read_text(encoding="utf-8-sig") if suffix != ".pdf" else ""
        for ref in set(re.findall(r"(?<![0-9.])((?:0[7-9]|1[0-9]|2[0-6])(?:0[1-9]|1[0-2])\.\d{4,5})(?![0-9.])", data)):
            papers[ref].append((not doc, len(name), name))
        if not doc:
            continue
        title = path.name
        if suffix == ".md":
            match = re.search(r"^#\s+([^\n]+)", data[:3000], re.M)
            if match:
                title = re.sub(r"\s+", " ", match[1]).strip()[:155]
        if title.startswith(("=", "+", "-", "@")):
            title = "'" + title
        docs.append([*classify(name), section, title, name, row["sha256"]])
        entries[section].append(name)
    with (INDEX / "documents.csv").open("w", encoding="utf-8-sig", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["model_scope", "method", "section", "title_or_file", "path", "sha256"])
        writer.writerows(sorted(docs))
    out = ["# 文档与源码目录", "",
           "[研究路线](../README.md) · [文档清单](documents.csv) · [文献与引用位置](literature.md)", "",
           f"两份来源清单共 {sum(counts.values()):,} 个文件，其中 Markdown、TeX、PDF、RST 和文本资料共 {len(docs):,} 份，按路径计，含多版记录、测试说明和少量文本配置。目录导航、生成索引和库级工具另计。",
           "", "在文档清单中用模型、方法、标题或文件名检索。模型列根据目录和文件名提供初步范围，联合项目会跨模型。判定具体模型请核对哈密顿量和扇区。表中方法为所在分区的主题。", "",
           "| 模型范围 | 方法 | 路径 | 文件 | 文本与文档 |", "|---|---|---|---:|---:|"]
    for key in sorted(counts):
        model, method = GROUPS[int(key[:2])]
        out.append(f"| {model} | {method} | [{key}](../{key}/) | {counts[key]} | {len(entries[key])} |")
    (INDEX / "README.md").write_text("\n".join(out) + "\n", encoding="utf8")
    bib = (ROOT / "references.bib").read_text(encoding="utf8")
    refs = {}
    for item in bib.split("@misc{")[1:]:
        ident = re.search(r"eprint = \{([^}]+)\}", item)[1]
        title = re.search(r"title = \{\{(.*?)\}\},", item, re.S)[1]
        author = re.search(r"author = \{(.*?)\},", item, re.S)[1]
        if ident in refs:
            raise ValueError("duplicate reference " + ident)
        refs[ident] = (title, author)
    out = ["# 参考论文与本库的引用位置", "",
           "[致谢和改编说明](../ACKNOWLEDGMENTS.md) · [完整 BibTeX](../references.bib)", "",
           f"按 arXiv 编号列出 {len(refs)} 条文献。每条最多链接两处提及该编号的历史资料。部分论文只用于背景调研或比较，没有对应的本地实现。原始论文和最终版本以作者发布页为准。", ""]
    for ident, (title, author) in sorted(refs.items()):
        out.extend([f"### [{ident}](https://arxiv.org/abs/{ident})　{title}", "", author, ""])
        locs = []
        seen = set()
        for _, _, name in sorted(papers[ident]):
            section = name.split("/")[0]
            if section in seen:
                continue
            seen.add(section)
            locs.append(f"[{section} · {Path(name).name}](../{quote(name)})")
            if len(locs) == 2:
                break
        out.extend([" · ".join(locs) or "[库级致谢](../ACKNOWLEDGMENTS.md)", ""])
    (INDEX / "literature.md").write_text("\n".join(out), encoding="utf8")
    print(len(docs), "documents,", len(refs), "references")


def sums():
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT).decode("utf8").split("\0")
    with (ROOT / "SHA256SUMS").open("w", encoding="utf8", newline="\n") as file:
        for name in sorted(names):
            if not name or name == "SHA256SUMS":
                continue
            path = ROOT / name
            if path.is_symlink() or any(c in name for c in "\r\n\\"):
                raise ValueError(name)
            file.write(hashlib.sha256(path.read_bytes()).hexdigest() + "  " + name + "\n")


if __name__ == "__main__":
    if sys.argv[1:] == ["--sums"]:
        sums()
    elif not sys.argv[1:]:
        catalog()
    else:
        raise SystemExit("Use either no options or --sums after staging the files")

