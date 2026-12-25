"""由 ledger.toml 生成 LEDGER.md 与 ledger.html。

用法（在本目录）：python -X utf8 build_ledger.py
只依赖标准库（Python ≥ 3.11 的 tomllib）。
"""
import json
import re
from html import escape as html_escape
import sys
import tomllib
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "ledger.toml"
TEMPLATE = HERE / "template.html"
OUT_MD = HERE / "LEDGER.md"
OUT_HTML = HERE / "ledger.html"

JOB_STATUS = {
    "running": "运行中", "pending": "排队/等依赖", "done": "完成", "failed": "失败",
    "cancelled": "取消", "superseded": "被取代", "void": "结果作废",
    "planned": "计划中", "unknown": "状态未记录",
}
BATCH_STATUS = {
    "running": "进行中", "waiting": "等待中", "done": "完成", "partial": "部分完成",
    "planned": "计划中", "history": "历史",
}
TODO_STATUS = {
    "ready": "可以开始", "blocked": "被阻塞", "optional": "可选", "deferred": "暂缓", "done": "已完成",
}
KIND = {"cluster": "集群作业", "analysis": "本地分析", "history": "历史摘要"}


def load():
    with SRC.open("rb") as f:
        data = tomllib.load(f)
    data.setdefault("workstream", [])
    data.setdefault("batch", [])
    data.setdefault("todo", [])
    for b in data["batch"]:
        b.setdefault("job", [])
    return data


def aliases(job_id):
    """合并写法的作业号展开成单个号：'3646/3647' → 两个，'4148–4152' → 五个。"""
    out = {job_id}
    for part in job_id.split("/"):
        part = part.strip()
        out.add(part)
        m = re.fullmatch(r"(\d+)[–-](\d+)", part)
        if m and 0 < int(m[2]) - int(m[1]) <= 50:
            out.update(str(k) for k in range(int(m[1]), int(m[2]) + 1))
    return out


def validate(data):
    """返回警告列表；状态值写错直接报错。"""
    errors, warns = [], []
    ws_ids = {w["id"] for w in data["workstream"]}
    job_ids = set()
    for b in data["batch"]:
        if b.get("ws") not in ws_ids:
            errors.append(f"batch {b['id']}: 未知 ws {b.get('ws')!r}")
        if b.get("status") not in BATCH_STATUS:
            errors.append(f"batch {b['id']}: 未知 status {b.get('status')!r}")
        if b.get("kind") not in KIND:
            errors.append(f"batch {b['id']}: 未知 kind {b.get('kind')!r}")
        for j in b["job"]:
            if j.get("status") not in JOB_STATUS:
                errors.append(f"job {j['id']}: 未知 status {j.get('status')!r}")
            if j["id"] in job_ids:
                warns.append(f"job {j['id']} 重复出现")
            job_ids.update(aliases(j["id"]))
    todo_ids = {t["id"] for t in data["todo"]}
    for t in data["todo"]:
        if t.get("status") not in TODO_STATUS:
            errors.append(f"todo {t['id']}: 未知 status {t.get('status')!r}")
    known = job_ids | todo_ids
    for b in data["batch"]:
        for j in b["job"]:
            for ref in [j.get("replaces"), j.get("replaced_by"), *j.get("after", [])]:
                if ref and ref not in known:
                    warns.append(f"job {j['id']}: 引用 {ref} 不在台账中（可能是区间或未单列的作业）")
    for t in data["todo"]:
        for ref in t.get("blocked_by", []):
            if ref not in known:
                warns.append(f"todo {t['id']}: blocked_by {ref} 不在台账中")
    if errors:
        sys.exit("ledger.toml 有错误：\n  " + "\n  ".join(errors))
    return warns


def stats(data):
    jobs = Counter(j["status"] for b in data["batch"] for j in b["job"])
    todos = Counter(t["status"] for t in data["todo"])
    return {"jobs": dict(jobs), "todos": dict(todos),
            "n_jobs": sum(jobs.values()), "n_batches": len(data["batch"])}


# ───────────────────────────── Markdown ─────────────────────────────
ICON = {"running": "🔵", "pending": "🟡", "done": "✅", "failed": "❌", "cancelled": "⛔",
        "superseded": "↪️", "void": "🚫", "planned": "📝", "unknown": "❔"}


def md_cell(s):
    return str(s or "").replace("|", "\\|").replace("\n", " ")


def job_rel(j):
    parts = []
    if j.get("replaces"):
        parts.append(f"取代 {j['replaces']}")
    if j.get("replaced_by"):
        parts.append(f"被 {j['replaced_by']} 取代")
    if j.get("after"):
        parts.append("依赖 " + "、".join(j["after"]))
    return "；".join(parts)


def build_md(data, st):
    m = data["meta"]
    L = [f"# {m['title']}", "",
         f"> 由 `ledger.toml` 自动生成，请勿手改本文件。更新：{m['updated']}；队列核对：{m['queue_checked']}。",
         f"> {m['note']}", ""]
    running = [(b, j) for b in data["batch"] for j in b["job"] if j["status"] in ("running", "pending")]
    L += ["## 当前在算与排队", "", "| 作业 | 名称 | 节点 | 状态 | 说明 |", "|---|---|---|---|---|"]
    for b, j in running:
        L.append(f"| {j['id']} | {md_cell(j.get('name'))} | {md_cell(j.get('node'))} | "
                 f"{ICON[j['status']]} {JOB_STATUS[j['status']]} | {md_cell(j.get('note') or job_rel(j))} |")
    L.append("")
    L += ["## 待办", ""]
    for t in data["todo"]:
        box = "x" if t["status"] == "done" else " "
        extra = f"（被 {'、'.join(t['blocked_by'])} 阻塞）" if t.get("blocked_by") and t["status"] == "blocked" else ""
        L.append(f"- [{box}] **{t['id']}** [{TODO_STATUS[t['status']]}] {t['title']}{extra}")
        if t.get("detail"):
            L.append(f"  - {t['detail']}")
    L.append("")
    for w in data["workstream"]:
        L += [f"## {w['id']} {w['title']}", "", w.get("goal", ""), ""]
        for b in [b for b in data["batch"] if b["ws"] == w["id"]]:
            open_attr = " open" if b["status"] in ("running", "waiting") else ""
            L.append(f"<details{open_attr}><summary><b>{b['title']}</b> · {b.get('date', '')} · "
                     f"{BATCH_STATUS[b['status']]} · {KIND[b['kind']]} · {len(b['job'])} 项</summary>")
            L.append("")
            if b.get("summary"):
                L += [b["summary"], ""]
            if b.get("points"):
                L += [f"- {p}" for p in b["points"]] + [""]
            for key, label in (("docs", "文档"), ("outputs", "输出")):
                if b.get(key):
                    L.append(f"{label}：" + "；".join(f"`{x}`" for x in b[key]))
                    L.append("")
            if b["job"]:
                L += ["| 作业 | 名称 | 节点/资源 | 时间 | 状态 | 说明 | 数据去向 |",
                      "|---|---|---|---|---|---|---|"]
                for j in b["job"]:
                    where = " / ".join(x for x in (j.get("node"), j.get("res")) if x)
                    when = " → ".join(x for x in (j.get("start"), j.get("end")) if x)
                    note = "；".join(x for x in (j.get("note"), job_rel(j)) if x)
                    L.append(f"| {md_cell(j['id'])} | {md_cell(j.get('name'))} | {md_cell(where)} | {md_cell(when)} | "
                             f"{ICON[j['status']]} {JOB_STATUS[j['status']]} | {md_cell(note)} | {md_cell(j.get('flow'))} |")
                L.append("")
            L += ["</details>", ""]
    return "\n".join(L)


def main():
    data = load()
    warns = validate(data)
    st = stats(data)
    OUT_MD.write_text(build_md(data, st), encoding="utf-8")
    payload = {"meta": data["meta"], "workstreams": data["workstream"], "batches": data["batch"],
               "todos": data["todo"], "stats": st,
               "labels": {"job": JOB_STATUS, "batch": BATCH_STATUS, "todo": TODO_STATUS, "kind": KIND}}
    blob = json.dumps(payload, ensure_ascii=False).replace("</", "<\\/")
    html = TEMPLATE.read_text(encoding="utf-8").replace("/*__LEDGER_DATA__*/null", blob)
    html = html.replace("__LEDGER_TITLE__", html_escape(data["meta"].get("page_title", data["meta"]["title"])), 1)
    OUT_HTML.write_text(html, encoding="utf-8")
    print(f"OK  batches={st['n_batches']} jobs={st['n_jobs']} todos={len(data['todo'])}")
    print("    job status:", st["jobs"])
    for w in warns:
        print("WARN", w)


if __name__ == "__main__":
    main()
