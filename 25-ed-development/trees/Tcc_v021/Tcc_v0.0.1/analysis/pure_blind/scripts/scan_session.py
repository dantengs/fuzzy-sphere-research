"""Post-run trace (plan section 5): scan this session's own transcript for file accesses and paper-related content.

python -X utf8 -B scripts/scan_session.py <transcript.jsonl> <out.json>
Counts, per tool call, the paths it named, and counts keyword hits in tool RESULTS (what the session actually saw).
Writes the hits' short contexts so they can be audited.  Written after the outputs were frozen (not part of FREEZE).
"""
import json, re, sys
from collections import Counter

KW = re.compile(r"(论文|原文|arXiv|arxiv|paper|Paper|PAPER|published|解盲|unblind|Zhou|zhou|Table [IVX]+|文献)")
PATH = re.compile(r"(?:[A-Za-z]:[\\/]|/[a-z]/|/nfs/)[^\s\"'<>|;,)]*")


def texts(c):
    if isinstance(c, str):
        yield c
    elif isinstance(c, list):
        for x in c:
            yield from texts(x)
    elif isinstance(c, dict):
        for k in ("text", "content", "stdout", "stderr", "output"):
            if k in c:
                yield from texts(c[k])


def main(src, out):
    calls, hits, paths = Counter(), [], Counter()
    for line in open(src, encoding="utf-8"):
        try:
            m = json.loads(line)
        except Exception:
            continue
        msg = m.get("message") or {}
        cont = msg.get("content")
        if not isinstance(cont, list):
            continue
        for b in cont:
            if not isinstance(b, dict):
                continue
            if b.get("type") == "tool_use":
                calls[b.get("name")] += 1
                s = json.dumps(b.get("input", {}), ensure_ascii=False)
                for p in PATH.findall(s):
                    paths[p.rstrip("\\/.")[:160]] += 1
            elif b.get("type") == "tool_result":
                for t in texts(b.get("content")):
                    for mm in KW.finditer(t):
                        a, z = max(0, mm.start() - 60), min(len(t), mm.end() + 60)
                        hits.append(dict(keyword=mm.group(0), context=t[a:z].replace("\n", " ")))
    kw = Counter(h["keyword"] for h in hits)
    ctx = Counter(h["context"] for h in hits)
    json.dump(dict(tool_calls=dict(calls), keyword_hits_in_tool_results=dict(kw),
                   distinct_hit_contexts=[dict(n=n, context=c) for c, n in ctx.most_common()],
                   paths_named_in_tool_calls=dict(paths.most_common())), open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print("tool calls", sum(calls.values()), "keyword hits", dict(kw), "distinct contexts", len(ctx), "paths", len(paths))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
