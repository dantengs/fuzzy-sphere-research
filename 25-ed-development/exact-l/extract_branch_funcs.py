import subprocess, re

repo = r"X:\research\fuzzy-sphere-physics-core-kimi"
branch = "codex/fuzzy-sphere-physics-core"

res = subprocess.run(["git", "-C", repo, "ls-tree", "-r", "--name-only", branch], capture_output=True, encoding="utf-8", errors="replace")
files = [f for f in res.stdout.splitlines() if f.endswith(".jl") and (f.startswith("packages/") or f.startswith("models/") or f.startswith("experiments/"))]

total_funcs = 0
for f in files:
    content = subprocess.run(["git", "-C", repo, "show", f"{branch}:{f}"], capture_output=True, encoding="utf-8", errors="replace").stdout
    funcs = re.findall(r"^\s*(?:function\s+([a-zA-Z0-9_!.]+)\s*\((.*?)\)|([a-zA-Z0-9_!.]+)\s*\((.*?)\)\s*=\s*)", content, re.MULTILINE)
    fn_names = [fn[0] if fn[0] else fn[2] for fn in funcs]
    total_funcs += len(fn_names)
    print(f"{f} ({len(fn_names)} funcs): {', '.join(fn_names[:8])}{'...' if len(fn_names) > 8 else ''}")

print(f"\nTotal functions in core/models/experiments on {branch}: {total_funcs}")
