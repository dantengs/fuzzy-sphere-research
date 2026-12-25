"""Compare two kimi/ds pipeline summary.toml files.

Usage: python compare_summaries.py A.toml B.toml [--all]

Volatile bookkeeping (timestamps, wall times, thread counts, timing tables) is
skipped unless --all is passed. Numbers are reported with absolute and
relative differences so physical agreement can be judged directly.
"""
import math
import sys
import tomllib

VOLATILE = ("created", "timings", "seconds", "julia_threads", "blas_threads",
            "thread_scope", "timing_scope", "reduction_seconds", "offline")


def load(path):
    with open(path, "rb") as handle:
        return tomllib.load(handle)


def flatten(node, prefix=""):
    out = {}
    for key, value in node.items():
        name = f"{prefix}{key}"
        if isinstance(value, dict):
            out.update(flatten(value, f"{name}."))
        elif isinstance(value, list) and value and isinstance(value[0], dict):
            continue  # e.g. RBM.holdouts: structured, compared separately
        else:
            out[name] = value
    return out


def numeric(value):
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, list) and value and all(
            isinstance(v, (int, float)) and not isinstance(v, bool) for v in value):
        return [float(v) for v in value]
    return None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    show_all = "--all" in sys.argv
    a, b = load(args[0]), load(args[1])
    fa, fb = flatten(a), flatten(b)
    keys = [k for k in sorted(set(fa) | set(fb))]
    print(f"A = {args[0]}\nB = {args[1]}\n")
    print(f"{'key':<48}{'A':>26}{'B':>26}   delta")
    print("-" * 118)
    worst = (0.0, None)
    misses = 0
    for key in keys:
        if not show_all and any(token in key for token in VOLATILE):
            continue
        va, vb = fa.get(key, "<missing>"), fb.get(key, "<missing>")
        na, nb = numeric(va), numeric(vb)
        trail = ""
        if na is not None and nb is not None:
            if isinstance(na, list) and isinstance(nb, list) and len(na) == len(nb):
                diffs = [abs(x - y) for x, y in zip(na, nb)]
                scale = max([abs(x) for x in na] + [1e-300])
                delta = max(diffs) if diffs else 0.0
                rel = delta / scale
                trail = f"   max|d|={delta:.3e} rel={rel:.2e}"
            elif isinstance(na, list) or isinstance(nb, list):
                trail = "   shape mismatch"
                misses += 1
            else:
                delta = abs(na - nb)
                scale = max(abs(na), abs(nb), 1e-300)
                rel = delta / scale
                trail = f"   |d|={delta:.3e} rel={rel:.2e}"
                if rel > worst[0]:
                    worst = (rel, key)
                if rel > 1e-10:
                    misses += 1
            fa_str, fb_str = _fmt(va), _fmt(vb)
        else:
            fa_str, fb_str = _fmt(va), _fmt(vb)
            if va != vb:
                trail = "   DIFFERS"
                misses += 1
        print(f"{key:<48}{fa_str:>26}{fb_str:>26}{trail}")
    print("-" * 118)
    print(f"worst relative difference: {worst[0]:.3e} ({worst[1]})")
    print(f"entries differing beyond 1e-10 (or non-numeric mismatch): {misses}")


def _fmt(value):
    if isinstance(value, float):
        return f"{value:.12g}"
    if isinstance(value, (list, tuple)):
        parts = []
        for item in value:
            parts.append(f"{item:.6g}" if isinstance(item, float) else str(item))
        return "[" + ", ".join(parts) + "]"
    return str(value)[:26]


if __name__ == "__main__":
    main()
