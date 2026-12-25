import sys, os, numpy as np, json
a, b = sys.argv[1], sys.argv[2]
rows = []; worst = 0.0
for f in sorted(os.listdir(os.path.join(a, "vec"))):
    x = np.fromfile(os.path.join(a, "vec", f)); y = np.fromfile(os.path.join(b, "vec", f))
    rel = float(np.linalg.norm(x - y) / max(np.linalg.norm(x), 1e-300)); mx = float(np.max(np.abs(x - y)))
    worst = max(worst, rel); rows.append((f, len(x), rel, mx))
for r in rows: print("%-22s D=%-10d rel=%.3e maxabs=%.3e" % r)
print("WORST_REL", worst, "PASS" if worst < 1e-10 else "FAIL")
