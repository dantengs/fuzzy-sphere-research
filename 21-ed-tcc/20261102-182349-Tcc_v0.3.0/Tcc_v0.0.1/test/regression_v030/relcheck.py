import csv, sys, os, collections
here = os.path.dirname(os.path.abspath(__file__))
N, rel, A, B = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
pa = os.path.join(here, A, "N" + N, rel); pb = os.path.join(here, B, "N" + N, rel.replace("fullq/N%s/" % N, "fullq/") if B == "new" else rel)
ra = list(csv.DictReader(open(pa))); rb = list(csv.DictReader(open(pb)))
worst = collections.defaultdict(lambda: (0, None))
for i, (x, y) in enumerate(zip(ra, rb)):
    for k in x:
        try: u, v = float(x[k]), float(y[k])
        except: continue
        if abs(u) > 1e-6:
            r = abs(abs(u) - abs(v)) / abs(u)
            if r > worst[k][0]: worst[k] = (r, (i + 2, u, v))
for k, (r, w) in sorted(worst.items(), key=lambda t: -t[1][0])[:8]:
    print("%-22s rel=%.2e  %s" % (k, r, w))
