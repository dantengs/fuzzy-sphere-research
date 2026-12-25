# make_tv_plans.py -- Table V partition tables for the parallel scheme A (from tableV_spectrum_only_plan_20261026).
import os, shutil, csv
HERE = os.path.dirname(os.path.abspath(__file__))
PKG = r"E:\CodeXFiles\DQCP_vstmixing\tableV_spectrum_only_plan_20261026"
H = "N\tpoint_id\tg_decimal\tg_hex\tsectors"
G = [("0.3", "0x1.3333333333333p-2"), ("0.7", "0x1.6666666666666p-1"), ("0.9", "0x1.ccccccccccccdp-1"),
     ("1", "0x1.0000000000000p+0"), ("1.5", "0x1.8000000000000p+0"), ("3", "0x1.8000000000000p+1"), ("10", "0x1.4000000000000p+3")]
pid = lambda n, d: f"N{n}_g" + d.replace(".", "p")
def write(name, rows):
    open(os.path.join(HERE, name), "w", newline="\n").write("\n".join([H] + rows) + "\n"); print(name, len(rows))
def sectors(d):
    s = ["A0", "B2", "L1p"]
    if d in ("0.3", "3", "10"): s += ["L1m", "L2p", "L2m"]
    if d in ("3", "10"): s += ["L0m"]
    return s
# R1 / R2 straight from the package (verified identical to the generator below)
for src, dst in (("12_PLAN_N6_N10_combined.tsv", "tv_plan_R1_N6_N10.tsv"), ("13_PLAN_N11_combined.tsv", "tv_plan_R2_N11.tsv")):
    shutil.copy(os.path.join(PKG, src), os.path.join(HERE, dst))
    rows = [r for r in csv.reader(open(os.path.join(HERE, dst)), delimiter="\t")][1:]
    for r in rows:
        assert sorted(r[4].split(",")) == sorted(sectors(r[2])), r
        assert float(r[2]) == float.fromhex(r[3])
    print(dst, len(rows), "(package copy, checked)")
# N12: B2 queue with g=1 first; L split into L2 items (outer) and L1 items (outer first, then inner)
b2 = [("1", "0x1.0000000000000p+0")] + [x for x in G if x[0] != "1"]
write("tv_plan_N12_B2.tsv", [f"12\t{pid(12, d)}\t{d}\t{h}\tA0,B2" for d, h in b2])
write("tv_plan_N12_L2.tsv", [f"12\t{pid(12, d)}\t{d}\t{h}\tA0,L2p,L2m" for d, h in G if d in ("0.3", "3", "10")])
l1 = [(d, h, "A0,L1p,L1m" + (",L0m" if d in ("3", "10") else "")) for d, h in G if d in ("3", "10", "0.3")]
l1 = sorted(l1, key=lambda x: -float(x[0]) if x[0] != "0.3" else 0)        # 10, 3, 0.3 (longest first)
l1 += [(d, h, "A0,L1p") for d, h in G if d in ("0.7", "0.9", "1", "1.5")]
write("tv_plan_N12_L1.tsv", [f"12\t{pid(12, d)}\t{d}\t{h}\t{s}" for d, h, s in l1])
# coverage check against package table 15 (N12-L) and 14 (N12-B2)
want = {}
for r in list(csv.reader(open(os.path.join(PKG, "15_PLAN_N12_L.tsv")), delimiter="\t"))[1:] + \
         list(csv.reader(open(os.path.join(PKG, "14_PLAN_N12_B2.tsv")), delimiter="\t"))[1:]:
    want.setdefault(r[2], set()).update(x for x in r[4].split(",") if x != "A0")
got = {}
for f in ("tv_plan_N12_B2.tsv", "tv_plan_N12_L2.tsv", "tv_plan_N12_L1.tsv"):
    for r in list(csv.reader(open(os.path.join(HERE, f)), delimiter="\t"))[1:]:
        s = [x for x in r[4].split(",") if x != "A0"]
        assert not (got.setdefault(r[2], set()) & set(s)), ("duplicate", r)
        got[r[2]].update(s)
assert got == want, (got, want)
print("N12 split covers package tables 14+15 exactly:", sum(len(v) for v in got.values()), "sector solves")
# regression plans
write("tv_regress_N5.tsv", [f"5\tR{pid(5, d)}\t{d}\t{h}\t{','.join(sectors(d))}" for d, h in G])
write("tv_regress_N5_B2.tsv", [f"5\tQ{pid(5, d)}\t{d}\t{h}\tA0,B2" for d, h in b2])
write("tv_regress_N5_L2.tsv", [f"5\tQ{pid(5, d)}\t{d}\t{h}\tA0,L2p,L2m" for d, h in G if d in ("0.3", "3", "10")])
write("tv_regress_N5_L1.tsv", [f"5\tQ{pid(5, d)}\t{d}\t{h}\t{s}" for d, h, s in l1])
