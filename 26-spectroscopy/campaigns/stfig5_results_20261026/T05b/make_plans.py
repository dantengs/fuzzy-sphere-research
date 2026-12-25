# make_plans.py -- partition tables for T05b (V2 N5-10 full grid + g*, V3 N11 local + g*, V4 N12 g* B/L).
import os
HERE = os.path.dirname(os.path.abspath(__file__))
GRID = ["0.3", "0.4", "0.5", "0.6", "0.7", "0.8", "0.9", "1", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7", "1.8",
        "1.9", "2", "3", "10"]
GSTAR = {5: "0x1.ba8441c32f2ecp-1", 6: "0x1.b90e111c5d377p-1", 7: "0x1.be401f906e065p-1", 8: "0x1.c7dea69f0ec26p-1",
         9: "0x1.d474751ce28eep-1", 10: "0x1.e32ca57a786c2p-1", 11: "0x1.f360c689d7914p-1", 12: "0x1.025d71b8f2ca7p+0"}
FULL, STJ = "A,BC,L1m,L2p,L2m", "A,B"
H = "N\tpoint_id\tg_decimal\tg_hex\tsectors"
hexof = lambda d: float(d).hex()
pid = lambda n, d: f"N{n}_g" + d.replace(".", "p")

def write(name, rows):
    open(os.path.join(HERE, name), "w", newline="\n").write("\n".join([H] + rows) + "\n")
    print(name, len(rows), "rows")

v2 = []
for n in range(5, 11):
    for d in GRID:
        v2.append(f"{n}\t{pid(n, d)}\t{d}\t{hexof(d)}\t{STJ if d in ('0.3', '0.4', '3', '10') else FULL}")
    gs = GSTAR[n]; v2.append(f"{n}\tN{n}_gstar\t{float.fromhex(gs)!r}\t{gs}\t{FULL}")
write("t05b_plan_V2_N5_10.tsv", v2)
v3 = [f"11\t{pid(11, d)}\t{d}\t{hexof(d)}\t{FULL}" for d in ("0.8", "0.9", "1")]
v3.append(f"11\tN11_gstar\t{float.fromhex(GSTAR[11])!r}\t{GSTAR[11]}\t{FULL}")
write("t05b_plan_V3_N11.tsv", v3)
gs = GSTAR[12]
write("t05b_plan_V4_N12_B.tsv", [f"12\tN12_gstar\t{float.fromhex(gs)!r}\t{gs}\tA,BC"])
write("t05b_plan_V4_N12_L.tsv", [f"12\tN12_gstar\t{float.fromhex(gs)!r}\t{gs}\tA0,L1m,L2p,L2m"])
# regression plans (login node): N5 g* with neighbours; N7 g=0.9 in a fresh basis (basis-mismatch test)
write("t05b_regress_N5.tsv", [f"5\tR_N5_g0p8\t0.8\t{hexof('0.8')}\t{FULL}", f"5\tR_N5_gstar\t{float.fromhex(GSTAR[5])!r}\t{GSTAR[5]}\t{FULL}",
                             f"5\tR_N5_g0p9\t0.9\t{hexof('0.9')}\t{FULL}"])
write("t05b_regress_N7.tsv", [f"7\tR_N7_g0p9\t0.9\t{hexof('0.9')}\t{FULL}"])
