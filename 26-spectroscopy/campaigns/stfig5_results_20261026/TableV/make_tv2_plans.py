# make_tv2_plans.py -- partition tables for the Table V follow-up (2026-10-27): g* anchors of phi/dT/dJ and the N5 column.
import os
HERE = os.path.dirname(os.path.abspath(__file__))
H = "N\tpoint_id\tg_decimal\tg_hex\tsectors"
GSTAR = {5: "0x1.ba8441c32f2ecp-1", 6: "0x1.b90e111c5d377p-1", 7: "0x1.be401f906e065p-1", 8: "0x1.c7dea69f0ec26p-1",
         9: "0x1.d474751ce28eep-1", 10: "0x1.e32ca57a786c2p-1", 11: "0x1.f360c689d7914p-1", 12: "0x1.025d71b8f2ca7p+0"}
G = [("0.3", "0x1.3333333333333p-2"), ("0.7", "0x1.6666666666666p-1"), ("0.9", "0x1.ccccccccccccdp-1"),
     ("1", "0x1.0000000000000p+0"), ("1.5", "0x1.8000000000000p+0"), ("3", "0x1.8000000000000p+1"), ("10", "0x1.4000000000000p+3")]
def write(name, rows):
    open(os.path.join(HERE, name), "w", newline="\n").write("\n".join([H] + rows) + "\n"); print(name, len(rows))
gs = lambda n: (repr(float.fromhex(GSTAR[n])), GSTAR[n])
# g* anchors: phi (L0m), dT (L1p), dJ (B2) at each N's g*; N12 split by memory (B2 needs a whole epyc9755 node)
write("tv2_plan_gstar_N5_N11.tsv", [f"{n}\tN{n}_gstar\t{gs(n)[0]}\t{gs(n)[1]}\tA0,L0m,L1p,B2" for n in range(5, 12)])
write("tv2_plan_gstar_N12_L.tsv", [f"12\tN12_gstar\t{gs(12)[0]}\t{gs(12)[1]}\tA0,L0m,L1p"])
write("tv2_plan_gstar_N12_B2.tsv", [f"12\tN12_gstar\t{gs(12)[0]}\t{gs(12)[1]}\tA0,B2"])
# optional N5 column of Table V (same 25 sectors per N as the main plan)
def sectors(d):
    s = ["A0", "B2", "L1p"]
    if d in ("0.3", "3", "10"): s += ["L1m", "L2p", "L2m"]
    if d in ("3", "10"): s += ["L0m"]
    return ",".join(s)
write("tv2_plan_N5.tsv", [f"5\tN5_g{d.replace('.', 'p')}\t{d}\t{h}\t{sectors(d)}" for d, h in G])
