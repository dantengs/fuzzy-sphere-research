import csv, sys, pathlib
base = pathlib.Path(sys.argv[1]); n12 = pathlib.Path(sys.argv[2])
def rows(p):
    xy = list(csv.DictReader(open(p, encoding="utf-8")))
    phi = min((r for r in xy if r["X_C2"].startswith("2") and r["X_P"] == "-1"), key=lambda r: float(r["X_Delta"]))["X_label"]
    out = sorted([r for r in xy if r["insertion"] == "gamma2" and r["rank"] == "1" and r["X_label"] == phi
                  and int(float(r["Z_C2"])) == 3 and int(r["Z_P"]) == 1], key=lambda r: float(r["Z_Delta"]))
    return [(float(r["Z_Delta"]), abs(float(r["me_1"])), float(r["Z_K2"])) for r in out]
src = [(n, base / f"N{n}" / "xy_blocks_raw.csv") for n in range(5, 12)] + [(12, n12 / "xy_blocks_raw.csv")]
print("N   |   J: me        | J' Delta  me    ratio J'/J  K2     | J'' Delta  me   ratio J''/J  K2")
for n, p in src:
    r = rows(p)
    J = r[0]; s = f"N{n:<2} | {J[0]:.6f} {J[1]:.6e}"
    for k in (1, 2):
        if len(r) > k:
            s += f" | {r[k][0]:.5f} {r[k][1]:.5e} {r[k][1]/J[1]:.5e} {r[k][2]:.1e}"
    print(s)
