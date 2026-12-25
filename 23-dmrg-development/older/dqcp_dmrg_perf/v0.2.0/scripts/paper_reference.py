"""Offline Table VI reference, doi:10.5281/zenodo.24073249 (CC BY 4.0).

Pack a single size on the archive side. Run check only in the reference role.
No spectrum calculation, no DMRG inputs. Equations B6 and B16 of arXiv:2611.20214.
"""
import csv
import hashlib
import io
import json
import sys
from pathlib import Path

TOL = 1e-8
TABLE = "comparison/singlet_tuned.csv"
TABLE_SHA = "485eee30df0784e1d4dc786e101a028d4a49bfc4e16c518be758455daa1d20e4"
# Original v1.0.0 and the local archive update. All selected files are identical.
CATALOGS = {
    "d90ee7d9dbbd079775b4aeab97ff1a3fb67752a2167d3cb9fd94ad4f12c35d8f",
    "2f3c132d5e5b650b7665a4572f909cd855f61e13cb70d36a867fa88e2793a63e",
}
# SHA-256 of (header + original CSV row including CRLF, spectrum, parity).
PINS = {
    8: ("9ac86e1a8f09b6a7d6e7905ac0785e7d219d953dd0e109c876c85503df2a305f",
        "19b453da329536df2b4958e608afe4d7108b7bdbf1453c641603dcb3f9105d08",
        "91b4e9e9a5f53013c03c159065737168527e7251cfc82ec2f706d40e974be58e"),
    10: ("b16a5968145b9aca99452cf454877c6f8624d4089ef1ee6de1acc492d538209e",
         "4793721915507dd964ec99be6142ccaed627350a4484947fb7afca647ef1746e",
         "a148ecee1340f56437b0463d0944ee8e98f5813ea4f60ea59402b88fa912d4a6"),
    12: ("e2c78ebaddd146088a61bb2aebcc01a137480ef3176557dd4399736eed3e1e1e",
         "c52daba19371753c4cee091c60d7ca85bda252542bdbdb9c3e305e52f03ef4e0",
         "68e944c5922abc2674854cad97695e6d8188a842a363f2714b5ad084c5cfbd9c"),
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def manifest(n, catalog):
    require(catalog in CATALOGS and n in PINS, "unrecognized archive or size")
    run = ("supp_v0116_20261012" if n == 12 else "supp_v027_20261016") + f"/N{n}"
    paths = [TABLE, f"fuzzy_sphere/raw/tcc_production/N{n:02}/Tcc_v0.0.1_20261011/"
             f"results/{run}/spectrum.tsv", f"fuzzy_sphere/raw/replay_v055/physics/N{n}/parity.csv"]
    return dict(N=n, doi="10.5281/zenodo.24073249", version="v1.0.0", run_dir=run,
                catalog_sha256=catalog, table_sha256=TABLE_SHA, source_paths=paths,
                sha256={Path(p).name: h for p, h in zip(paths, PINS[n])})


def write_json(path, obj):
    with path.open("x", encoding="utf8") as f:
        print(json.dumps(obj, allow_nan=False, indent=2), file=f)


def pack(root, n, out):
    catalog = (root / "SHA256SUMS").read_bytes()
    meta = manifest(n, digest(catalog))
    lines = set(catalog.decode().splitlines())
    files = {}
    for path in meta["source_paths"]:
        name = Path(path).name
        data = (root / path).read_bytes()
        h = digest(data)
        require(f"{h}  {path}" in lines, "archive checksum mismatch")
        if path == TABLE:
            require(h == TABLE_SHA, "wrong table version")
            header, *rows = data.splitlines(keepends=True)
            row, = [r for r in rows if r.startswith(f"{n},".encode())]
            data = header + row
        require(digest(data) == meta["sha256"][name], "package checksum mismatch")
        files[name] = data
    out.mkdir(mode=0o700)
    for name, data in files.items():
        with (out / name).open("xb") as f:
            f.write(data)
    write_json(out / "manifest.json", meta)


def check(out):
    meta = json.loads((out / "manifest.json").read_text(encoding="utf8"))
    n = meta["N"]
    require(meta == manifest(n, meta["catalog_sha256"]), "wrong source manifest")

    def read(name, delimiter=","):
        data = (out / name).read_bytes()
        require(digest(data) == meta["sha256"][name], "package checksum mismatch")
        return list(csv.DictReader(io.StringIO(data.decode()), delimiter=delimiter))

    row, = read("singlet_tuned.csv")
    require(int(row["N"]) == n and row["run_dir"] == meta["run_dir"], "wrong run")
    levels = sorted(read("spectrum.tsv", "\t"), key=lambda r: float(r["energy"]))
    phases = [r for r in read("parity.csv") if r["window"] == "block"]

    def label(r, ell, b, c2):
        # X exchanges segments. J is the (0,1) copy of the DMRG (1,0) current.
        return ((int(r["sA"]), int(r["sB"]), int(r["L"]), int(r["X"])) ==
                (0, b, ell, 1 - b) and abs(float(r["C2"]) - c2) < TOL)

    scalar = [r for r in levels if label(r, 0, 0, 0)]
    current = [r for r in levels if label(r, 1, 1, 3)]
    states = [scalar[0], scalar[1], current[0]]
    require(levels[0] == scalar[0], "vacuum is not lowest in retained spectrum")
    L, C2 = [0, 0, 1], [0, 0, 3]  # SO3lver blocks have exact L, no stored L² residual.
    ph = []
    for r, key, ell, c2 in zip(states, ("E0", "E_S", "E_J"), L, C2):
        require(r["energy"] == row[key] and int(r["converged"]) > 0, "wrong state")
        p, = [p for p in phases if p["energy"] == r["energy"] and label(p, ell, int(r["sB"]), c2)]
        ph.append(p)
    vacuum_sign = float(ph[0]["P_raw"])
    for p, ell in zip(ph, L):
        sign = float(p["P_raw"]) * vacuum_sign * (-1)**ell
        require(int(p["P"]) == 1 and abs(sign - 1) < TOL, "wrong physical parity")

    norms = dict(residuals=[float(r["H_res"]) for r in states],
                 C2_residuals=[float(r["C2_res"]) for r in states],
                 PH_residuals=[float(p["residual"]) for p in ph])
    require(all(0 <= x < TOL for a in norms.values() for x in a), "reference residual")
    e0, es, ej = energies = [float(r["energy"]) for r in states]
    delta = float(row["Delta_S"])
    require(es > e0 and ej > e0 and abs(float(row["alpha"]) - 2 / (ej - e0)) < 1e-12
            and abs(delta - 2 * (es - e0) / (ej - e0)) < 1e-12, "inconsistent calibration")
    write_json(out / "result.json", dict(N=n, g=float(row["g"]), order=["E0", "Es", "EJ"],
               energies=energies, L=L, C2=C2, P=[int(p["P"]) for p in ph], **norms,
               L_source="exact_SO3_block", solver="paper", Delta_S=delta, provenance=meta))


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "pack":
        pack(Path(sys.argv[2]), int(sys.argv[3]), Path(sys.argv[4]))
    elif len(sys.argv) == 3 and sys.argv[1] == "check":
        check(Path(sys.argv[2]))
    else:
        raise SystemExit("paper_reference.py pack ROOT N OUTDIR | check OUTDIR")
