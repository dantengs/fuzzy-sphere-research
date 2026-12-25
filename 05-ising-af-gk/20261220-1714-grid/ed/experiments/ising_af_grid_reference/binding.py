"""ED-only frozen input binding. No numerical dependencies."""
from hashlib import sha256
import json
from pathlib import Path

CONTRACT = "2ebd27efe9bb72ece2b3c2335e2c5699fe579adf1942aa0cff6d8c0813bcd9e0"
ROOT = Path(__file__).resolve().parent
FILES = {"GRID_CONTRACT.md", "README.md", "binding.py", "reference.py",
         "sealed.py", "sector_contract.py", "test_sealed.py",
         "test_sector_contract.py", "test_binding.py"}


def canonical(split, n, point):
    for value, allowed in ((split, (0, 1)), (n, (2, 3)), (point, range(9))):
        if type(value) is not int or value not in allowed:
            raise ValueError("cell index")
    row, col = divmod(point, 3)
    return dict(version="ising-grid-r1", split=split, n=n, point=point,
                h_milli=(2844, 3160, 3476)[row], V0_milli=9500,
                V1_milli=(1800, 2000, 2200)[col])


def checked(cell):
    if type(cell) is not dict:
        raise ValueError("cell")
    expected = canonical(cell.get("split"), cell.get("n"), cell.get("point"))
    if cell != expected or any(type(cell[k]) is not type(v) for k, v in expected.items()):
        raise ValueError("cell mismatch")
    return expected


def unique(items):
    if len(items) != len(dict(items)):
        raise ValueError("duplicate field")
    return dict(items)


def verify_source(pin):
    data = (ROOT / "SHA256SUMS").read_bytes()
    if sha256(data).hexdigest() != pin:
        raise ValueError("source pin")
    entries = unique([(name, digest) for digest, name in
                      (line.split() for line in data.decode("ascii").splitlines())])
    if set(entries) != FILES or entries["GRID_CONTRACT.md"] != CONTRACT:
        raise ValueError("source inventory")
    for name, digest in entries.items():
        path = ROOT / name
        if path.is_symlink() or sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("source mismatch")


def bind(path, pin, directory):
    path = Path(path)
    if not path.is_absolute() or path.is_symlink():
        raise ValueError("manifest path")
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != pin:
        raise ValueError("manifest digest")
    obj = json.loads(raw.decode("utf-8"), object_pairs_hook=unique)
    if type(obj) is not dict or set(obj) != {
            "role", "cell", "contract_sha256", "source_sha256", "attempt_dir"}:
        raise ValueError("manifest fields")
    if (obj["role"] != "ed" or obj["contract_sha256"] != CONTRACT
            or not directory.is_absolute() or str(directory.resolve(strict=True)) != obj["attempt_dir"]
            or str(directory) != obj["attempt_dir"]):
        raise ValueError("role binding")
    cell = checked(obj["cell"])
    verify_source(obj["source_sha256"])
    return cell
