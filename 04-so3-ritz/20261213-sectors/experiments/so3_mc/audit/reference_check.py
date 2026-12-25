"""Blind recheck at cd5e4b8. Run from the repository root with python -I -B.
The solve process sees only the pinned sources and plan. Lock its output before
extracting any archive. No numerical output, including exceptions, is printed.
"""
import csv
from hashlib import sha256
from itertools import combinations
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile

SCRIPT = Path(__file__).resolve()
ROOT = SCRIPT.parents[3]
BASE = "2205b790923c5dba01f59dcdf6e4ba6c1463b952"
FREEZE = "85c22d3dfedb9feac71929ca22d53ca0ed9eef5f"
REFERENCE = "bc7a453c2fa8d16eeed3c383e163966ca7adf7c4"
REPORT = "cd5e4b86f66c4237dd7ec211f984aff3bdf8811f"
EXP = "experiments/so3_mc/"
LIB = "reference/dqcp_v2/"
SOURCES = {LIB+k+".py": BASE for k in
           ("__init__", "ed", "model", "operators", "propagator", "native/__init__")}
SOURCES.update({EXP+"plan.json": FREEZE, EXP+"reference.py": REFERENCE})
TABLES = ("gaps", "calibration", "amplitudes", "slopes")
FILES = ("complete.json", "estimates.json", "reference.json",
         "repetitions/repeat.json", "importance/walk.json") + tuple(
             "tables/"+t+".csv" for t in TABLES)
LABELS = {"vac": (0, 0, 1), "J": (1, 3, 1), "phi": (0, 2, -1), "T": (2, 0, 1)}


def require(ok):
    if not ok:
        raise ValueError("check failed")


def digest(data):
    return sha256(data).hexdigest()


def load(file):
    return json.loads(Path(file).read_bytes())


def save(file, obj):
    with Path(file).open("x", encoding="utf8", newline="\n") as f:
        json.dump(obj, f, sort_keys=True, allow_nan=False, indent=2)
        f.write("\n")


def hamiltonian(n, g, np):
    """Fixed-number Fock space, independent of the reference spin-block builder.
    Apply four fermion operators to occupied tuples in their physical order.
    """
    states = [a for a in combinations(range(4*n), 2*n)
              if sum(j//4 for j in a) == n*(n-1)
              and sum(j % 2 for j in a) == sum((j//2) % 2 for j in a) == n]
    bits = tuple(sum(1 << j for j in a) for a in states)
    index = {b: i for i, b in enumerate(bits)}
    h = np.zeros((len(bits), len(bits)))
    singlet = ((0, 3), (1, 2))
    for col, a in enumerate(states):
        for i, j in combinations(a, 2):
            if i % 4 == j % 4:
                continue
            u, v = sorted((i, j), key=lambda x: x % 4)
            pair = (u % 4, v % 4)
            mid = bits[col] ^ (1 << u) ^ (1 << v)
            t = u//4 + v//4
            for out in (singlet if pair in singlet else (pair,)):
                scale = 2*(pair == out) - g*(pair in singlet)
                for p in range(max(0, t-n+1), min(n, t+1)):
                    x, y = 4*p+out[0], 4*(t-p)+out[1]
                    if mid & ((1 << x) | (1 << y)):
                        continue
                    b, sign = bits[col], 1
                    for k in (u, v, y, x):
                        sign *= (-1)**((b & ((1 << k)-1)).bit_count())
                        b ^= 1 << k
                    prod = math.prod(math.comb(n-1, k//4) for k in (u, v, x, y))
                    h[index[b], col] += sign*scale*math.sqrt(prod)/math.comb(2*n-2, t)
    return bits, h


def joint(n, g, ref, ed, np):
    """Use one joint diagonalization, not the reference's null-space selection.
    Symmetry operators and their convention are shared with the baseline.
    """
    basis, h = hamiltonian(n, g, np)
    l2 = ed.angular_momentum_squared(basis, n).toarray()
    c2 = ed.so5_casimir(basis, n).toarray()
    ph = ed.particle_hole_parity(basis, basis, n).toarray()
    ops = (h, l2, c2, ph)
    for op in ops:
        require(np.max(abs(op-op.T)) < 1.e-10)
        require(np.max(abs(op.imag)) < 1.e-10)
    _, v = np.linalg.eigh(h+math.sqrt(2)*l2.real+math.sqrt(3)*c2.real+math.sqrt(5)*ph)
    values = []
    for op in ops:
        applied = op.real@v
        val = np.sum(v*applied, axis=0)
        require(np.max(abs(applied-v*val)) < 1.e-8)
        values.append(val)
    energy, angular, internal, parity = values
    ground = np.argmin(energy)
    p0 = round(parity[ground])
    require(abs(p0) == 1 and abs(angular[ground])+abs(internal[ground]) < 1.e-8)
    for key, (ell, c, p) in LABELS.items():
        mask = ((abs(angular-ell*(ell+1)) < 1.e-8) & (abs(internal-c) < 1.e-8)
                & (abs(parity-p*p0*(-1)**ell) < 1.e-8))
        levels = np.sort(energy[mask])
        block = ref["blocks"][key]
        require(len(levels) == block["block"])
        require(np.max(abs(levels-block["levels"])) < 1.e-9)
        require(abs(levels[0]-block["lowest"]) < 1.e-9)
        name, pos = ("S", 1) if key == "vac" else (key, 0)
        require(abs(levels[pos]-energy[ground]-ref["gaps"][name]) < 1.e-9)


def solve():
    # Refuse any attempted read of the working project outside this clean tree.
    here = Path.cwd().resolve()
    def guard(event, args):
        if event == "open" and isinstance(args[0], (str, bytes)):
            path = Path(os.fsdecode(args[0])).resolve()
            require(not path.is_relative_to(ROOT) or path.is_relative_to(here))
        if event in ("subprocess.Popen", "os.system", "socket.connect"):
            raise PermissionError
    require({p.relative_to(here).as_posix() for p in here.rglob("*") if p.is_file()}
            == set(SOURCES))
    sys.addaudithook(guard)
    sys.path.insert(0, str(here/EXP))
    import reference
    import numpy as np
    require(Path(reference.__file__).resolve() == here/EXP/"reference.py")
    plan = load(EXP+"plan.json")
    require(plan["n"] == [3, 4] and plan["g"] == 1 and reference.LABELS == LABELS)
    result = {}
    for n in plan["n"]:
        ref, basis, states = reference.exact(n, plan)
        joint(n, plan["g"], ref, reference.ed, np)
        f = plan["fields"]
        ref["finite"] = {str(dt): reference.finite(n, plan["g"], dt, f["theta"], basis, states)
                         for dt in f["steps"]}
        result[str(n)] = ref
    save("fresh.json", result)

def comparison_tables(plan, main, fresh, repeats, walks):
    """Rebuild every table column from the independently locked reference."""
    rows = {k: [] for k in TABLES}
    for n in plan["n"]:
        ref = fresh[str(n)]
        def target(name, d):
            vac = ref["blocks"]["vac"]
            e0 = vac["ritz"][d-1][0]
            if name == "E0":
                return e0, vac["lowest"]
            key, i = ("vac", 1) if name == "S" else (name, 0)
            return ref["blocks"][key]["ritz"][d-1][i]-e0, ref["gaps"][name]

        vmc = main[f"vmc_n{n}_0"]
        depth = plan["vmc"]["depth"]
        require([r["depth"] for r in vmc] == list(range(1, depth+1)))
        for row in vmc:
            d = row["depth"]
            for name, est in row["estimates"].items():
                basis, full = target(name, d)
                diag = row["diagnostics"]["vac" if name in ("E0", "S") else name]
                rows["gaps"].append(dict(n=n, depth=d, name=name, rank=diag["ranks"][0],
                    **est, residual=diag["residual"][int(name == "S")],
                    same_basis=basis, ed=full, sampling_error=est["value"]-basis,
                    truncation=basis-full, total_error=est["value"]-full))
        for method, batch in (("uniform", repeats[str(n)]["results"]),
                              ("walk", [r["estimates"] for r in walks[str(n)]["trials"]])):
            require(all(set(r) == {"E0", "S", "T", "phi", "J"} for r in batch))
            for name in batch[0]:
                basis, full = target(name, depth)
                x = [r[name]["value"] for r in batch]
                se = [r[name]["se"] for r in batch]
                avg = statistics.fmean(x)
                rows["calibration"].append(dict(n=n, method=method, name=name, runs=len(x),
                    mean=avg, sd=statistics.stdev(x), mean_se=statistics.fmean(se),
                    mean_minus_basis=avg-basis, mean_minus_ed=avg-full,
                    fraction_in_one_se=sum(abs(y-basis)<=s for y, s in zip(x,se))/len(x)))
        for dt in plan["fields"]["steps"]:
            finite = ref["finite"][str(dt)]
            slopes = main[f"fields_n{n}_{round(10000*dt)}"]["slopes"]
            times = [0.]+plan["fields"]["theta"]
            require(len(slopes)+1 == len(times))
            for i, row in enumerate(slopes):
                left, right = times[i:i+2]
                require((row["left"], row["right"]) == (left, right))
                require(set(row["points"]) == {"vac", "J", "phi"})
                require(set(row["gaps"]) == {"J", "phi"})
                for key, point in row["points"].items():
                    a, step = point["amplitude"], finite[key][i+1]
                    rows["amplitudes"].append(dict(n=n, dt=dt, theta=right, name=key, **a,
                        step_reference=step, z=(a["value"]-step)/a["se"],
                        sign=point["sign"]["value"], sign_se=point["sign"]["se"],
                        ess=point["effective_groups"], max_share=point["max_share"],
                        flags="|".join(point["flags"])))
                for key, gap in row["gaps"].items():
                    def slope(path):
                        y = [math.log(path[key][k])-math.log(path["vac"][k]) for k in (i, i+1)]
                        return (y[0]-y[1])/(right-left)
                    step, cont, ed = slope(finite), slope(ref["paths"]), ref["gaps"][key]
                    value, se = gap.get("value"), gap.get("se")
                    rows["slopes"].append(dict(n=n, dt=dt, left=left, right=right, name=key,
                        value=value, se=se, flags="|".join(gap.get("flags", [])),
                        step_reference=step, z=None if value is None else (value-step)/se,
                        continuous=cont, ed_gap=ed, step_minus_continuous=step-cont,
                        projection=cont-ed))
    return rows


def check_values(expected, actual, table=None, column=None):
    if isinstance(expected, dict):
        require(set(expected) == set(actual))
        return sum(check_values(x, actual[k], table, k) for k, x in expected.items())
    if isinstance(expected, list):
        require(len(expected) == len(actual))
        return sum(check_values(x, y, table, column) for x, y in zip(expected, actual))
    if isinstance(expected, float):
        y = float(actual) if table else actual
        # Only independent statistics and log differences can round differently.
        recomputed = (table == "calibration" or (table == "slopes" and column in {
            "step_reference", "z", "continuous", "step_minus_continuous", "projection"}))
        require(math.isfinite(y))
        if recomputed:
            require(math.isclose(expected, y, rel_tol=1.e-10, abs_tol=1.e-10))
        else:
            require(expected == y)
    elif table:
        require(actual == ("" if expected is None else str(expected)))
    else:
        require(type(expected) is type(actual) and expected == actual)
    return 1


def verify():
    clean = Path.cwd().parent/"clean"
    lock = load("../locked.json")
    require(digest((clean/"fresh.json").read_bytes()) == lock["hash"])
    for k, h in lock["sources"].items():
        require(digest((clean/k).read_bytes()) == h)
    plan = load(clean/EXP/"plan.json")
    fresh = load(clean/"fresh.json")
    archived = load("reference.json")
    estimates = Path("estimates.json").read_bytes().replace(b"\r\n", b"\n")
    require(archived.pop("estimates_sha256") == digest(estimates))
    code = (clean/EXP/"reference.py").read_bytes().replace(b"\r\n", b"\n")
    require(archived.pop("reference_code_sha256") in (digest(code), digest(code.replace(b"\n", b"\r\n"))))
    # Require all numerical fields, including weights within degenerate levels,
    # to have exactly the same canonical JSON representation on this machine.
    canonical = json.dumps(archived, sort_keys=True, allow_nan=False, indent=2)+"\n"
    require(digest(canonical.encode()) == lock["hash"])
    checked = dict(hashes=3, joint_sectors=len(LABELS)*len(plan["n"]),
                   reference=check_values(fresh, archived))
    repeat, walk = load("repetitions/repeat.json"), load("importance/walk.json")
    require(load("complete.json")["plan"] == plan == repeat["plan"] == walk["plan"])
    expected = comparison_tables(plan, json.loads(estimates), fresh, repeat, walk)
    for name, rows in expected.items():
        with open("tables/"+name+".csv", newline="", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f)
            require(len(reader.fieldnames) == len(set(reader.fieldnames)))
            checked[name] = check_values(rows, list(reader), table=name)
    save("checks.json", checked)


def extract(where, commits, prefix=""):
    hashes = {}
    for name, commit in commits.items():
        raw = subprocess.check_output(["git", "--no-replace-objects", "cat-file", "blob",
                                       commit+":"+prefix+name], cwd=ROOT, stderr=subprocess.DEVNULL)
        dest = where/name
        dest.parent.mkdir(parents=True, exist_ok=True)
        with dest.open("xb") as f:
            f.write(raw)
        hashes[name] = digest(raw)
    return hashes


def audit():
    require(Path.cwd().resolve() == ROOT)
    scratch = (ROOT/"scratch").resolve()
    require(scratch.parent == ROOT and scratch.name == "scratch")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
    def run(mode, folder):
        env["NUMBA_CACHE_DIR"] = str(folder/"jit")
        subprocess.run([sys.executable, "-I", "-B", str(SCRIPT), mode], cwd=folder, env=env,
                       stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, check=True)
    with tempfile.TemporaryDirectory(dir=scratch, prefix="reference_check_") as tmp:
        work = Path(tmp).resolve()
        require(work.parent == scratch)
        clean, compare = work/"clean", work/"compare"
        source = extract(clean, SOURCES)
        run("solve", clean)
        locked = digest((clean/"fresh.json").read_bytes())
        save(work/"locked.json", {"hash": locked, "sources": source})
        archives = extract(compare, dict.fromkeys(FILES, REPORT), EXP+"round1/")
        run("verify", compare)
        require(digest((clean/"fresh.json").read_bytes()) == locked)
        checks = load(compare/"checks.json")
        return dict(status="PASS", audit_sha256=digest(SCRIPT.read_bytes().replace(b"\r\n", b"\n")),
                    commits=[BASE, FREEZE, REFERENCE, REPORT], sources=source,
                    locked_sha256=locked, archive_hashes=archives, checks=checks)


def main():
    output = os.dup(1)
    with open(os.devnull, "w") as null:
        os.dup2(null.fileno(), 1)
        os.dup2(null.fileno(), 2)
    try:
        if len(sys.argv) == 2 and sys.argv[1] in ("solve", "verify"):
            {"solve": solve, "verify": verify}[sys.argv[1]]()
            return 0
        require(len(sys.argv) == 1)
        result = audit()
        require(result["status"] == "PASS")
        path = SCRIPT.with_name("reference_receipt.json")
        if path.exists():
            require(load(path) == result)
        else:
            save(path, result)
        os.write(output, ("PASS "+result["locked_sha256"]+"\n").encode())
        return 0
    except BaseException:
        os.write(output, b"FAIL\n")
        return 1


if __name__ == "__main__":
    sys.exit(main())
