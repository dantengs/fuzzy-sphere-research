"""Public N=10 finite-size matching. Read no reference energies or initial states."""
import hashlib
import json
import os
from pathlib import Path
import sys

from fsdmrg.run import atomic_json

MANIFEST = Path("inputs.sha256")
ENDPOINTS = {"lo": .9431, "hi": .9441}
ROLES = ("pair", "current", "stress")
PILOT = "pilot"


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, data):
    json.dumps(data, allow_nan=False)
    require(not path.exists(), f"refuse overwrite {path}")
    atomic_json(str(path), data)


def config(point):
    small = point == PILOT
    n = 6 if small else 10
    cfg = read(f"blind_N{n}.json")  # numerical schedule only
    require(cfg["N"] == n and cfg["penalties"]["C2"] == 8., "wrong schedule")
    if point in ENDPOINTS:
        cfg["g"] = ENDPOINTS[point]
    elif point in ("confirm", "wider"):
        proposal = read("proposal.json")
        require(proposal["source"] == digest(MANIFEST) and
                all(digest(p) == h for p,h in proposal["files"].items()), "proposal changed")
        g = proposal["root"]
        require(ENDPOINTS["lo"] < g < ENDPOINTS["hi"], "unbracketed candidate")
        cfg.update(g=g, seed=cfg["seed"] + 10000)
    else:
        require(small, "unknown coupling point")
    return cfg


def gate(point):
    cfg = config(point)
    root = Path(point)
    require(read(root/"schedule.json") == cfg, "incorrect schedule")
    if point != PILOT:
        for role in ROLES:
            test = read(Path(PILOT)/f"{role}.json")
            require(test["source"] == digest(MANIFEST) and test["role"] == role and
                    test["point"] == PILOT and test["N"] == 6 and test["passed"],
                    "incomplete end-to-end pilot")
    return cfg


def pair_spec(point, cfg):
    n = cfg["N"]
    return dict(N=n, g=cfg["g"], seed=cfg["seed"], threads=4 if n == 6 else 16,
                init=128 if n == 6 else 640, extra=256 if n == 6 else 2100,
                cap=256 if n == 6 else (4000 if point == "wider" else 3000),
                sweeps=8 if n == 6 else 6, space=32, threshold=1e-9, penalty=8.,
                strategy="expand", krylov=True, filled=False, point=point,
                source=digest(MANIFEST))


if __name__ == "__main__":
    point = sys.argv[1]
    if len(sys.argv) == 2:
        schedule = config(point)
        root = Path(point)
        root.mkdir()
        write(root/"schedule.json", schedule)
        print("CASE", point, schedule)
    else:
        role = sys.argv[2]
        cfg = gate(point)
        require(role in ROLES and (point != "wider" or role == "pair"), "unexpected target")
        cores = pair_spec(point, cfg)["threads"] if role == "pair" else cfg["threads"]
        require(int(os.environ["SLURM_CPUS_PER_TASK"]) == cores, "CPU allocation mismatch")
        print("RUN", point, role, cfg, digest(MANIFEST), flush=True)
