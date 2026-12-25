"""Compare open pair/current diagnostic directories. Pass the serial baseline first."""
import json
from pathlib import Path
import re
import sys

from fsdmrg.summarize import current_dimension
from perf_run import check, read


def load(root, role):
    if root.name.startswith("mpi-"):
        identity = read(root/"final/generation_00000001/manifest.json")["identity"]
        if identity["test"] != "open-mpi-4":
            raise ValueError(root)
        report = read(root/"replay.json")
        log = (root/"scan-0.log").read_text(errors="replace")
        seconds = report["wall"]
        if not report["aux_error"] <= 1e-8:
            raise ValueError(root)
    elif root.name.startswith("open-"):
        identity = read(root/"result.json")
        if identity["freeze_id"] != "open-performance":
            raise ValueError(root)
        report = identity
        log = (root/"full.log").read_text(errors="replace")
        seconds = [r["dmrg_s"] for r in report["records"]]
    else:
        raise ValueError("expected an open benchmark")
    cfg = identity["config"]
    if cfg["N"] not in (4, 5, 6, 7) or identity["target"] != role:
        raise ValueError(root)
    result = check(report["records"], role)
    counts = list(map(int, re.findall(r"Ndav\s*=\s*(-?\d+)", log)))
    expected = (2*cfg["N"]-1) * (len(cfg["dims"])*cfg["sweeps"]+2)
    if len(counts) != expected or not 0 < min(counts) <= max(counts) < 4000:
        raise ValueError(root)
    result.update(path=str(root), scan_s=seconds, max_ndav=max(counts),
                  comm_s=sum(map(float, re.findall(r"Tcomm\s*=\s*([\d.]+)", log))),
                  idle_s=sum(map(float, re.findall(r"Tidle\s*=\s*([\d.]+)", log))))
    return cfg, result


def compare(paths):
    if len(paths) < 4 or len(paths) % 2:
        raise ValueError("provide baseline and test directories as pair/current pairs")
    rows = []
    for pair, current in zip(paths[::2], paths[1::2]):
        cfg, a = load(pair, "pair")
        other, b = load(current, "current")
        fixed = {k:v for k,v in cfg.items() if k not in
                 ("threads","n_mkl_threads","lowmem_noise","midmem_noise","subspace","dims")}
        if not rows:
            base, dims = fixed, cfg["dims"]
        if cfg != other or fixed != base or cfg["dims"] != dims[:len(cfg["dims"])]:
            raise ValueError("mismatched control")
        energies = a["energies"] + b["energies"]
        e0, es, ej = energies
        if not es > e0 or not ej > e0:
            raise ValueError("invalid gaps")
        delta = current_dimension(dict(vacuum=e0, S=es, current=ej))
        obs = energies + [delta]
        if not rows:
            baseline = obs
        errors = [abs(x-y) for x,y in zip(obs, baseline)]
        passes = (a["local_checks"] and b["local_checks"] and all(x <= 1e-8 for x in errors)
                  and all(abs(p*a["parity"][0]-1) <= 1e-7 for p in a["parity"]+b["parity"]))
        rows.append(dict(config=cfg, pair=a, current=b, delta=delta,
                         abs_diff=errors, consistent=passes))
    return rows


if __name__ == "__main__":
    results = compare(list(map(Path, sys.argv[1:])))
    print(json.dumps(results, allow_nan=False, indent=1))
    sys.exit(0 if all(r["consistent"] for r in results) else 1)
