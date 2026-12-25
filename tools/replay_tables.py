"""Replay selected published tables in a temporary directory. Never starts a solver."""
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
ANALYSIS = ROOT / "26-spectroscopy/analysis"
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
           PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1")


def compare(actual, expected):
    def rows(path):
        with path.open(encoding="utf-8-sig", newline="") as f:
            return list(csv.reader(f))

    left, right = rows(actual), rows(expected)
    if len(left) != len(right) or not right or left[0] != right[0]:
        raise ValueError(f"Table shape or header changed in {expected}")
    for index, (a, b) in enumerate(zip(left, right), 1):
        if len(a) != len(b):
            raise ValueError(f"Width changed in {expected} at line {index}")
        for column, (x, y) in enumerate(zip(a, b), 1):
            if x != y and not math.isclose(float(x), float(y), abs_tol=1e-10, rel_tol=1e-10):
                raise ValueError(f"{expected.name} row {index} column {column}: {x} vs {y}")
    print(f"OK  {expected.name} ({len(right)-1} rows)", flush=True)


def replay(scratch, folder, scripts, inputs, script, outputs):
    here = scratch / folder
    here.mkdir(parents=True, exist_ok=True)
    for name in scripts + inputs:
        shutil.copyfile(ANALYSIS / folder / name, here / name)
    subprocess.run([sys.executable, "-B", script], cwd=here, env=ENV, check=True,
                   stdout=subprocess.DEVNULL)
    for name in outputs:
        compare(here / name, ANALYSIS / folder / name)


def main():
    if sys.flags.optimize:
        raise RuntimeError("Run without -O to preserve scientific assertions")
    with tempfile.TemporaryDirectory(prefix="fuzzy-replay-") as temp:
        work = Path(temp)
        replay(work, "ising_cpt_public", ["cpt.py", "extract.py"],
               ["ope_raw.csv", "spectrum.csv", "fig10.csv", "fig11.csv"], "cpt.py",
               ["ope_intercepts.csv", "reproduction.csv", "fig10_couplings.csv",
                "fig8_couplings.csv", "fig11_roots.csv"])
        replay(work, "so5_corr_1224", ["compare.py", "ground.py"], ["ED.csv"],
               "compare.py", ["crossings.csv"])
        (work / "cpt_1224").mkdir()
        for name in ["fixed.csv", "matched.csv"]:
            shutil.copyfile(ANALYSIS / "cpt_1224" / name, work / "cpt_1224" / name)
        replay(work, "so5_corr_1224/dimensions", ["analyze.py"], [], "analyze.py",
               ["corrected.csv", "fixed_g.csv", "models.csv", "local_power_subtracted.csv"])
        source = ROOT / "27-mc-reanalysis/so5/flow_source_v2/direct"
        for name in ("direct.py", "input.csv"):
            shutil.copyfile(source / name, work / name)
        check = ("import direct as d, numpy as np; "
                 "data = np.loadtxt('input.csv', delimiter=',', skiprows=1); "
                 "assert data.shape == (128, 4); print('MC input and synthetic checks', d.check(data))")
        subprocess.run([sys.executable, "-B", "-c", check], cwd=work, env=ENV, check=True)


if __name__ == "__main__":
    main()

