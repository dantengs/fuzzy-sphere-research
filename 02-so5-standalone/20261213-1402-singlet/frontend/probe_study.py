"""Exploratory CF1/CF2 estimates on a common grid of complete v4 remeasurement packages."""
import argparse
from pathlib import Path

import numpy as np

from . import analysis, anchor_measure, archive, crossfit, protocol, remeasure, time_filter, time_pencil


def analyze(folders):
    spec, rows = anchor_measure._inputs(folders)
    lags = np.diff(spec["pairs"], axis=1).ravel()
    grid = np.unique(lags)
    if len(grid) < 8 or not np.array_equal(grid, grid[1]*np.arange(len(grid))):
        raise ValueError("need equal time and at least seven consecutive uniform positive gaps")
    dt = float(grid[1]*spec["config"]["dt"])
    w = np.array([r["weight"] for r in rows])
    channels = {}
    for key in remeasure.CHANNELS:
        x = np.stack([r[key] for r in rows])
        # _read has already applied the bridge weights. Average M and anchors only.
        z = np.stack([x[:, lags == k].mean(axis=(1, 2)) for k in grid], axis=1)
        c = .5*(z.real+z.real.swapaxes(-1, -2))
        channels[key] = dict(complex_mean=analysis._complex(z.sum(0)/w.sum()),
                             cf1=crossfit.analyze(c, w, dt),
                             single=time_filter.analyze(c[:, 1:, 0, 0], w, dt, nested=True),
                             pencil=time_pencil.analyze(c, w, dt))
    return dict(schema="cf-probes/1", status="EXPLORATORY_SAME_FIELDS", spec=spec,
                runtime=protocol.runtime(), grid=grid.tolist(), channels=channels,
                sources=[{k: r[k] for k in ("streams", "sha256", "trajectory", "weight")} for r in rows])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probes", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.parent.resolve(strict=True)/args.output.name
    if protocol.SOURCE in out.parents or any(p.resolve() in out.parents for p in args.probes):
        parser.error("write outside the source and probe directories")
    if out.exists():
        raise FileExistsError(out)
    payload = archive.canon(analyze(args.probes))
    with out.open("xb") as stream:
        stream.write(payload+b"\n")
