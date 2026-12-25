"""Pre-registered kappa threshold from raw KK of N = 6..10 (rule A, blindpd.thresholds valley rule).

    python -X utf8 -B tools/kappa_threshold.py KAPPA_POOL OUT.json        (cwd: analysis/hardgate)

KAPPA_POOL holds kk/N<n>/ (KK export: meta.json + *.f64) and physics/N<n>/parity.csv for n = 6..10.
Pool = kappa = K2/(2 Delta_bar) of every KK sector mode with Delta_bar <= 6.25 of every block; the
threshold is the centre of the lowest-count log10 bin in [1e-3, 10**-0.5] (blindpd/thresholds.py).
No N12 data and no P/D label enter.  This is the threshold() step of the N12 analysis of 2026-10-28
that wrote threshold_from_raw.json; rule C (n12_blind_switch_kk_v3/) and the phi-phi-J
channel read that file as a frozen external input.  The output format is the same byte for byte.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from blindpd.io import SizeData  # noqa: E402
from blindpd.kk import block_kk  # noqa: E402
from blindpd.thresholds import valley_threshold  # noqa: E402

POOL_SIZES = range(6, 11)
DELTA_MAX = 6.25


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, np.generic):
        return clean(x.item())
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def threshold(pool_root):
    pool = []
    for n in POOL_SIZES:
        sd = SizeData(str(pool_root / f"kk/N{n}"), str(pool_root / f"physics/N{n}"), n)
        for key in sd.blocks:
            a, b, L = int(key[1]), int(key[4]), int(key.split("L")[1])
            for ch in block_kk(sd, a, b, L)["channels"]:
                for sec in ch["sectors"]:
                    pool.extend(sec["kappa"][sec["Delta_bar"] <= DELTA_MAX])
    value, info = valley_threshold(pool)
    return value, dict(info, pool_sizes=list(POOL_SIZES), pool_modes=len(pool), source="raw KK only")


def main(pool_root, out):
    thr, info = threshold(Path(pool_root))
    Path(out).write_text(json.dumps(clean(dict(threshold=thr, rule=info)), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"kappa_c = {thr}  ({info['pool_modes']} modes, bin_left {info['bin_left']}, count {info['bin_count']})")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:3])
