"""Pure-blind step 2: kappa threshold from the N6-10 KK data (same functions as blindpd.run), written to step2/kappa.json.

python -X utf8 -B scripts/step2_kappa.py   (cwd anywhere)
"""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "blind_pd_pipeline_v0.6.0_pureblind"))
from blindpd.io import SizeData, sha256_file
from blindpd.kk import block_kk
from blindpd.thresholds import valley_threshold


def main():
    cfg = json.load(open(os.path.join(ROOT, "config", "R0.json"), encoding="utf-8"))
    out = os.path.join(ROOT, "step2", "kappa.json")
    if os.path.exists(out):
        sys.exit("step2/kappa.json exists")
    Dmax = cfg["Delta_max"]; pool = []; per_N = {}
    for N in cfg["kappa_rule"]["pool_sizes"]:
        sd = SizeData(os.path.join(ROOT, cfg["kk_export"], f"N{N}"), os.path.join(ROOT, cfg["physics"], f"N{N}"), N)
        n0 = len(pool)
        for key in sd.blocks:
            a, b, L = int(key[1]), int(key[4]), int(key.split("L")[1])
            if L > cfg["L_max"]:
                continue
            for ch in block_kk(sd, a, b, L)["channels"]:
                for s in ch["sectors"]:
                    pool += list(s["kappa"][s["Delta_bar"] <= Dmax])
        per_N[N] = len(pool) - n0
    thr, info = valley_threshold(pool, tuple(cfg["kappa_rule"]["search_range"]))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    rec = dict(kappa_threshold=thr, rule=cfg["kappa_rule"], pool_modes_per_N=per_N, pool_total=len(pool),
               nonzero_pool=int(sum(1 for k in pool if k > 0)), bin=info,
               config_sha256=sha256_file(os.path.join(ROOT, "config", "R0.json")),
               note="computed before steps 3-4; blindpd.run recomputes it with the same code and the run must agree")
    json.dump(rec, open(out, "w", encoding="utf-8"), indent=1)
    print("kappa_threshold", thr, "bin", info["bin_left"], "count", info["bin_count"], "pool", len(pool))


if __name__ == "__main__":
    main()
