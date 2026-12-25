"""USTC0 A100 native CUDA v2 higher-order spectrum production campaign (t3, dt3, t4, dt4, t5, hook_21, hook_31)."""
import argparse
import gc
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cuda_gpu import run_cuda_gpu
from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt


def init_step(n, dt):
    return float(min(0.95, max(0.15, 1.35 * (n ** -0.38) * ((0.05 / dt) ** 0.25))))


def ceil_grid(val, step):
    return round(math.ceil(val / step - 1e-12) * step, 10)


def build_suite(suite):
    if suite == "ed_verify":
        # N=5 (dt=0.02 & 0.01 dense tau grid for high-gap t4/t5/dt4) + N=8 (dt=0.04 & 0.02)
        return [
            dict(
                id="N05_gstar_dt02", n=5, g=0.8642902899515241, theta=5.20, dt=0.02, slices=260,
                min_buffer=112, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14, 16, 20, 24, 28],
                chains=1024, warmup=250, sweeps=600, measure_every=1, seed=20502,
            ),
            dict(
                id="N05_gstar_dt01", n=5, g=0.8642902899515241, theta=5.20, dt=0.01, slices=520,
                min_buffer=224, tau_steps=[0, 4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 56],
                chains=512, warmup=250, sweeps=500, measure_every=1, seed=20501,
            ),
            dict(
                id="N08_gstar_dt04", n=8, g=0.8903705662882018, theta=6.56, dt=0.04, slices=164,
                min_buffer=71, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=1024, warmup=250, sweeps=500, measure_every=1, seed=20804,
            ),
            dict(
                id="N08_gstar_dt02", n=8, g=0.8903705662882018, theta=6.56, dt=0.02, slices=328,
                min_buffer=142, tau_steps=[0, 4, 8, 12, 16, 20, 24, 28],
                chains=512, warmup=250, sweeps=450, measure_every=1, seed=20802,
            ),
        ], [("N05", "N05_gstar_dt02", "N05_gstar_dt01"), ("N08", "N08_gstar_dt04", "N08_gstar_dt02")]

    if suite == "large_sphere":
        # N=12 (dual-dt Richardson vs ED ceiling) + N=16, N=24 (beyond ED)
        return [
            dict(
                id="N12_gstar_dt04", n=12, g=1.0092383457693275, theta=8.00, dt=0.04, slices=200,
                min_buffer=87, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=512, warmup=250, sweeps=450, measure_every=1, seed=21204,
            ),
            dict(
                id="N12_gstar_dt02", n=12, g=1.0092383457693275, theta=8.00, dt=0.02, slices=400,
                min_buffer=174, tau_steps=[0, 4, 8, 12, 16, 20, 24, 28],
                chains=256, warmup=250, sweeps=400, measure_every=2, seed=21202,
            ),
            dict(
                id="N16_g100_Th0920_dt04", n=16, g=1.0, theta=9.20, dt=0.04, slices=230,
                min_buffer=100, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=512, warmup=250, sweeps=350, measure_every=2, seed=21604,
            ),
            dict(
                id="N24_g100_Th1128_dt04", n=24, g=1.0, theta=11.28, dt=0.04, slices=282,
                min_buffer=123, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=256, warmup=200, sweeps=260, measure_every=2, seed=22404,
            ),
        ], [("N12", "N12_gstar_dt04", "N12_gstar_dt02")]

    if suite == "beyond_ed_hess":
        # Beyond-ED large spheres (N=16, N=24) using Hessenberg-protected CUDA v2 engine
        return [
            dict(
                id="N16_g100_Th0720_dt04_hess", n=16, g=1.0, theta=7.20, dt=0.04, slices=180,
                min_buffer=75, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=512, warmup=250, sweeps=350, measure_every=2, seed=31604,
            ),
            dict(
                id="N24_g100_Th0888_dt04_hess", n=24, g=1.0, theta=8.88, dt=0.04, slices=222,
                min_buffer=96, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=256, warmup=200, sweeps=250, measure_every=2, seed=32404,
            ),
        ], []

    if suite == "n5_n12_hess":
        # Hessenberg-protected t5 verification at N=5 + Banach-safe N=12 (Th=6.24) dual-dt Richardson
        return [
            dict(
                id="N05_gstar_dt02_hess", n=5, g=0.8642902899515241, theta=5.20, dt=0.02, slices=260,
                min_buffer=112, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14, 16, 20, 24, 28],
                chains=512, warmup=250, sweeps=500, measure_every=1, seed=30502,
            ),
            dict(
                id="N12_gstar_Th0624_dt04_hess", n=12, g=1.0092383457693275, theta=6.24, dt=0.04, slices=156,
                min_buffer=65, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=512, warmup=250, sweeps=400, measure_every=1, seed=31204,
            ),
            dict(
                id="N12_gstar_Th0624_dt02_hess", n=12, g=1.0092383457693275, theta=6.24, dt=0.02, slices=312,
                min_buffer=130, tau_steps=[0, 4, 8, 12, 16, 20, 24, 28],
                chains=256, warmup=250, sweeps=350, measure_every=2, seed=31202,
            ),
        ], [("N12_Th0624_hess", "N12_gstar_Th0624_dt04_hess", "N12_gstar_Th0624_dt02_hess")]

    if suite == "final_hess":
        # Complete t5 Richardson at N=5, Hessenberg t5 at N=8, and beyond-ED N=16, 20, 24
        return [
            dict(
                id="N16_g100_Th0720_dt04_hess", n=16, g=1.0, theta=7.20, dt=0.04, slices=180,
                min_buffer=75, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=256, warmup=250, sweeps=240, measure_every=2, seed=11604,
            ),
            dict(
                id="N20_g100_Th0720_dt04_hess", n=20, g=1.0, theta=7.20, dt=0.04, slices=180,
                min_buffer=75, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=256, warmup=200, sweeps=240, measure_every=2, seed=32004,
            ),
            dict(
                id="N24_g100_Th0720_dt04_hess", n=24, g=1.0, theta=7.20, dt=0.04, slices=180,
                min_buffer=75, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=256, warmup=200, sweeps=220, measure_every=2, seed=32414,
                fallback_theta=6.40, fallback_slices=160, fallback_min_buffer=66,
            ),
            dict(
                id="N08_gstar_dt04_hess", n=8, g=0.8903705662882018, theta=6.56, dt=0.04, slices=164,
                min_buffer=71, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=512, warmup=250, sweeps=450, measure_every=1, seed=30804,
            ),
            dict(
                id="N05_gstar_dt01_hess", n=5, g=0.8642902899515241, theta=5.20, dt=0.01, slices=520,
                min_buffer=224, tau_steps=[0, 4, 8, 12, 16, 20, 24, 28, 32, 40, 48, 56],
                chains=512, warmup=250, sweeps=500, measure_every=1, seed=30501,
            ),
        ], [("N05_hess", "N05_gstar_dt02_hess", "N05_gstar_dt01_hess")]

    if suite == "bonus_hess":
        # Runs in parallel on idle gpu003: N=8 dt=0.02 Hessenberg (for full N=8 t5 Richardson)
        # + N=12 Th=8.00 Hessenberg (aniso~0.003 clean projection check vs Th=6.24)
        return [
            dict(
                id="N08_gstar_dt02_hess", n=8, g=0.8903705662882018, theta=6.56, dt=0.02, slices=328,
                min_buffer=142, tau_steps=[0, 4, 8, 12, 16, 20, 24, 28],
                chains=512, warmup=250, sweeps=450, measure_every=1, seed=30802,
            ),
            dict(
                id="N12_gstar_Th0800_dt04_hess", n=12, g=1.0092383457693275, theta=8.00, dt=0.04, slices=200,
                min_buffer=87, tau_steps=[0, 2, 4, 6, 8, 10, 12, 14],
                chains=512, warmup=250, sweeps=450, measure_every=1, seed=31214,
                fallback_theta=7.20, fallback_slices=180, fallback_min_buffer=77,
            ),
        ], [("N08_hess", "N08_gstar_dt04_hess", "N08_gstar_dt02_hess")]

    raise ValueError(f"Unknown suite: {suite}")


def print_higher_summary(tag, res):
    corr = res.get("correlators", {})
    chs = corr.get("channels", {})
    dims = corr.get("self_calibrated", {}).get("dimensions", {})
    mp = res.get("multipoles", {})
    print(
        f"  DONE {tag}: wall={res['wall_seconds']:.1f}s | E0={res['energy']:.4f}({res['energy_se']:.4f}) | "
        f"m2_iso={mp.get('s0_iso', float('nan')):.4f} | aniso={mp.get('so5_rel_anisotropy', float('nan')):.4f} | "
        f"cross={res['cross_slice_max_err']:.2e} | peak_mem={res['peak_cuda_mem_mib']:.0f}MiB",
        flush=True,
    )
    for ch in ("phi_perp", "current_J", "tensor_T", "hook_21", "t3", "dt3", "hook_31", "t4", "dt4", "t5"):
        if ch not in chs:
            continue
        c_info = chs[ch]
        g_v, g_e = c_info.get("gap"), c_info.get("gap_se")
        d_info = dims.get(ch)
        win = c_info.get("fit_window_taus", [])
        g_str = f"{g_v:.4f}({g_e:.4f})" if (g_v is not None and g_e is not None) else "None"
        d_str = f"{d_info['Delta']:.4f}({d_info['Delta_se']:.4f})" if d_info else "None"
        print(f"    {ch:10s}: gap={g_str:16s} | Delta={d_str:16s} | win={win}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=("ed_verify", "large_sphere", "beyond_ed_hess", "n5_n12_hess", "final_hess", "bonus_hess"), required=True)
    ap.add_argument("--out-dir", type=str, required=True)
    ap.add_argument("--device", type=str, default="cuda:0")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tasks, rich_pairs = build_suite(args.suite)

    results = {}
    t0_all = time.perf_counter()
    for t in tasks:
        p = out_dir / f"{t['id']}.json"
        if p.exists():
            print(f"[SKIP] {t['id']} already exists at {p}", flush=True)
            results[t["id"]] = json.loads(p.read_text(encoding="utf-8"))
            print_higher_summary(t["id"], results[t["id"]])
            continue
        step = init_step(t["n"], t["dt"])
        print(
            f"\n[RUN] {t['id']}: N={t['n']} g={t['g']:.6f} Th={t['theta']:.2f} dt={t['dt']} L={t['slices']} "
            f"C={t['chains']} w={t['warmup']} s={t['sweeps']} me={t['measure_every']} buf={t['min_buffer']} step0={step:.3f}",
            flush=True,
        )
        gc.collect()
        try:
            res = run_cuda_gpu(
                n=t["n"], g=t["g"], theta=t["theta"], slices=t["slices"],
                warmup=t["warmup"], sweeps=t["sweeps"], chains=t["chains"],
                seed=t["seed"], step=step, method="pcn", stabilization="full_qr",
                device=args.device, angular=True, multipoles=True,
                correlator_tau_steps=t["tau_steps"], measure_every=t["measure_every"], measure_offset=0,
                n_anchors=1, min_buffer=t["min_buffer"], avg_spatial=True,
                auto_tune_step=True, bridge_weight=0.25, bridge_theta0=0.9, verify_j=True,
                higher_order=True,
            )
        except FloatingPointError as exc:
            print(f"  [WARN] {t['id']} failed strict certificate: {exc}", flush=True)
            if "fallback_theta" in t:
                fb_th, fb_L, fb_buf = t["fallback_theta"], t["fallback_slices"], t["fallback_min_buffer"]
                print(f"  [RETRY] {t['id']} at Banach-safe fallback Th={fb_th} L={fb_L} buf={fb_buf}", flush=True)
                res = run_cuda_gpu(
                    n=t["n"], g=t["g"], theta=fb_th, slices=fb_L,
                    warmup=t["warmup"], sweeps=t["sweeps"], chains=t["chains"],
                    seed=t["seed"] + 1000, step=step, method="pcn", stabilization="full_qr",
                    device=args.device, angular=True, multipoles=True,
                    correlator_tau_steps=t["tau_steps"], measure_every=t["measure_every"], measure_offset=0,
                    n_anchors=1, min_buffer=fb_buf, avg_spatial=True,
                    auto_tune_step=True, bridge_weight=0.25, bridge_theta0=0.9, verify_j=True,
                    higher_order=True,
                )
            else:
                continue
        res["task_id"] = t["id"]
        res["suite"] = args.suite
        res["higher_order"] = True
        tmp = p.with_suffix(".json.tmp")
        tmp.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        tmp.replace(p)
        results[t["id"]] = res
        print_higher_summary(t["id"], res)

    for label, coarse_id, fine_id in rich_pairs:
        if coarse_id not in results and (out_dir / f"{coarse_id}.json").exists():
            results[coarse_id] = json.loads((out_dir / f"{coarse_id}.json").read_text(encoding="utf-8"))
        if fine_id not in results and (out_dir / f"{fine_id}.json").exists():
            results[fine_id] = json.loads((out_dir / f"{fine_id}.json").read_text(encoding="utf-8"))
        if coarse_id in results and fine_id in results:
            rich = richardson_extrapolate_dt(results[coarse_id], results[fine_id])
            rp = out_dir / f"{label}_richardson.json"
            rp.write_text(json.dumps(rich, indent=2) + "\n", encoding="utf-8")
            print(f"\n=== RICHARDSON {label} ({coarse_id} + {fine_id}) ===", flush=True)
            for ch in ("phi_perp", "current_J", "tensor_T", "hook_21", "t3", "dt3", "hook_31", "t4", "dt4", "t5"):
                g_d = rich["gaps"].get(ch)
                d_d = rich["dimensions"].get(ch)
                if g_d or d_d:
                    gs = f"{g_d['value']:.4f}({g_d['se']:.4f})" if (g_d and g_d.get("value") is not None) else (g_d.get("status") if g_d else "—")
                    ds = f"{d_d['value']:.4f}({d_d['se']:.4f})" if (d_d and d_d.get("value") is not None) else (d_d.get("status") if d_d else "—")
                    print(f"  {ch:10s}: gap_dt0={gs:18s} | Delta_dt0={ds}", flush=True)

    print(f"\n=== SUITE {args.suite} FINISHED IN {time.perf_counter() - t0_all:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
