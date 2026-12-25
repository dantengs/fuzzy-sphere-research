"""Multi-node high-statistics Fig. 4 real-space campaign at g = 15.1 (arXiv:2611.37075).

Shards 3,360 independent Markov chains across 9 Slurm nodes (1,440 physical cores)
covering all 10 Fig. 4 radii N_0 = 20, 42, 56, 72, 90, 110, 132, 156, 182, 210
with 256-512 independent chains per radius, then aggregates per-chain sums for
unweighted OLS and inverse-variance WLS real-space eta_phi^eff(theta) fits.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import socket
import time
import numpy as np

from ising_sphere_v2.observables import realspace_correlator, reweight_chains
from ising_sphere_v2.parallel import default_slices_for_tproj, run_ising_chains
from ising_sphere_v2.scaling import fit_realspace_eta_phi_angles


# 9 balanced node shards across all 9 idle compute nodes (1,440 physical cores):
# Shards 0, 1, 2 -> 256-core epyc9755 nodes
# Shard  3       ->  96-core xeon8488c node
# Shards 4, 5, 6 -> 128-core epyc7j13 nodes
# Shards 7, 8    ->  96-core xeon8474c nodes
SHARD_WORKLOADS = {
    0: [
        # (n_cut, chain_start, chain_end, warmup_pairs, measurements)
        (14, 0, 256, 35, 50),      # N0=210, 256 chains (12,800 meas)
    ],
    1: [
        (14, 256, 512, 35, 50),    # N0=210, +256 chains -> 512 chains (25,600 meas total)
    ],
    2: [
        (13, 0, 256, 40, 75),      # N0=182, 256 chains (19,200 meas)
    ],
    3: [
        (13, 256, 352, 40, 75),    # N0=182, +96 chains -> 352 chains (26,400 meas total)
    ],
    4: [
        (12, 0, 128, 45, 90),      # N0=156, 128 chains (11,520 meas)
    ],
    5: [
        (12, 128, 256, 45, 90),    # N0=156, +128 chains -> 256 chains (23,040 meas total)
    ],
    6: [
        (11, 0, 256, 50, 100),     # N0=132, 256 chains (25,600 meas total)
    ],
    7: [
        (10, 0, 288, 55, 120),     # N0=110, 288 chains (34,560 meas total)
    ],
    8: [
        (9, 0, 288, 60, 150),      # N0=90,  288 chains (43,200 meas total)
        (8, 0, 288, 65, 180),      # N0=72,  288 chains (51,840 meas total)
        (7, 0, 288, 75, 220),      # N0=56,  288 chains (63,360 meas total)
        (6, 0, 288, 80, 250),      # N0=42,  288 chains (72,000 meas total)
        (4, 0, 288, 85, 250),      # N0=20,  288 chains (72,000 meas total)
    ],
    # Memory-safe N0=210 shards (peak RSS 2.87 GB/worker -> 88 workers = 252 GB < 365G; 96 workers on 1.5TB Xeon):
    9: [
        (14, 0, 88, 35, 50),       # N0=210, chains 0..87 on example-node-384-0
    ],
    10: [
        (14, 88, 176, 35, 50),     # N0=210, chains 88..175 on example-node-384-3
    ],
    11: [
        (14, 176, 264, 35, 50),    # N0=210, chains 176..263 on example-node-384-4
    ],
    12: [
        (14, 264, 360, 35, 50),    # N0=210, chains 264..359 on xeon8488c-1536-0 (360 ch = 18,000 meas total)
    ],
    # Fast offload of small radii N0=56, 42, 20 onto idle 256-core example-node-384-0 (shard 8 auto-skips existing):
    13: [
        (7, 0, 288, 75, 220),      # N0=56,  288 chains (63,360 meas total)
        (6, 0, 288, 80, 250),      # N0=42,  288 chains (72,000 meas total)
        (4, 0, 288, 85, 250),      # N0=20,  288 chains (72,000 meas total)
    ],
}


def run_shard(shard_id: int, out_dir: Path, cpus: int):
    specs = SHARD_WORKLOADS[int(shard_id)]
    chunks_dir = out_dir / "chunks"
    chunks_dir.mkdir(parents=True, exist_ok=True)

    # Note: on shard 1 and shard 2 where two 128-chain groups share a 256-core node,
    # running sequentially with processes=min(cpus, len(chain_ids)) uses 128 cores per stage
    # or we can flatten / run with full cpus when len(chain_ids)==256.
    # For shard 1 (128 of N0=210 + 128 of N0=182), run both concurrently via 2 sub-processes
    # or split into 2 x 128-core pools so all 256 cores stay busy 100% of the time!
    from concurrent.futures import ThreadPoolExecutor

    total_chains_in_shard = sum(c1 - c0 for (_, c0, c1, _, _) in specs)
    can_run_all_concurrent = (total_chains_in_shard <= cpus and len(specs) > 1)

    def run_one_group(item):
        n_cut, c0, c1, warm, meas = item
        n0 = n_cut * (n_cut + 1)
        out_file = chunks_dir / f"chunk_N0_{n0:03d}_c{c0:03d}_{c1:03d}.json"
        if out_file.exists():
            print(f"[SKIP EXISTING] {out_file.name}", flush=True)
            return
        sl, dt, _, _ = default_slices_for_tproj(n_cut, t_proj=0.6, max_dt=0.1)
        chain_ids = list(range(c0, c1))
        procs = min(cpus, len(chain_ids))
        t0 = time.time()
        print(
            f"[START] shard={shard_id} N0={n0} chains={c0}..{c1-1} ({len(chain_ids)} ch) "
            f"L={sl} dt={dt:.5f} warm={warm} meas={meas} procs={procs}",
            flush=True,
        )
        res = run_ising_chains(
            n_cut=n_cut,
            g=15.1,
            slices=sl,
            dt=dt,
            chain_ids=chain_ids,
            root_seed=20291510 + n_cut * 1000,
            task_id=f"highstat_fig4_N0_{n0:03d}_g15.10",
            warmup_pairs=warm,
            measurements=meas,
            sampler="mala",
            processes=procs,
            check_density_energy=False,
            track_worst_path=False,
        )
        wall = time.time() - t0
        payload = {
            "n_cut": n_cut,
            "N0": n0,
            "R": res["R"],
            "g": 15.1,
            "slices": sl,
            "dt": dt,
            "warmup_pairs": warm,
            "measurements_per_chain": meas,
            "wall_sec": wall,
            "mean_accept": res["mean_accept"],
            "max_condition": res["max_condition"],
            "drift_B3_minus_B2_S0_z": res["drift_B3_minus_B2_S0_z"],
            "tau_int_S0_unsigned": res["autocorr_S0_unsigned"]["tau_int"],
            "chain_sums": [
                {
                    "chain_id": ch["chain_id"],
                    "count": ch["count"],
                    "phase_re": float(ch["phase_sum"].real),
                    "phase_im": float(ch["phase_sum"].imag),
                    "energy_re": float(ch["energy_sum"].real),
                    "energy_im": float(ch["energy_sum"].imag),
                    "S_ell_re": ch["S_ell_sum"].real.tolist(),
                    "S_ell_im": ch["S_ell_sum"].imag.tolist(),
                    "Z_k_re": ch["Z_k_sum"].real.tolist(),
                    "Z_k_im": ch["Z_k_sum"].imag.tolist(),
                }
                for ch in res["chains"]
            ],
        }
        tmp = out_file.with_name(f"{out_file.stem}.{socket.gethostname()}.{os.getpid()}.tmp")
        tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        tmp.replace(out_file)
        print(
            f"[DONE] N0={n0} chains={c0}..{c1-1} in {wall:.1f}s | "
            f"r_mass={res['summary']['central']['r_mass']:.4f}+-{res['summary']['se']['r_mass']:.4f} "
            f"S0={res['summary']['central']['S0']:.3f}+-{res['summary']['se']['S0']:.3f} "
            f"RePhi={res['summary']['central']['mean_phase_real']:.4f}",
            flush=True,
        )

    if can_run_all_concurrent:
        with ThreadPoolExecutor(max_workers=len(specs)) as ex:
            futs = [ex.submit(run_one_group, item) for item in specs]
            for f in futs:
                f.result()
    else:
        for item in specs:
            run_one_group(item)


def analyze_high_stat(out_dir: Path, orig_dir: Path | None = None):
    chunks_dir = out_dir / "chunks"
    by_n0 = {}
    for p in sorted(chunks_dir.glob("chunk_N0_*.json")):
        d = json.loads(p.read_text(encoding="utf-8"))
        by_n0.setdefault(d["N0"], []).append(d)

    # Optionally also build a combined (original 64 chains + new 256/384 chains) ensemble!
    orig_by_n0 = {}
    if orig_dir is not None and (orig_dir / "tasks").exists():
        for n0 in by_n0:
            tp = orig_dir / "tasks" / f"scan_N0_{n0:03d}_g15.10.json"
            if tp.exists():
                orig_by_n0[n0] = json.loads(tp.read_text(encoding="utf-8"))

    def hydrate_chunks(chunk_list, extra_orig=None):
        chains = []
        meta = chunk_list[0]
        for ch_doc in chunk_list:
            for cs in ch_doc["chain_sums"]:
                chains.append({
                    "chain_id": int(cs["chain_id"]),
                    "count": int(cs["count"]),
                    "phase_sum": complex(cs["phase_re"], cs["phase_im"]),
                    "energy_sum": complex(cs["energy_re"], cs["energy_im"]),
                    "S_ell_sum": np.asarray(cs["S_ell_re"]) + 1j * np.asarray(cs["S_ell_im"]),
                    "Z_k_sum": np.asarray(cs["Z_k_re"]) + 1j * np.asarray(cs["Z_k_im"]),
                })
        if extra_orig is not None:
            offset = 10000
            for cs in extra_orig.get("chain_sums", extra_orig.get("chains", [])):
                if "phase_re" in cs:
                    chains.append({
                        "chain_id": offset + int(cs["chain_id"]),
                        "count": int(cs["count"]),
                        "phase_sum": complex(cs["phase_re"], cs["phase_im"]),
                        "energy_sum": complex(cs["energy_re"], cs["energy_im"]),
                        "S_ell_sum": np.asarray(cs["S_ell_re"]) + 1j * np.asarray(cs["S_ell_im"]),
                        "Z_k_sum": np.asarray(cs["Z_k_re"]) + 1j * np.asarray(cs["Z_k_im"]),
                    })
        chains.sort(key=lambda c: c["chain_id"])
        summary = reweight_chains(chains, radius=meta["R"])
        chunk_diags = [
            {
                "chains": len(ch_doc["chain_sums"]),
                "wall_sec": ch_doc["wall_sec"],
                "mean_accept": ch_doc["mean_accept"],
                "max_condition": ch_doc["max_condition"],
                "drift_B3_minus_B2_S0_z": ch_doc["drift_B3_minus_B2_S0_z"],
                "tau_int_S0_unsigned": ch_doc["tau_int_S0_unsigned"],
            }
            for ch_doc in chunk_list
        ]
        return {
            "N0": meta["N0"],
            "n_cut": meta["n_cut"],
            "R": meta["R"],
            "g": 15.1,
            "slices": meta["slices"],
            "dt": meta["dt"],
            "warmup_pairs": meta["warmup_pairs"],
            "n_chains": len(chains),
            "measurements_per_chain": meta["measurements_per_chain"],
            "total_measurements": int(sum(c["count"] for c in chains)),
            "chunk_diagnostics": chunk_diags,
            "summary": summary,
        }

    runs = [hydrate_chunks(by_n0[n0]) for n0 in sorted(by_n0)]
    runs_pooled = [hydrate_chunks(by_n0[n0], orig_by_n0.get(n0)) for n0 in sorted(by_n0)]
    th_grid = np.linspace(5.0, 355.0, 141)
    ols_fits = fit_realspace_eta_phi_angles(
        runs, n0_min_list=(20, 42, 56, 72, 90), theta_deg_grid=th_grid
    )
    ols_pooled = fit_realspace_eta_phi_angles(
        runs_pooled, n0_min_list=(20, 42, 56, 72, 90), theta_deg_grid=th_grid
    )

    # Also compute inverse-variance WLS real-space fits with exact multi-sample delete-one-chain jackknife SE
    th_rad = np.deg2rad(th_grid)
    wls_fits = {}
    for n0_min in (20, 42, 56, 72, 90):
        sub = [r for r in runs if r["N0"] >= n0_min]
        ln_r = np.log([r["R"] for r in sub])
        c_mat = np.array([realspace_correlator(r["summary"]["central"]["S_ell"], r["R"], th_rad) for r in sub])
        loo_c = [
            np.array([realspace_correlator(rep["S_ell"], r["R"], th_rad) for rep in r["summary"]["loo"]])
            for r in sub
        ]
        valid = np.all(c_mat > 0.0, axis=0)
        for lc in loo_c:
            valid = valid & np.all(lc > 0.0, axis=0)
        mid_v = (th_grid[valid] >= 90.0) & (th_grid[valid] <= 270.0)

        # Pointwise jackknife variance of ln C_R(theta) at each sphere
        ln_c_se2 = np.zeros((len(sub), np.count_nonzero(valid)), dtype=np.float64)
        for s_idx, lc in enumerate(loo_c):
            nc = len(lc)
            lnc_reps = np.log(lc[:, valid])
            ln_c_se2[s_idx] = ((nc - 1.0) / nc) * np.sum(
                (lnc_reps - np.mean(lnc_reps, axis=0, keepdims=True)) ** 2, axis=0
            )
        w = 1.0 / np.maximum(ln_c_se2, 1e-16)

        def wls_eta(lnc_matrix):
            ws = np.sum(w, axis=0)
            xm = np.sum(w * ln_r[:, None], axis=0) / ws
            ym = np.sum(w * lnc_matrix, axis=0) / ws
            num = np.sum(w * (ln_r[:, None] - xm) * (lnc_matrix - ym), axis=0)
            den = np.sum(w * ((ln_r[:, None] - xm) ** 2), axis=0)
            return -(num / den) - 1.0

        ln_c0 = np.log(c_mat[:, valid])
        eta_wls = wls_eta(ln_c0)
        mean_wls = float(np.mean(eta_wls[mid_v]))
        jk_var_wls = 0.0
        for s_idx, lc in enumerate(loo_c):
            nc = len(lc)
            reps_mean = []
            for k in range(nc):
                mod = ln_c0.copy()
                mod[s_idx] = np.log(lc[k, valid])
                reps_mean.append(float(np.mean(wls_eta(mod)[mid_v])))
            arr = np.asarray(reps_mean)
            jk_var_wls += ((nc - 1.0) / nc) * float(np.sum((arr - np.mean(arr)) ** 2))
        wls_fits[str(n0_min)] = {
            "mean_90_270": mean_wls,
            "mean_90_270_se": float(np.sqrt(jk_var_wls)),
        }

    paper_refs = {20: (0.543, 0.015), 72: (0.356, 0.016), 90: (0.311, 0.022)}
    summary_rows = {}
    for k in (20, 42, 56, 72, 90):
        o = ols_fits[k]
        op = ols_pooled[k]
        w_e = wls_fits[str(k)]
        sub_r = [r for r in runs if r["N0"] >= k]
        lnr = np.log([r["R"] for r in sub_r])
        lnrc = lnr - np.mean(lnr)
        lev = {str(r["N0"]): float(-w / np.dot(lnrc, lnrc)) for r, w in zip(sub_r, lnrc)}
        row = {
            "sizes": o["sizes"],
            "ols_high_stat_mean_90_270": o["mean_90_270"],
            "ols_high_stat_se": o["mean_90_270_se"],
            "ols_pooled_mean_90_270": op["mean_90_270"],
            "ols_pooled_se": op["mean_90_270_se"],
            "wls_high_stat_mean_90_270": w_e["mean_90_270"],
            "wls_high_stat_se": w_e["mean_90_270_se"],
            "leverage_d_eta_d_lnC": lev,
        }
        if k in paper_refs:
            pv, pse = paper_refs[k]
            row["paper_mean"] = pv
            row["paper_se"] = pse
            row["ols_high_stat_z_vs_paper"] = float((o["mean_90_270"] - pv) / np.hypot(o["mean_90_270_se"], pse))
            row["ols_pooled_z_vs_paper"] = float((op["mean_90_270"] - pv) / np.hypot(op["mean_90_270_se"], pse))
            row["wls_z_vs_paper"] = float((w_e["mean_90_270"] - pv) / np.hypot(w_e["mean_90_270_se"], pse))
        summary_rows[str(k)] = row
        print(
            f"[HIGH-STAT Fig. 4 N0_min={k:2d}] "
            f"HighOLS={o['mean_90_270']:.4f}+-{o['mean_90_270_se']:.4f} | "
            f"PooledOLS={op['mean_90_270']:.4f}+-{op['mean_90_270_se']:.4f}"
            + (f" | Paper={paper_refs[k][0]:.3f}+-{paper_refs[k][1]:.3f} (z_high={row['ols_high_stat_z_vs_paper']:+.2f}, z_pool={row['ols_pooled_z_vs_paper']:+.2f})" if k in paper_refs else ""),
            flush=True,
        )

    per_radius = [
        {
            "N0": r["N0"],
            "R": r["R"],
            "warmup_pairs": r["warmup_pairs"],
            "n_chains": r["n_chains"],
            "measurements_per_chain": r["measurements_per_chain"],
            "total_measurements": r["total_measurements"],
            "chunk_diagnostics": r["chunk_diagnostics"],
            "RePhi": r["summary"]["central"]["mean_phase_real"],
            "RePhi_se": r["summary"]["se"]["mean_phase_real"],
            "S0": r["summary"]["central"]["S0"],
            "S0_se": r["summary"]["se"]["S0"],
            "S1": r["summary"]["central"]["S1"],
            "S1_se": r["summary"]["se"]["S1"],
            "r_mass": r["summary"]["central"]["r_mass"],
            "r_mass_se": r["summary"]["se"]["r_mass"],
            "Z1": r["summary"]["central"]["Z1"],
            "Z1_se": r["summary"]["se"]["Z1"],
        }
        for r in runs
    ]

    report = {
        "total_independent_chains_high_stat": int(sum(r["n_chains"] for r in runs)),
        "total_midpoint_measurements_high_stat": int(sum(r["total_measurements"] for r in runs)),
        "total_independent_chains_pooled": int(sum(r["n_chains"] for r in runs_pooled)),
        "total_midpoint_measurements_pooled": int(sum(r["total_measurements"] for r in runs_pooled)),
        "per_radius_g15_1": per_radius,
        "fig4_realspace_comparison": summary_rows,
        "theta_deg": th_grid.tolist(),
        "ols_profiles_high_stat": {
            str(k): {
                "eta_phi_eff": ols_fits[k]["eta_phi_eff"].tolist(),
                "eta_phi_se": ols_fits[k]["eta_phi_se"].tolist(),
            }
            for k in (20, 42, 56, 72, 90)
        },
        "ols_profiles_pooled": {
            str(k): {
                "eta_phi_eff": ols_pooled[k]["eta_phi_eff"].tolist(),
                "eta_phi_se": ols_pooled[k]["eta_phi_se"].tolist(),
            }
            for k in (20, 42, 56, 72, 90)
        },
    }
    out_path = out_dir / "high_stat_fig4_report.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved high-stat Fig. 4 report -> {out_path}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("shard", "analyze"), required=True)
    parser.add_argument("--shard-id", type=int, default=0)
    parser.add_argument("--cpus", type=int, default=256)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/results/high_stat_fig4"),
    )
    parser.add_argument(
        "--orig-dir",
        type=Path,
        default=Path("/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/results/cluster_epyc9755"),
    )
    args = parser.parse_args()
    if args.mode == "shard":
        run_shard(args.shard_id, args.out_dir, args.cpus)
    else:
        analyze_high_stat(args.out_dir, args.orig_dir)


if __name__ == "__main__":
    main()
