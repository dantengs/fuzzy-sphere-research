"""Two-sided (Cold vs Ordered start) 13-mode Fourier-collective critical run up to N = 100.

Eliminates imaginary-time critical slowing down (tau_equil ~ xi_tau^2 ~ N) at large N
using the exact O(N^2) zero-expm block identity L(gamma_t) B_t(0) = B_t(delta x_t) for
joint orthonormal DCT-II Matsubara pCN jumps (modes k = 0..12) every sweep, and tests
strict two-sided convergence between disordered cold starts and polarized warm starts
at h = 0.2130 across N = 9, 16, 25, 36, 49, 64, 81, 100 (z = 1 scaled beta = 10*sqrt(N)).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
import json
import math
import os
from pathlib import Path
import socket
import time
import numpy as np

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    def threadpool_limits(**_kwargs):
        return nullcontext()

from dqcp_v2.sampler import chain_rng
from fuzzy_ising_3d_v2.analysis import jackknife_from_loo, PAPER_DELTA_SIGMA
from fuzzy_ising_3d_v2.large_n_campaign import (
    FastDiagonalPropagator,
    _chordal_delta_sigma_fit,
    _fast_qr_positive,
    isotropic_cl_from_density,
    THETA_FIT_DEG,
)
from fuzzy_ising_3d_v2.observables import bilinear_moments_2layer, delta_sigma_proxy_from_cl
from fuzzy_ising_3d_v2.stabilization import midpoint_state


CRITICAL_H = 0.2130
RADII = (9, 16, 25, 36, 49, 64, 81, 100)


def _dct_basis(slices: int, n_modes: int = 13) -> np.ndarray:
    t_grid = np.arange(slices, dtype=np.float64) + 0.5
    m_keep = min(n_modes, slices)
    basis = np.zeros((m_keep, slices), dtype=np.float64)
    basis[0] = 1.0 / math.sqrt(slices)
    for k in range(1, m_keep):
        basis[k] = math.sqrt(2.0 / slices) * np.cos(math.pi * k * t_grid / slices)
    return basis


def run_one_fourier_chain(spec: dict) -> dict:
    with threadpool_limits(limits=1):
        n = int(spec["n"])
        h = float(spec["h"])
        dt = float(spec["dt"])
        slices = int(spec["slices"])
        warmup = int(spec["warmup"])
        measure_sweeps = int(spec["measure_sweeps"])
        stride = int(spec["stride"])
        cid = int(spec["chain_id"])
        init_mode = str(spec["init_mode"])  # "cold" or "ordered"
        root_seed = int(spec["root_seed"])

        prop = FastDiagonalPropagator(n, h=h, dt=dt)
        rng = chain_rng(root_seed, f"fourier_N{n:03d}_h{h:.4f}_{init_mode}", cid)
        fields = rng.standard_normal((1, slices, prop.n_fields))

        alpha0 = float((prop.cz_by_m[0][0] * prop.diag_tables[0][0, 0]).real)
        z00 = prop.z00_field_index
        if init_mode == "ordered":
            # Critical mean magnetization amplitude |M| ~ sqrt(2.1 * N^{2 - 0.518})
            m_init = math.sqrt(2.3 * (float(n) ** (2.0 - PAPER_DELTA_SIGMA)))
            sign_init = 1.0 if (cid % 2 == 0) else -1.0
            fields[0, :, z00] += sign_init * alpha0 * m_init

        trial = prop.trial[None, :, :].copy()
        layers = np.empty((slices, 1, 2 * n, 2 * n), dtype=np.complex128)
        chunk_sl = 64
        for b0 in range(0, slices, chunk_sl):
            b1 = min(slices, b0 + chunk_sl)
            layers[b0:b1, 0] = prop.layer(fields[0, b0:b1])

        basis = _dct_basis(slices, n_modes=13)
        n_modes = basis.shape[0]
        k_weights = 1.0 / np.sqrt(1.0 + np.arange(n_modes, dtype=np.float64))

        step = 0.72
        fourier_step = 0.42
        back_q = np.empty((slices + 1, 1, 2 * n, n), dtype=np.complex128)
        back_v = np.empty((slices + 1, 1), dtype=np.float64)
        ch, sh = prop._ch, prop._sh

        def eval_lw(lay_arr):
            mid = slices // 2
            qr, vr = trial.copy(), np.zeros(1)
            for ti in range(mid):
                qr, lad = _fast_qr_positive(lay_arr[ti] @ qr)
                vr = vr + lad
            ql, vl = trial.copy(), np.zeros(1)
            for ti in range(slices - 1, mid - 1, -1):
                ql, lad = _fast_qr_positive(lay_arr[ti].conj().swapaxes(-1, -2) @ ql)
                vl = vl + lad
            _, la = np.linalg.slogdet(ql.conj().swapaxes(-1, -2) @ qr)
            return float(2.0 * (vl[0] + vr[0] + la[0]))

        # Pre-anneal temporal modes with 25 ultra-fast O(N^2) Fourier collective passes (< 8s even at N=100!)
        lw_curr = eval_lw(layers)
        for _ in range(25):
            for k in range(n_modes):
                phi = basis[k]
                ck_old = float(fields[0, :, z00] @ phi)
                sk_m = 0.45 if k == 0 else 0.65
                ck_new = math.sqrt(1.0 - sk_m * sk_m) * ck_old + sk_m * float(rng.standard_normal())
                dx_t = (ck_new - ck_old) * phi
                gt = alpha0 * dx_t
                eg, emg = np.exp(gt), np.exp(-gt)
                a00 = (ch * ch) * eg - (sh * sh) * emg
                a01 = (ch * sh) * (eg - emg)
                a11 = (ch * ch) * emg - (sh * sh) * eg
                prop_lay = np.empty_like(layers)
                prop_lay[:, 0, :n, :] = a00[:, None, None] * layers[:, 0, :n, :] + a01[:, None, None] * layers[:, 0, n:, :]
                prop_lay[:, 0, n:, :] = (-a01)[:, None, None] * layers[:, 0, :n, :] + a11[:, None, None] * layers[:, 0, n:, :]
                lw_new = eval_lw(prop_lay)
                if math.log(float(rng.random())) < (lw_new - lw_curr):
                    fields[0, :, z00] += dx_t
                    layers[:] = prop_lay
                    lw_curr = lw_new

        def do_sweep(sw_idx: int):
            nonlocal lw_curr, step, fourier_step
            qb, vb = trial.copy(), np.zeros(1)
            back_q[0], back_v[0] = qb, vb
            for idx in range(slices):
                qb, lad = _fast_qr_positive(layers[slices - 1 - idx].conj().swapaxes(-1, -2) @ qb)
                vb = vb + lad
                back_q[idx + 1], back_v[idx + 1] = qb, vb

            qc, vc = trial.copy(), np.zeros(1)
            _, la0 = np.linalg.slogdet(back_q[slices].conj().swapaxes(-1, -2) @ qc)
            lw_curr = float(2.0 * (back_v[slices, 0] + vc[0] + la0[0]))
            acc_cnt = 0
            s_keep = math.sqrt(1.0 - step * step)

            for b0 in range(0, slices, chunk_sl):
                b1 = min(slices, b0 + chunk_sl)
                m_len = b1 - b0
                noise_blk = rng.standard_normal((m_len, prop.n_fields))
                unif_blk = rng.random(m_len)
                prop_blk = s_keep * fields[0, b0:b1, :] + step * noise_blk
                cand_layers = prop.layer(prop_blk)
                for off in range(m_len):
                    t = b0 + off
                    new_l = cand_layers[off : off + 1]
                    qn, ladn = _fast_qr_positive(new_l @ qc)
                    vn = vc + ladn
                    ql_t, vl_t = back_q[slices - 1 - t], back_v[slices - 1 - t]
                    _, la_n = np.linalg.slogdet(ql_t.conj().swapaxes(-1, -2) @ qn)
                    lw_new = float(2.0 * (vl_t[0] + vn[0] + la_n[0]))
                    if math.log(float(unif_blk[off])) < (lw_new - lw_curr):
                        fields[0, t, :] = prop_blk[off]
                        layers[t] = new_l
                        qc, vc, lw_curr = qn, vn, lw_new
                        acc_cnt += 1
                    else:
                        qo, lado = _fast_qr_positive(layers[t] @ qc)
                        qc, vc = qo, vc + lado
                        _, la_o = np.linalg.slogdet(ql_t.conj().swapaxes(-1, -2) @ qc)
                        lw_curr = float(2.0 * (vl_t[0] + vc[0] + la_o[0]))

            # Global Z2 cluster reflection
            if float(rng.random()) < 0.5:
                fields[0, :, prop.n_fields_0 :] *= -1.0
                sub = layers.copy()
                layers[:, :, :n, :n] = sub[:, :, n:, n:]
                layers[:, :, :n, n:] = sub[:, :, n:, :n]
                layers[:, :, n:, :n] = sub[:, :, :n, n:]
                layers[:, :, n:, n:] = sub[:, :, :n, :n]

            # 4 zero-expm O(N^2) Fourier collective updates per sweep: k=0, k=1, plus 2 random higher Matsubara modes!
            f_acc = 0
            modes_to_hit = [0, 1, int(rng.integers(2, n_modes)), int(rng.integers(2, n_modes))]
            for k in modes_to_hit:
                phi = basis[k]
                ck_old = float(fields[0, :, z00] @ phi)
                rk = float(np.clip(fourier_step / k_weights[0] * (1.0 if k <= 1 else 1.25), 0.05, 0.92))
                ck_new = math.sqrt(1.0 - rk * rk) * ck_old + rk * float(rng.standard_normal())
                dx_t = (ck_new - ck_old) * phi
                gt = alpha0 * dx_t
                eg, emg = np.exp(gt), np.exp(-gt)
                a00 = (ch * ch) * eg - (sh * sh) * emg
                a01 = (ch * sh) * (eg - emg)
                a11 = (ch * ch) * emg - (sh * sh) * eg
                prop_lay = np.empty_like(layers)
                prop_lay[:, 0, :n, :] = a00[:, None, None] * layers[:, 0, :n, :] + a01[:, None, None] * layers[:, 0, n:, :]
                prop_lay[:, 0, n:, :] = (-a01)[:, None, None] * layers[:, 0, :n, :] + a11[:, None, None] * layers[:, 0, n:, :]
                lw_new = eval_lw(prop_lay)
                if math.log(float(rng.random())) < (lw_new - lw_curr):
                    fields[0, :, z00] += dx_t
                    layers[:] = prop_lay
                    lw_curr = lw_new
                    f_acc += 1

            sr = acc_cnt / float(slices)
            fr = f_acc / 4.0
            if sw_idx < warmup:
                gain = (sw_idx + 10.0) ** (-0.6)
                logit = math.log(step / (1.0 - step)) + gain * (sr - 0.55)
                step = float(np.clip(1.0 / (1.0 + math.exp(-logit)), 0.01, 0.96))
                logit_f = math.log(fourier_step / (1.0 - fourier_step)) + gain * (fr - 0.45)
                fourier_step = float(np.clip(1.0 / (1.0 + math.exp(-logit_f)), 0.03, 0.90))
            return sr, fr

        for sw in range(warmup):
            do_sweep(sw)

        n_meas = len(range(0, measure_sweeps, stride))
        b_len = max(1, n_meas // 3)
        p_sum = 0.0j
        cnt = 0.0
        m2_num = 0.0j
        m4_num = 0.0j
        cl_num = np.zeros(n, dtype=np.complex128)
        block_p = np.zeros(3, dtype=np.complex128)
        block_m2 = np.zeros(3, dtype=np.complex128)
        s_acc, f_acc_l = [], []
        worst_cond = 1.0
        mc = 0

        for sw in range(measure_sweeps):
            sa, fa = do_sweep(warmup + sw)
            s_acc.append(sa)
            f_acc_l.append(fa)
            if (sw % stride) == 0:
                mid = midpoint_state(layers, prop.trial)
                worst_cond = max(worst_cond, float(mid["max_condition"]))
                dens = mid["density"]
                ph = complex(mid["phase_2layer"][0])
                mag = bilinear_moments_2layer(prop.mag_z_layer, dens)
                cl_iso = isotropic_cl_from_density(prop, dens)[0]
                p_sum += ph
                cnt += 1.0
                m2_num += ph * complex(mag["m2"][0])
                m4_num += ph * complex(mag["m4"][0])
                cl_num += ph * cl_iso
                bi = min(2, mc // b_len)
                block_p[bi] += ph
                block_m2[bi] += ph * complex(mag["m2"][0])
                mc += 1

        return {
            "n": n,
            "h": h,
            "slices": slices,
            "chain_id": cid,
            "init_mode": init_mode,
            "p_re": float(p_sum.real),
            "p_im": float(p_sum.imag),
            "cnt": cnt,
            "m2_re": float(m2_num.real),
            "m2_im": float(m2_num.imag),
            "m4_re": float(m4_num.real),
            "m4_im": float(m4_num.imag),
            "cl_re": cl_num.real.tolist(),
            "cl_im": cl_num.imag.tolist(),
            "bp_re": block_p.real.tolist(),
            "bp_im": block_p.imag.tolist(),
            "bm2_re": block_m2.real.tolist(),
            "bm2_im": block_m2.imag.tolist(),
            "slice_acc": float(np.mean(s_acc)),
            "fourier_acc": float(np.mean(f_acc_l)),
            "max_cond": worst_cond,
        }


def build_fourier_manifest(root_seed: int = 20261211):
    # Focus on N = 9, 16, 25, 36, 49, 64, 81, 100 at h_c = 0.2130 (64 chains per N: 32 cold + 32 ordered)
    # Ordered largest-first so round-robin across 5 EPYC 9755 nodes puts ONLY 13 N=100 chains per node!
    budgets = {
        100: (1000, 75, 110),
        81:  (900,  80, 120),
        64:  (800,  85, 130),
        49:  (700,  90, 140),
        36:  (600,  95, 150),
        25:  (500, 100, 180),
        16:  (400, 110, 200),
        9:   (300, 120, 220),
    }
    tasks = []
    for n in sorted(budgets.keys(), reverse=True):
        sl, warm, meas = budgets[n]
        for cid in range(64):
            tasks.append({
                "global_idx": len(tasks),
                "n": n,
                "h": CRITICAL_H,
                "dt": 0.10,
                "slices": sl,
                "warmup": warm,
                "measure_sweeps": meas,
                "stride": 2,
                "chain_id": cid,
                "init_mode": "cold" if cid < 32 else "ordered",
                "root_seed": root_seed,
            })
    return tasks


def run_shard(num_shards: int, shard_id: int, workers: int, out_dir: Path):
    t0 = time.time()
    tdir = out_dir / "tasks"
    tdir.mkdir(parents=True, exist_ok=True)
    all_t = build_fourier_manifest()
    mine = [
        t for t in all_t[shard_id::num_shards]
        if not (tdir / f"ftask_{t['global_idx']:04d}.json").exists()
    ]
    print(f"[FOURIER SHARD {shard_id}/{num_shards}] pending={len(mine)} workers={workers}", flush=True)
    if not mine:
        return
    host, pid = socket.gethostname(), os.getpid()
    done = 0
    with ProcessPoolExecutor(max_workers=min(workers, len(mine))) as pool:
        futs = {pool.submit(run_one_fourier_chain, t): t["global_idx"] for t in mine}
        for fut in as_completed(futs):
            gidx = futs[fut]
            res = fut.result()
            fp = tdir / f"ftask_{gidx:04d}.json"
            tmp = tdir / f"ftask_{gidx:04d}.{host}.{pid}.tmp"
            tmp.write_text(json.dumps(res), encoding="utf-8")
            tmp.replace(fp)
            done += 1
            if done % 16 == 0 or done == len(mine):
                print(f"[FOURIER SHARD {shard_id} {time.time()-t0:6.1f}s] saved {done}/{len(mine)}", flush=True)


def analyze_fourier(out_dir: Path):
    tdir = out_dir / "tasks"
    all_t = build_fourier_manifest()
    by_n = {}
    for t in all_t:
        d = json.loads((tdir / f"ftask_{t['global_idx']:04d}.json").read_text(encoding="utf-8"))
        by_n.setdefault(d["n"], []).append(d)

    th_rad = np.deg2rad(THETA_FIT_DEG)

    def summarize_subset(chains, n_val):
        p = np.array([complex(c["p_re"], c["p_im"]) for c in chains])
        cnt = np.array([c["cnt"] for c in chains])
        m2 = np.array([complex(c["m2_re"], c["m2_im"]) for c in chains])
        m4 = np.array([complex(c["m4_re"], c["m4_im"]) for c in chains])
        cl = np.array([np.array(c["cl_re"]) + 1j * np.array(c["cl_im"]) for c in chains])
        bp = np.array([np.array(c["bp_re"]) + 1j * np.array(c["bp_im"]) for c in chains])
        bm2 = np.array([np.array(c["bm2_re"]) + 1j * np.array(c["bm2_im"]) for c in chains])

        tp, tc, tm2, tm4, tcl = np.sum(p), np.sum(cnt), np.sum(m2), np.sum(m4), np.sum(cl, axis=0)

        def ev(ps, ct, sm2, sm4, scl):
            sg = float((ps / ct).real)
            vm2 = float((sm2 / ps).real)
            vm4 = float((sm4 / ps).real)
            u4 = float(1.0 - vm4 / (3.0 * vm2 * vm2))
            cre = (scl / ps).real
            rz = float(1.0 - cre[1] / cre[0])
            dp = float(delta_sigma_proxy_from_cl(cre))
            dc = float(_chordal_delta_sigma_fit(cre, th_rad))
            rm2 = float(vm2 / (float(n_val) ** (2.0 - PAPER_DELTA_SIGMA)))
            return sg, vm2, u4, rm2, rz, dp, dc

        cen = ev(tp, tc, tm2, tm4, tcl)
        loos = np.array([ev(tp - p[k], tc - cnt[k], tm2 - m2[k], tm4 - m4[k], tcl - cl[k]) for k in range(len(chains))])
        ses = [float(jackknife_from_loo(loos[:, i])[1]) if np.isfinite(loos[:, i]).all() else float("nan") for i in range(loos.shape[1])]
        b_vals = [float((np.sum(bm2[:, b]) / np.sum(bp[:, b])).real / (float(n_val) ** (2.0 - PAPER_DELTA_SIGMA))) for b in range(3)]
        return {
            "n_chains": len(chains),
            "sign": cen[0], "sign_se": ses[0],
            "m2": cen[1], "m2_se": ses[1],
            "u4": cen[2], "u4_se": ses[2],
            "m2_rescaled": cen[3], "m2_rescaled_se": ses[3],
            "r_z": cen[4], "r_z_se": ses[4],
            "delta_proxy": cen[5], "delta_proxy_se": ses[5],
            "delta_chord": cen[6], "delta_chord_se": ses[6],
            "blocks_m2_rescaled": b_vals,
            "slice_acc": float(np.mean([c["slice_acc"] for c in chains])),
            "fourier_acc": float(np.mean([c["fourier_acc"] for c in chains])),
            "max_cond": float(max(c["max_cond"] for c in chains)),
        }

    per_n = []
    for n_val in sorted(by_n):
        all_c = sorted(by_n[n_val], key=lambda c: c["chain_id"])
        cold_c = [c for c in all_c if c["init_mode"] == "cold"]
        ord_c = [c for c in all_c if c["init_mode"] == "ordered"]
        s_all = summarize_subset(all_c, n_val)
        s_cold = summarize_subset(cold_c, n_val)
        s_ord = summarize_subset(ord_c, n_val)
        dz_two_sided = (s_ord["m2_rescaled"] - s_cold["m2_rescaled"]) / math.hypot(
            s_ord["m2_rescaled_se"], s_cold["m2_rescaled_se"]
        )
        row = {
            "n": n_val,
            "R": math.sqrt(n_val),
            "inv_sqrt_n": 1.0 / math.sqrt(n_val),
            "beta": 0.10 * all_c[0]["slices"],
            "combined": s_all,
            "cold_start": s_cold,
            "ordered_start": s_ord,
            "two_sided_m2_z": float(dz_two_sided),
        }
        per_n.append(row)
        print(
            f"N={n_val:3d}: All m2/N^1.482={s_all['m2_rescaled']:.4f}+-{s_all['m2_rescaled_se']:.4f} "
            f"(Cold={s_cold['m2_rescaled']:.4f} vs Ord={s_ord['m2_rescaled']:.4f}, dz={dz_two_sided:+.2f}) | "
            f"U4={s_all['u4']:.4f}+-{s_all['u4_se']:.4f} | B1..B3={[round(x,3) for x in s_all['blocks_m2_rescaled']]}",
            flush=True,
        )

    # Power-law fits <M^2>(N) ~ A * N^{2 - Delta_sigma} across N >= 9, N >= 16, N >= 25 up to N = 100!
    fits = {}
    for n_min in (9, 16, 25, 36):
        sub = [r for r in per_n if r["n"] >= n_min]
        ln_n = np.log([r["n"] for r in sub])
        ln_y = np.log([r["combined"]["m2"] for r in sub])
        w = np.array([(r["combined"]["m2"] / r["combined"]["m2_se"]) ** 2 for r in sub])
        a_m = np.column_stack([np.ones_like(ln_n), ln_n])
        cov = np.linalg.inv(a_m.T @ (a_m * w[:, None]))
        beta = cov @ ((a_m * w[:, None]).T @ ln_y)
        chi2 = float(np.sum(((ln_y - a_m @ beta) * np.sqrt(w)) ** 2) / max(1, len(sub) - 2))
        ds = float(2.0 - beta[1])
        ds_se = float(math.sqrt(cov[1, 1] * max(1.0, chi2)))
        fits[f"N_{n_min}_to_100"] = {
            "n_values": [r["n"] for r in sub],
            "delta_sigma": ds,
            "delta_sigma_se": ds_se,
            "eta_phi": float(2.0 * ds - 1.0),
            "eta_phi_se": float(2.0 * ds_se),
            "chi2_dof": chi2,
        }
        print(f"[FIT N={n_min}..100] Delta_sigma = {ds:.4f} +- {ds_se:.4f} (chi2/dof={chi2:.2f})", flush=True)

    rep = {
        "h": CRITICAL_H,
        "per_n": per_n,
        "powerlaw_fits_to_N100": fits,
    }
    out_p = out_dir / "fourier_critical_N100_report.json"
    out_p.write_text(json.dumps(rep, indent=2), encoding="utf-8")
    print(f"Saved -> {out_p}", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mode", choices=("shard", "analyze"), required=True)
    p.add_argument("--num-shards", type=int, default=5)
    p.add_argument("--shard-id", type=int, default=0)
    p.add_argument("--workers", type=int, default=104)
    p.add_argument(
        "--out-dir",
        type=Path,
        default=Path("fuzzy_ising_3d_v2/results/fourier_critical_n100"),
    )
    a = p.parse_args()
    if a.mode == "shard":
        run_shard(a.num_shards, a.shard_id, a.workers, a.out_dir)
    else:
        analyze_fourier(a.out_dir)


if __name__ == "__main__":
    main()
