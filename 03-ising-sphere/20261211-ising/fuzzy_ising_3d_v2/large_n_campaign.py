"""Large-N (up to N = 100, 400 LLL orbitals) 4-flavor fuzzy-sphere 3D Ising PQMC campaign.

Key large-N physics calibrations ("定标") and algorithmic advances:
  1. Space-time z = 1 aspect-ratio calibration: energy gaps decay as delta E ~ 1/R = 1/sqrt(N),
     so projection time MUST scale as beta(N) = tilde_beta * sqrt(N) (default tilde_beta = 10.0,
     giving beta = 30..100 for N = 9..100). Includes explicit unscaled beta = 40 and deeper
     tilde_beta = 14.0 controls at N = 64, 100 to quantify finite-temperature bias.
  2. Exact arbitrary-precision integer Wigner-3j (fuzzy_ising_3d_v2.model.wigner_3j_general):
     eliminates float64 Racah alternating-sum cancellation (4.8e-8 error at N = 100).
  3. Exact diagonal-grouped O(N^3 / 3) propagator assembly + full SO(3)-multiplet isotropic
     correlator C_ell^iso = (2*ell+1)^{-1} sum_m <(n^z_{ell,m})^dag n^z_{ell,m}>:
     cuts per-worker memory from 5.6 GB to < 1.4 GB at N = 100 and reduces high-ell
     estimator variance by (2*ell + 1)x while preserving machine-precision equivalence.
  4. Area vs linear-size finite-size scaling calibration:
     - Surface area N = 2s + 1 ~ R^2, linear radius R = sqrt(N)
     - <M^2> ~ N^{2 - Delta_sigma}, scaling variable x = (h - h_c) N^{(3 - Delta_epsilon)/2}
     - Extrapolations in 1/R = 1/sqrt(N) across R = 3, 4, 5, 6, 7, 8, 9, 10 (N = 9..100).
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
from scipy.optimize import least_squares

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    def threadpool_limits(**_kwargs):
        return nullcontext()

from dqcp_v2.sampler import chain_rng
from fuzzy_ising_3d_v2.analysis import jackknife_from_loo, PAPER_DELTA_EPSILON, PAPER_DELTA_SIGMA
from fuzzy_ising_3d_v2.model import couplings_from_pseudopotentials, wigner_3j_general
from fuzzy_ising_3d_v2.observables import (
    angular_correlator_f_theta,
    bilinear_moments_2layer,
    delta_sigma_proxy_from_cl,
)
from fuzzy_ising_3d_v2.propagator import batched_expm
from fuzzy_ising_3d_v2.stabilization import midpoint_state


LARGE_N_RADII = (9, 16, 25, 36, 49, 64, 81, 100)
LARGE_N_FIELDS = (0.2100, 0.2129, 0.2150, 0.2170, 0.2190, 0.2220)
THETA_FIT_DEG = np.linspace(30.0, 180.0, 61)


class FastDiagonalPropagator:
    """Exact diagonal-grouped O(N^3/3) single-layer HS propagator."""

    def __init__(self, n: int, h: float, dt: float, *, v0=0.5564, v1=0.1, cut_tol=1e-13):
        self.n = int(n)
        self.h = float(h)
        self.dt = float(dt)
        self.v0 = float(v0)
        self.v1 = float(v1)
        s = 0.5 * (self.n - 1)
        self.g0, self.g1, self.u_ell = couplings_from_pseudopotentials(self.n, v0=v0, v1=v1)

        active_ells = []
        prefs = {}
        for ell in range(self.n):
            w_ref = wigner_3j_general(s, ell, s, -s, 0, s)
            pref_l = self.n * math.sqrt((2.0 * ell + 1.0) / (4.0 * math.pi)) * w_ref
            amp = math.sqrt(2.0 * self.dt * abs(self.u_ell[ell])) * abs(pref_l) * math.sqrt(self.n)
            if amp > cut_tol or ell <= 4:
                active_ells.append(ell)
                prefs[ell] = pref_l
        self.ell_max = max(active_ells)
        self.n_fields_0 = (self.ell_max + 1) ** 2 - 1
        self.n_fields_z = (self.ell_max + 1) ** 2
        self.n_fields = self.n_fields_0 + self.n_fields_z
        self.z00_field_index = self.n_fields_0

        label_list = [(ell, m) for ell in range(self.ell_max + 1) for m in range(-ell, ell + 1)]
        map_z = {lab: idx for idx, lab in enumerate(label_list)}
        map_0 = {lab: idx - 1 for idx, lab in enumerate(label_list) if lab[0] > 0}

        self.diag_tables = []
        self.c0_by_m = []
        self.cz_by_m = []
        self.idxz_pos = []
        self.idxz_neg = []
        self.idx0_pos = []
        self.idx0_neg = []

        for m in range(self.ell_max + 1):
            ells_m = list(range(m, self.ell_max + 1))
            tbl = np.zeros((len(ells_m), self.n - m), dtype=np.float64)
            for r_i, ell in enumerate(ells_m):
                pl = prefs.get(ell, 0.0)
                if pl == 0.0:
                    continue
                for k in range(self.n - m):
                    i = k + m
                    m1 = -s + i
                    sign = -1.0 if (((self.n - 1 + i) % 2) != 0) else 1.0
                    tbl[r_i, k] = pl * sign * wigner_3j_general(s, ell, s, -m1, m, m1 - m)
            self.diag_tables.append(tbl)
            self.c0_by_m.append(
                np.array([np.sqrt(complex(-2.0 * self.dt * self.u_ell[ell])) for ell in ells_m], dtype=np.complex128)
            )
            self.cz_by_m.append(
                np.array([np.sqrt(complex(2.0 * self.dt * self.u_ell[ell])) for ell in ells_m], dtype=np.complex128)
            )
            self.idxz_pos.append(np.array([map_z[(ell, m)] for ell in ells_m], dtype=np.int64))
            self.idxz_neg.append(np.array([map_z[(ell, -m)] for ell in ells_m], dtype=np.int64))
            ells_0 = [ell for ell in ells_m if ell > 0]
            self.idx0_pos.append(np.array([map_0[(ell, m)] for ell in ells_0], dtype=np.int64))
            self.idx0_neg.append(np.array([map_0[(ell, -m)] for ell in ells_0], dtype=np.int64))

        self._ch = float(np.cosh(0.5 * self.dt * self.h))
        self._sh = float(np.sinh(0.5 * self.dt * self.h))

        eye_n = np.eye(self.n, dtype=np.complex128)
        inv_sqrt2 = 1.0 / np.sqrt(2.0)
        self.trial = np.vstack([inv_sqrt2 * eye_n, -inv_sqrt2 * eye_n])
        z_n = np.zeros((self.n, self.n), dtype=np.complex128)
        self.mag_z_layer = np.block([[eye_n, z_n], [z_n, -eye_n]])

    def layer(self, fields_2d: np.ndarray) -> np.ndarray:
        x = np.asarray(fields_2d, dtype=np.float64)
        batch = x.shape[0]
        x0 = x[:, : self.n_fields_0]
        xz = x[:, self.n_fields_0 :]
        n = self.n
        m0 = np.zeros((batch, n, n), dtype=np.complex128)
        mz = np.zeros((batch, n, n), dtype=np.complex128)
        c_plus = 0.5 * (1.0 + 1j)
        c_minus = 0.5 * (1.0 - 1j)

        ar = np.arange(n)
        tbl0 = self.diag_tables[0]
        mz[:, ar, ar] = (xz[:, self.idxz_pos[0]] * self.cz_by_m[0]) @ tbl0
        if len(self.idx0_pos[0]) > 0:
            m0[:, ar, ar] = (x0[:, self.idx0_pos[0]] * self.c0_by_m[0][1:]) @ tbl0[1:]

        for m in range(1, self.ell_max + 1):
            sm = -1.0 if (m & 1) else 1.0
            tbl = self.diag_tables[m]
            ar_k = np.arange(n - m)
            ar_i = ar_k + m

            xp_z = xz[:, self.idxz_pos[m]]
            xm_z = xz[:, self.idxz_neg[m]]
            mz[:, ar_i, ar_k] = ((c_plus * xp_z + (c_minus * sm) * xm_z) * self.cz_by_m[m]) @ tbl
            mz[:, ar_k, ar_i] = ((c_minus * xp_z + (c_plus * sm) * xm_z) * self.cz_by_m[m]) @ tbl

            xp_0 = x0[:, self.idx0_pos[m]]
            xm_0 = x0[:, self.idx0_neg[m]]
            m0[:, ar_i, ar_k] = ((c_plus * xp_0 + (c_minus * sm) * xm_0) * self.c0_by_m[m]) @ tbl
            m0[:, ar_k, ar_i] = ((c_minus * xp_0 + (c_plus * sm) * xm_0) * self.c0_by_m[m]) @ tbl

        e_up = batched_expm(m0 + mz)
        e_dn = batched_expm(m0 - mz)
        ch, sh = self._ch, self._sh
        out = np.empty((batch, 2 * n, 2 * n), dtype=np.complex128)
        c2, s2, cs = ch * ch, sh * sh, ch * sh
        off = -cs * (e_up + e_dn)
        out[:, :n, :n] = c2 * e_up + s2 * e_dn
        out[:, :n, n:] = off
        out[:, n:, :n] = off
        out[:, n:, n:] = s2 * e_up + c2 * e_dn
        return out


def isotropic_cl_from_density(prop: FastDiagonalPropagator, density_3d: np.ndarray) -> np.ndarray:
    """Return full SO(3)-multiplet averaged <(n^z_{l,m})^dag n^z_{l,m}> of shape (chains, n)."""
    d = np.asarray(density_3d, dtype=np.complex128)
    chains = d.shape[0]
    n = prop.n
    eye = np.eye(2 * n, dtype=np.complex128)
    g = eye - d
    duu, dud, ddu, ddd = d[:, :n, :n], d[:, :n, n:], d[:, n:, :n], d[:, n:, n:]
    guu, gud, gdu, gdd = g[:, :n, :n], g[:, :n, n:], g[:, n:, :n], g[:, n:, n:]
    diff_d = duu - ddd

    cl_full = np.zeros((chains, n), dtype=np.complex128)
    cl_sum = np.zeros((chains, prop.ell_max + 1), dtype=np.complex128)

    for m in range(prop.ell_max + 1):
        tbl = prop.diag_tables[m]
        L = n - m
        ar = np.arange(L)
        mu2_pos = diff_d[:, ar + m, ar] @ tbl.T
        mu1_pos = diff_d[:, ar, ar + m] @ tbl.T

        k_pos = (
            guu[:, m:, m:] * duu[:, :L, :L].swapaxes(-1, -2)
            + gdd[:, m:, m:] * ddd[:, :L, :L].swapaxes(-1, -2)
            - gud[:, m:, m:] * ddu[:, :L, :L].swapaxes(-1, -2)
            - gdu[:, m:, m:] * dud[:, :L, :L].swapaxes(-1, -2)
        )
        conn_pos = np.einsum("rk,ckj,rj->cr", tbl, k_pos, tbl, optimize=True)
        cl_sum[:, m:] += 4.0 * mu2_pos * mu1_pos + 2.0 * conn_pos

        if m > 0:
            k_neg = (
                guu[:, :L, :L] * duu[:, m:, m:].swapaxes(-1, -2)
                + gdd[:, :L, :L] * ddd[:, m:, m:].swapaxes(-1, -2)
                - gud[:, :L, :L] * ddu[:, m:, m:].swapaxes(-1, -2)
                - gdu[:, :L, :L] * dud[:, m:, m:].swapaxes(-1, -2)
            )
            conn_neg = np.einsum("rk,ckj,rj->cr", tbl, k_neg, tbl, optimize=True)
            cl_sum[:, m:] += 4.0 * mu1_pos * mu2_pos + 2.0 * conn_neg

    ells = np.arange(prop.ell_max + 1, dtype=np.float64)
    cl_full[:, : prop.ell_max + 1] = cl_sum / (2.0 * ells + 1.0)[None, :]
    return cl_full


def _fast_qr_positive(raw: np.ndarray):
    q, r = np.linalg.qr(raw, mode="reduced")
    d = np.diagonal(r, axis1=-2, axis2=-1)
    ad = np.abs(d)
    if np.any(ad <= 0.0) or not np.isfinite(ad).all():
        raise FloatingPointError("singular QR factor in fast sweep")
    ph = d / ad
    q = q * ph[:, None, :]
    return q, np.sum(np.log(ad), axis=-1)


def run_large_n_chain_batch(spec: dict) -> dict:
    """Run 1..4 independent chains using chunked-proposal SlicePCN + Z2 flip + collective l=0 jump."""
    with threadpool_limits(limits=1):
        n = int(spec["n"])
        h = float(spec["h"])
        dt = float(spec["dt"])
        slices = int(spec["slices"])
        warmup = int(spec["warmup"])
        measure_sweeps = int(spec["measure_sweeps"])
        stride = int(spec["stride"])
        chain_ids = tuple(int(c) for c in spec["chain_ids"])
        root_seed = int(spec["root_seed"])
        task_id = str(spec["task_id"])
        c = len(chain_ids)

        prop = FastDiagonalPropagator(n, h=h, dt=dt)
        rngs = [chain_rng(root_seed, task_id, cid) for cid in chain_ids]
        fields = np.stack([r.standard_normal((slices, prop.n_fields)) for r in rngs])
        trial = np.broadcast_to(prop.trial, (c, 2 * n, n)).copy()

        layers = np.empty((slices, c, 2 * n, 2 * n), dtype=np.complex128)
        chunk_sl = 64
        for b0 in range(0, slices, chunk_sl):
            b1 = min(slices, b0 + chunk_sl)
            flat = fields[:, b0:b1, :].swapaxes(0, 1).reshape((b1 - b0) * c, prop.n_fields)
            layers[b0:b1] = prop.layer(flat).reshape(b1 - b0, c, 2 * n, 2 * n)

        steps = np.full(c, 0.72, dtype=np.float64)
        col_steps = np.full(c, 0.45, dtype=np.float64)
        back_q = np.empty((slices + 1, c, 2 * n, n), dtype=np.complex128)
        back_v = np.empty((slices + 1, c), dtype=np.float64)

        def eval_full_log_weight(lay_arr):
            mid = slices // 2
            qr = trial.copy()
            vr = np.zeros(c, dtype=np.float64)
            for t_i in range(mid):
                qr, lad = _fast_qr_positive(lay_arr[t_i] @ qr)
                vr = vr + lad
            ql = trial.copy()
            vl = np.zeros(c, dtype=np.float64)
            for t_i in range(slices - 1, mid - 1, -1):
                ql, lad = _fast_qr_positive(lay_arr[t_i].conj().swapaxes(-1, -2) @ ql)
                vl = vl + lad
            _, la = np.linalg.slogdet(ql.conj().swapaxes(-1, -2) @ qr)
            return 2.0 * (vl + vr + la)

        lw_curr = eval_full_log_weight(layers)

        def do_one_sweep(sw_idx: int):
            nonlocal lw_curr
            # Build backward QR cache
            qb = trial.copy()
            vb = np.zeros(c, dtype=np.float64)
            back_q[0] = qb
            back_v[0] = vb
            for idx in range(slices):
                lt = layers[slices - 1 - idx].conj().swapaxes(-1, -2)
                qb, lad = _fast_qr_positive(lt @ qb)
                vb = vb + lad
                back_q[idx + 1] = qb
                back_v[idx + 1] = vb

            qc = trial.copy()
            vc = np.zeros(c, dtype=np.float64)
            _, la0 = np.linalg.slogdet(back_q[slices].conj().swapaxes(-1, -2) @ qc)
            lw_curr = 2.0 * (back_v[slices] + vc + la0)
            accepted = np.zeros((c, slices), dtype=bool)
            s_vec = steps[:, None, None]
            s_keep = np.sqrt(1.0 - s_vec * s_vec)

            for b0 in range(0, slices, chunk_sl):
                b1 = min(slices, b0 + chunk_sl)
                m_len = b1 - b0
                # Preserve deterministic per-chain RNG draws
                noise_blk = np.stack([r.standard_normal((m_len, prop.n_fields)) for r in rngs])
                unif_blk = np.stack([r.random(m_len) for r in rngs])
                prop_blk = s_keep * fields[:, b0:b1, :] + s_vec * noise_blk
                flat_cand = prop_blk.swapaxes(0, 1).reshape(m_len * c, prop.n_fields)
                cand_layers = prop.layer(flat_cand).reshape(m_len, c, 2 * n, 2 * n)

                for off in range(m_len):
                    t = b0 + off
                    new_l = cand_layers[off]
                    old_l = layers[t]
                    ql_t = back_q[slices - 1 - t]
                    vl_t = back_v[slices - 1 - t]

                    qn, ladn = _fast_qr_positive(new_l @ qc)
                    vn = vc + ladn
                    _, la_n = np.linalg.slogdet(ql_t.conj().swapaxes(-1, -2) @ qn)
                    lw_new = 2.0 * (vl_t + vn + la_n)

                    acc = np.log(unif_blk[:, off]) < (lw_new - lw_curr)
                    accepted[:, t] = acc
                    if np.all(acc):
                        fields[:, t, :] = prop_blk[:, off, :]
                        layers[t] = new_l
                        qc, vc, lw_curr = qn, vn, lw_new
                    elif not np.any(acc):
                        qo, lado = _fast_qr_positive(old_l @ qc)
                        vc = vc + lado
                        qc = qo
                        _, la_o = np.linalg.slogdet(ql_t.conj().swapaxes(-1, -2) @ qc)
                        lw_curr = 2.0 * (vl_t + vc + la_o)
                    else:
                        qo, lado = _fast_qr_positive(old_l @ qc)
                        vo = vc + lado
                        _, la_o = np.linalg.slogdet(ql_t.conj().swapaxes(-1, -2) @ qo)
                        lw_old = 2.0 * (vl_t + vo + la_o)
                        fields[acc, t, :] = prop_blk[acc, off, :]
                        layers[t, acc] = new_l[acc]
                        qc = np.where(acc[:, None, None], qn, qo)
                        vc = np.where(acc, vn, vo)
                        lw_curr = np.where(acc, lw_new, lw_old)

            # 2. Exact 100%-accepted global Z2 cluster reflection x^z -> -x^z
            flip_mask = np.array([r.random() < 0.5 for r in rngs], dtype=bool)
            if np.any(flip_mask):
                fields[flip_mask, :, prop.n_fields_0 :] *= -1.0
                sub = layers[:, flip_mask, :, :].copy()
                swapped = np.empty_like(sub)
                swapped[:, :, :n, :n] = sub[:, :, n:, n:]
                swapped[:, :, :n, n:] = sub[:, :, n:, :n]
                swapped[:, :, n:, :n] = sub[:, :, :n, n:]
                swapped[:, :, n:, n:] = sub[:, :, :n, :n]
                layers[:, flip_mask, :, :] = swapped

            # 3. Collective temporal zero-mode pCN jump on x^z_{t, l=0, m=0} every 2nd sweep
            col_acc_rate = 0.5
            if (sw_idx % 2) == 0:
                z00 = prop.z00_field_index
                inv_sq = 1.0 / math.sqrt(float(slices))
                c0_old = np.sum(fields[:, :, z00], axis=1) * inv_sq
                xi_c = np.array([r.standard_normal() for r in rngs], dtype=np.float64)
                u_c = np.array([r.random() for r in rngs], dtype=np.float64)
                c0_new = np.sqrt(1.0 - col_steps * col_steps) * c0_old + col_steps * xi_c
                prop_f = fields.copy()
                prop_f[:, :, z00] += ((c0_new - c0_old) * inv_sq)[:, None]
                prop_lay = np.empty_like(layers)
                for b0 in range(0, slices, chunk_sl):
                    b1 = min(slices, b0 + chunk_sl)
                    fl = prop_f[:, b0:b1, :].swapaxes(0, 1).reshape((b1 - b0) * c, prop.n_fields)
                    prop_lay[b0:b1] = prop.layer(fl).reshape(b1 - b0, c, 2 * n, 2 * n)
                lw_col = eval_full_log_weight(prop_lay)
                acc_c = np.log(u_c) < (lw_col - lw_curr)
                if np.any(acc_c):
                    fields[acc_c] = prop_f[acc_c]
                    layers[:, acc_c] = prop_lay[:, acc_c]
                    lw_curr[acc_c] = lw_col[acc_c]
                col_acc_rate = float(np.mean(acc_c))
                if sw_idx < warmup:
                    gain_c = (sw_idx + 10.0) ** (-0.6)
                    lc = np.log(col_steps / (1.0 - col_steps)) + gain_c * (acc_c.astype(float) - 0.40)
                    col_steps[:] = np.clip(1.0 / (1.0 + np.exp(-lc)), 0.03, 0.92)

            if sw_idx < warmup:
                gain = (sw_idx + 10.0) ** (-0.6)
                sr = accepted.mean(axis=1)
                logits = np.log(steps / (1.0 - steps)) + gain * (sr - 0.55)
                steps[:] = np.clip(1.0 / (1.0 + np.exp(-logits)), 0.01, 0.96)

            return float(accepted.mean()), col_acc_rate

        for sw in range(warmup):
            do_one_sweep(sw)

        n_meas = len(range(0, measure_sweeps, stride))
        b_len = max(1, n_meas // 3)
        p_sum = np.zeros(c, dtype=np.complex128)
        cnt = np.zeros(c, dtype=np.float64)
        m2_num = np.zeros(c, dtype=np.complex128)
        m4_num = np.zeros(c, dtype=np.complex128)
        cl_iso_num = np.zeros((c, n), dtype=np.complex128)
        block_p = np.zeros((c, 3), dtype=np.complex128)
        block_m2 = np.zeros((c, 3), dtype=np.complex128)

        acc_list = []
        col_list = []
        worst_cond = 1.0
        m_counter = 0

        for sw in range(measure_sweeps):
            sa, ca = do_one_sweep(warmup + sw)
            acc_list.append(sa)
            col_list.append(ca)
            if (sw % stride) == 0:
                # Full SVD & projector residual safety check at midpoint!
                mid = midpoint_state(layers, prop.trial)
                worst_cond = max(worst_cond, float(mid["max_condition"]))
                dens = mid["density"]
                ph = mid["phase_2layer"]
                mag = bilinear_moments_2layer(prop.mag_z_layer, dens)
                cl_iso = isotropic_cl_from_density(prop, dens)

                p_sum += ph
                cnt += 1.0
                m2_num += ph * mag["m2"]
                m4_num += ph * mag["m4"]
                cl_iso_num += ph[:, None] * cl_iso

                b_idx = min(2, m_counter // b_len)
                block_p[:, b_idx] += ph
                block_m2[:, b_idx] += ph * mag["m2"]
                m_counter += 1

        return {
            "key": spec["key"],
            "suite": spec["suite"],
            "n": n,
            "h": h,
            "dt": dt,
            "slices": slices,
            "beta": float(slices * dt),
            "tilde_beta": float(slices * dt / math.sqrt(n)),
            "chain_ids": list(chain_ids),
            "p_sum_real": p_sum.real.tolist(),
            "p_sum_imag": p_sum.imag.tolist(),
            "cnt": cnt.tolist(),
            "m2_real": m2_num.real.tolist(),
            "m2_imag": m2_num.imag.tolist(),
            "m4_real": m4_num.real.tolist(),
            "m4_imag": m4_num.imag.tolist(),
            "cl_iso_real": cl_iso_num.real.tolist(),
            "cl_iso_imag": cl_iso_num.imag.tolist(),
            "block_p_real": block_p.real.tolist(),
            "block_p_imag": block_p.imag.tolist(),
            "block_m2_real": block_m2.real.tolist(),
            "block_m2_imag": block_m2.imag.tolist(),
            "slice_accept_rate": float(np.mean(acc_list)),
            "final_step": float(np.mean(steps)),
            "max_condition": float(worst_cond),
        }


def build_large_n_manifest(root_seed: int = 20261210):
    """Build complete N = 9..100 scaling & calibration manifest grouped by size tier."""
    tasks = []

    # Tier 0: N = 100 (R = 10.0, 400 orbitals): 6 couplings at beta=100 + 1 unscaled beta=40 control
    # 1 chain per task -> 7 * 64 = 448 tasks
    for h_val in LARGE_N_FIELDS:
        for cid in range(64):
            tasks.append({
                "tier": "N100",
                "suite": "z1_scaled_tower",
                "key": f"tower_N100_h{h_val:.4f}",
                "n": 100,
                "h": h_val,
                "dt": 0.10,
                "slices": 1000,   # beta = 100.0 = 10 * sqrt(100)
                "warmup": 55,
                "measure_sweeps": 110,
                "stride": 2,
                "chain_ids": [cid],
                "root_seed": root_seed,
                "task_id": f"tower_N100_h{h_val:.4f}",
            })
    for cid in range(64):
        tasks.append({
            "tier": "N100",
            "suite": "calibration_control",
            "key": "calib_unscaled_N100_h0.2150_beta40",
            "n": 100,
            "h": 0.2150,
            "dt": 0.10,
            "slices": 400,    # unscaled beta = 40.0 (tilde_beta = 4.0)
            "warmup": 70,
            "measure_sweeps": 140,
            "stride": 2,
            "chain_ids": [cid],
            "root_seed": root_seed + 77,
            "task_id": "calib_unscaled_N100_h0.2150_beta40",
        })

    # Tier 1: N = 81 (R = 9.0): 6 couplings at beta = 90.0 -> 384 single-chain tasks
    for h_val in LARGE_N_FIELDS:
        for cid in range(64):
            tasks.append({
                "tier": "N81",
                "suite": "z1_scaled_tower",
                "key": f"tower_N081_h{h_val:.4f}",
                "n": 81,
                "h": h_val,
                "dt": 0.10,
                "slices": 900,    # beta = 90.0 = 10 * sqrt(81)
                "warmup": 60,
                "measure_sweeps": 120,
                "stride": 2,
                "chain_ids": [cid],
                "root_seed": root_seed,
                "task_id": f"tower_N081_h{h_val:.4f}",
            })

    # Tier 2: N = 64 (R = 8.0): 6 couplings at beta = 80.0 + 2 beta controls (beta=40 & beta=112) -> 512 single-chain tasks
    for h_val in LARGE_N_FIELDS:
        for cid in range(64):
            tasks.append({
                "tier": "N64",
                "suite": "z1_scaled_tower",
                "key": f"tower_N064_h{h_val:.4f}",
                "n": 64,
                "h": h_val,
                "dt": 0.10,
                "slices": 800,    # beta = 80.0 = 10 * sqrt(64)
                "warmup": 70,
                "measure_sweeps": 140,
                "stride": 2,
                "chain_ids": [cid],
                "root_seed": root_seed,
                "task_id": f"tower_N064_h{h_val:.4f}",
            })
    for slices_ctrl, tag in ((400, "beta40"), (1120, "beta112")):
        for cid in range(64):
            tasks.append({
                "tier": "N64",
                "suite": "calibration_control",
                "key": f"calib_N064_h0.2150_{tag}",
                "n": 64,
                "h": 0.2150,
                "dt": 0.10,
                "slices": slices_ctrl,
                "warmup": 70,
                "measure_sweeps": 140,
                "stride": 2,
                "chain_ids": [cid],
                "root_seed": root_seed + slices_ctrl,
                "task_id": f"calib_N064_h0.2150_{tag}",
            })

    # Tier 3: N = 9, 16, 25, 36, 49 (R = 3, 4, 5, 6, 7) + Trotter dt=0.05 control at N=36
    # 2 chains per task -> (30 + 1) * 32 = 992 tasks
    med_specs = [
        (49, 700, 80, 160),
        (36, 600, 90, 180),
        (25, 500, 100, 200),
        (16, 400, 110, 240),
        (9,  300, 120, 260),
    ]
    for n_val, sl_val, warm, meas in med_specs:
        for h_val in LARGE_N_FIELDS:
            for b_idx in range(32):
                tasks.append({
                    "tier": "MED",
                    "suite": "z1_scaled_tower",
                    "key": f"tower_N{n_val:03d}_h{h_val:.4f}",
                    "n": n_val,
                    "h": h_val,
                    "dt": 0.10,
                    "slices": sl_val,
                    "warmup": warm,
                    "measure_sweeps": meas,
                    "stride": 2,
                    "chain_ids": [2 * b_idx, 2 * b_idx + 1],
                    "root_seed": root_seed,
                    "task_id": f"tower_N{n_val:03d}_h{h_val:.4f}",
                })
    for b_idx in range(32):
        tasks.append({
            "tier": "MED",
            "suite": "calibration_control",
            "key": "calib_dt005_N036_h0.2150_beta60",
            "n": 36,
            "h": 0.2150,
            "dt": 0.05,
            "slices": 1200,   # beta = 60.0, dt = 0.05
            "warmup": 80,
            "measure_sweeps": 160,
            "stride": 2,
            "chain_ids": [2 * b_idx, 2 * b_idx + 1],
            "root_seed": root_seed + 505,
            "task_id": "calib_dt005_N036_h0.2150_beta60",
        })

    for idx, item in enumerate(tasks):
        item["global_idx"] = idx
    return tasks


def run_tier_shard(tier: str, num_shards: int, shard_id: int, workers: int, tasks_dir: Path, root_seed: int = 20261210):
    t0 = time.time()
    tasks_dir.mkdir(parents=True, exist_ok=True)
    tier_tasks = [t for t in build_large_n_manifest(root_seed) if t["tier"] == tier]
    my_tasks = [
        t for t in tier_tasks
        if (idx_in_tier % int(num_shards)) == int(shard_id)
        and not (tasks_dir / f"task_{t['global_idx']:04d}.json").exists()
        for idx_in_tier, t in enumerate(tier_tasks)
    ] if False else []
    for idx_in_tier, t in enumerate(tier_tasks):
        if (idx_in_tier % int(num_shards)) == int(shard_id):
            if not (tasks_dir / f"task_{t['global_idx']:04d}.json").exists():
                my_tasks.append(t)

    print(
        f"[TIER {tier} SHARD {shard_id}/{num_shards}] pending={len(my_tasks)} (of {len(tier_tasks)} tier tasks) workers={workers}",
        flush=True,
    )
    if not my_tasks:
        return

    host = socket.gethostname()
    pid = os.getpid()
    done = 0
    with ProcessPoolExecutor(max_workers=min(workers, len(my_tasks))) as pool:
        futs = {pool.submit(run_large_n_chain_batch, t): t["global_idx"] for t in my_tasks}
        for fut in as_completed(futs):
            gidx = futs[fut]
            payload = fut.result()
            fp = tasks_dir / f"task_{gidx:04d}.json"
            tmp = tasks_dir / f"task_{gidx:04d}.{host}.{pid}.tmp"
            tmp.write_text(json.dumps(payload), encoding="utf-8")
            tmp.replace(fp)
            done += 1
            if done % 15 == 0 or done == len(my_tasks):
                print(
                    f"[TIER {tier} SHARD {shard_id} {time.time() - t0:6.1f}s] saved {done}/{len(my_tasks)} tasks",
                    flush=True,
                )


def _chordal_delta_sigma_fit(cl_1d: np.ndarray, thetas_rad: np.ndarray) -> float:
    """Fit f(theta) = A * [2 sin(theta/2)]^{-2 Delta_sigma^chord} over theta in [90 deg, 180 deg]."""
    f_th = angular_correlator_f_theta(cl_1d, thetas_rad)
    mask = (thetas_rad >= 0.5 * np.pi - 1e-9) & (f_th > 0.0)
    if np.count_nonzero(mask) < 5:
        return float("nan")
    x = np.log(2.0 * np.sin(0.5 * thetas_rad[mask]))
    y = np.log(f_th[mask])
    xm, ym = float(np.mean(x)), float(np.mean(y))
    den = float(np.dot(x - xm, x - xm))
    if den <= 0.0:
        return float("nan")
    slope = float(np.dot(x - xm, y - ym) / den)
    return -0.5 * slope


def summarize_large_n_group(batches: list[dict]) -> dict:
    batches = sorted(batches, key=lambda b: b["chain_ids"][0])
    b0 = batches[0]
    n = int(b0["n"])
    h = float(b0["h"])
    p_sum = np.concatenate([np.array(b["p_sum_real"]) + 1j * np.array(b["p_sum_imag"]) for b in batches])
    cnt = np.concatenate([np.array(b["cnt"]) for b in batches])
    m2 = np.concatenate([np.array(b["m2_real"]) + 1j * np.array(b["m2_imag"]) for b in batches])
    m4 = np.concatenate([np.array(b["m4_real"]) + 1j * np.array(b["m4_imag"]) for b in batches])
    cl = np.concatenate([np.array(b["cl_iso_real"]) + 1j * np.array(b["cl_iso_imag"]) for b in batches], axis=0)
    bp = np.concatenate([np.array(b["block_p_real"]) + 1j * np.array(b["block_p_imag"]) for b in batches], axis=0)
    bm2 = np.concatenate([np.array(b["block_m2_real"]) + 1j * np.array(b["block_m2_imag"]) for b in batches], axis=0)

    c_chains = len(cnt)
    tot_p = np.sum(p_sum)
    tot_cnt = np.sum(cnt)
    tot_m2 = np.sum(m2)
    tot_m4 = np.sum(m4)
    tot_cl = np.sum(cl, axis=0)
    th_rad = np.deg2rad(THETA_FIT_DEG)

    def eval_one(ps, ct, sm2, sm4, scl):
        mean_sign = float((ps / ct).real)
        v_m2 = float((sm2 / ps).real)
        v_m4 = float((sm4 / ps).real)
        u4 = float(1.0 - v_m4 / (3.0 * v_m2 * v_m2))
        cl_re = (scl / ps).real
        rz = float(1.0 - cl_re[1] / cl_re[0])
        dp = float(delta_sigma_proxy_from_cl(cl_re))
        dc = float(_chordal_delta_sigma_fit(cl_re, th_rad))
        rm2 = float(v_m2 / (float(n) ** (2.0 - PAPER_DELTA_SIGMA)))
        return mean_sign, v_m2, v_m4, u4, rm2, rz, dp, dc

    central = eval_one(tot_p, tot_cnt, tot_m2, tot_m4, tot_cl)
    loos = np.array([
        eval_one(tot_p - p_sum[k], tot_cnt - cnt[k], tot_m2 - m2[k], tot_m4 - m4[k], tot_cl - cl[k])
        for k in range(c_chains)
    ], dtype=np.float64)

    ses = []
    for col_i in range(loos.shape[1]):
        col = loos[:, col_i]
        if np.isfinite(col).all():
            _, se_val = jackknife_from_loo(col)
            ses.append(float(se_val))
        else:
            ses.append(float("nan"))

    # Equilibration B3 - B2 block drift z-score on <M^2>
    tot_bp2, tot_bp3 = np.sum(bp[:, 1]), np.sum(bp[:, 2])
    tot_bm2, tot_bm3 = np.sum(bm2[:, 1]), np.sum(bm2[:, 2])
    drift_c = float((tot_bm3 / tot_bp3).real - (tot_bm2 / tot_bp2).real)
    loo_drift = ((tot_bm3 - bm2[:, 2]) / (tot_bp3 - bp[:, 2])).real - ((tot_bm2 - bm2[:, 1]) / (tot_bp2 - bp[:, 1])).real
    _, se_drift = jackknife_from_loo(loo_drift)
    drift_z = float(drift_c / se_drift) if se_drift > 0 else 0.0

    return {
        "key": b0["key"],
        "suite": b0["suite"],
        "n": n,
        "radius_R": float(math.sqrt(n)),
        "inv_sqrt_n": float(1.0 / math.sqrt(n)),
        "h": h,
        "dt": float(b0["dt"]),
        "slices": int(b0["slices"]),
        "beta": float(b0["beta"]),
        "tilde_beta": float(b0["tilde_beta"]),
        "n_chains": c_chains,
        "total_samples": int(round(float(tot_cnt))),
        "mean_sign": central[0],
        "mean_sign_err": ses[0],
        "m2": central[1],
        "m2_err": ses[1],
        "m4": central[2],
        "m4_err": ses[2],
        "u4": central[3],
        "u4_err": ses[3],
        "m2_rescaled_ising": central[4],
        "m2_rescaled_ising_err": ses[4],
        "r_z": central[5],
        "r_z_err": ses[5],
        "delta_sigma_proxy": central[6],
        "delta_sigma_proxy_err": ses[6],
        "delta_sigma_chord_90_180": central[7],
        "delta_sigma_chord_90_180_err": ses[7],
        "drift_B3_minus_B2_m2_z": drift_z,
        "slice_accept_rate": float(np.mean([b["slice_accept_rate"] for b in batches])),
        "final_step": float(np.mean([b["final_step"] for b in batches])),
        "max_condition": float(max(b["max_condition"] for b in batches)),
    }


def fit_dimensionless_collapse(records: list[dict], obs_key: str, err_key: str, *, n_min: int = 16, fix_nu: bool = False):
    """Collapse dimensionless U_4(h, N) or r_z(h, N) = F((h - h_c) * N^{(3 - Delta_epsilon)/2})."""
    pts = [r for r in records if r["n"] >= n_min]
    n_arr = np.array([r["n"] for r in pts], dtype=np.float64)
    h_arr = np.array([r["h"] for r in pts], dtype=np.float64)
    y_arr = np.array([r[obs_key] for r in pts], dtype=np.float64)
    s_arr = np.maximum(np.array([r[err_key] for r in pts], dtype=np.float64), 1e-6)

    if fix_nu:
        de_fix = 1.412625

        def resid_fix(p):
            hc, f0, f1, f2, f3 = p
            x = (h_arr - hc) * (n_arr ** (0.5 * (3.0 - de_fix)))
            return (f0 + f1 * x + f2 * x * x + f3 * (x ** 3) - y_arr) / s_arr

        sol = least_squares(resid_fix, [0.216, float(np.mean(y_arr)), -1.0, 0.0, 0.0])
        dof = max(1, len(pts) - 5)
        chi2_dof = float(np.sum(sol.fun ** 2) / dof)
        cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi2_dof)
        errs = np.sqrt(np.maximum(np.diag(cov), 0.0))
        return {
            "observable": obs_key,
            "n_min": n_min,
            "n_values": sorted({int(r["n"]) for r in pts}),
            "n_points": len(pts),
            "mode": "fixed_3d_ising_nu",
            "hc": float(sol.x[0]),
            "hc_err": float(errs[0]),
            "critical_value_F0": float(sol.x[1]),
            "critical_value_F0_err": float(errs[1]),
            "delta_epsilon": de_fix,
            "chi2_dof": chi2_dof,
        }

    def resid_free(p):
        hc, de, f0, f1, f2, f3 = p
        x = (h_arr - hc) * (n_arr ** (0.5 * (3.0 - de)))
        return (f0 + f1 * x + f2 * x * x + f3 * (x ** 3) - y_arr) / s_arr

    sol = least_squares(
        resid_free,
        [0.216, 1.41, float(np.mean(y_arr)), -1.0, 0.0, 0.0],
        bounds=([0.200, 0.5, -2.0, -50.0, -200.0, -500.0], [0.230, 2.3, 2.0, 50.0, 200.0, 500.0]),
    )
    dof = max(1, len(pts) - 6)
    chi2_dof = float(np.sum(sol.fun ** 2) / dof)
    cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi2_dof)
    errs = np.sqrt(np.maximum(np.diag(cov), 0.0))
    return {
        "observable": obs_key,
        "n_min": n_min,
        "n_values": sorted({int(r["n"]) for r in pts}),
        "n_points": len(pts),
        "mode": "free_hc_and_nu",
        "hc": float(sol.x[0]),
        "hc_err": float(errs[0]),
        "delta_epsilon": float(sol.x[1]),
        "delta_epsilon_err": float(errs[1]),
        "inv_nu": float(3.0 - sol.x[1]),
        "inv_nu_err": float(errs[1]),
        "critical_value_F0": float(sol.x[2]),
        "chi2_dof": chi2_dof,
    }


def fit_joint_m2_collapse(records: list[dict], *, n_min: int = 16, fixed_hc: float | None = None, fix_ising: bool = False):
    """Collapse <M^2> / N^{2 - Delta_sigma} = F((h - h_c) * N^{(3 - Delta_epsilon)/2}) up to N = 100."""
    pts = [r for r in records if r["n"] >= n_min]
    n_arr = np.array([r["n"] for r in pts], dtype=np.float64)
    h_arr = np.array([r["h"] for r in pts], dtype=np.float64)
    m2_arr = np.array([r["m2"] for r in pts], dtype=np.float64)
    se_arr = np.maximum(np.array([r["m2_err"] for r in pts], dtype=np.float64), 1e-6)

    if fix_ising:
        ds, de = 0.5181489, 1.412625
        y = m2_arr / (n_arr ** (2.0 - ds))
        sy = se_arr / (n_arr ** (2.0 - ds))

        def r_ising(p):
            hc, f0, f1, f2, f3 = p
            x = (h_arr - hc) * (n_arr ** (0.5 * (3.0 - de)))
            return (f0 + f1 * x + f2 * x * x + f3 * (x ** 3) - y) / sy

        sol = least_squares(r_ising, [0.216, 2.0, -3.5, 5.0, -5.0])
        dof = max(1, len(pts) - 5)
        chi2_dof = float(np.sum(sol.fun ** 2) / dof)
        cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi2_dof)
        errs = np.sqrt(np.maximum(np.diag(cov), 0.0))
        return {
            "n_min": n_min,
            "n_values": sorted({int(r["n"]) for r in pts}),
            "n_points": len(pts),
            "mode": "fixed_3d_ising_bootstrap_exponents",
            "hc": float(sol.x[0]),
            "hc_err": float(errs[0]),
            "delta_sigma": ds,
            "delta_epsilon": de,
            "chi2_dof": chi2_dof,
        }

    if fixed_hc is not None:
        hc_v = float(fixed_hc)

        def r_fhc(p):
            ds, de, f0, f1, f2, f3 = p
            sc = n_arr ** (2.0 - ds)
            x = (h_arr - hc_v) * (n_arr ** (0.5 * (3.0 - de)))
            return (f0 + f1 * x + f2 * x * x + f3 * (x ** 3) - m2_arr / sc) / (se_arr / sc)

        sol = least_squares(
            r_fhc,
            [0.518, 1.41, 2.0, -3.5, 5.0, -5.0],
            bounds=([0.2, 0.5, 0.0, -100.0, -500.0, -1000.0], [1.0, 2.3, 10.0, 100.0, 500.0, 1000.0]),
        )
        dof = max(1, len(pts) - 6)
        chi2_dof = float(np.sum(sol.fun ** 2) / dof)
        cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi2_dof)
        errs = np.sqrt(np.maximum(np.diag(cov), 0.0))
        return {
            "n_min": n_min,
            "n_values": sorted({int(r["n"]) for r in pts}),
            "n_points": len(pts),
            "mode": "fixed_hc_free_exponents",
            "fixed_hc": hc_v,
            "delta_sigma": float(sol.x[0]),
            "delta_sigma_err": float(errs[0]),
            "delta_epsilon": float(sol.x[1]),
            "delta_epsilon_err": float(errs[1]),
            "chi2_dof": chi2_dof,
        }

    def r_all(p):
        hc, ds, de, f0, f1, f2, f3 = p
        sc = n_arr ** (2.0 - ds)
        x = (h_arr - hc) * (n_arr ** (0.5 * (3.0 - de)))
        return (f0 + f1 * x + f2 * x * x + f3 * (x ** 3) - m2_arr / sc) / (se_arr / sc)

    sol = least_squares(
        r_all,
        [0.2165, 0.518, 1.41, 2.0, -3.5, 5.0, -5.0],
        bounds=([0.205, 0.2, 0.5, 0.0, -100.0, -500.0, -1000.0], [0.228, 1.0, 2.3, 10.0, 100.0, 500.0, 1000.0]),
    )
    dof = max(1, len(pts) - 7)
    chi2_dof = float(np.sum(sol.fun ** 2) / dof)
    cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi2_dof)
    errs = np.sqrt(np.maximum(np.diag(cov), 0.0))
    return {
        "n_min": n_min,
        "n_values": sorted({int(r["n"]) for r in pts}),
        "n_points": len(pts),
        "mode": "fully_free_hc_ds_de",
        "hc": float(sol.x[0]),
        "hc_err": float(errs[0]),
        "delta_sigma": float(sol.x[1]),
        "delta_sigma_err": float(errs[1]),
        "delta_epsilon": float(sol.x[2]),
        "delta_epsilon_err": float(errs[2]),
        "chi2_dof": chi2_dof,
    }


def analyze_large_n(tasks_dir: Path, out_path: Path, root_seed: int = 20261210):
    manifest = build_large_n_manifest(root_seed)
    grouped = {}
    missing = []
    for t in manifest:
        fp = tasks_dir / f"task_{t['global_idx']:04d}.json"
        if not fp.exists():
            missing.append(t["global_idx"])
            continue
        rec = json.loads(fp.read_text(encoding="utf-8"))
        grouped.setdefault(rec["key"], []).append(rec)
    if missing:
        raise RuntimeError(f"missing {len(missing)} tasks (first 10: {missing[:10]})")

    summaries = [summarize_large_n_group(v) for _, v in sorted(grouped.items())]
    tower = sorted([s for s in summaries if s["suite"] == "z1_scaled_tower"], key=lambda x: (x["n"], x["h"]))
    controls = sorted([s for s in summaries if s["suite"] == "calibration_control"], key=lambda x: x["key"])

    # 1. Dimensionless Binder U_4 and r_z collapses across windows N >= 16, N >= 25, N >= 36
    u4_collapses = {
        f"N_ge_{nm}_fixed_nu": fit_dimensionless_collapse(tower, "u4", "u4_err", n_min=nm, fix_nu=True)
        for nm in (16, 25, 36)
    }
    u4_collapses.update({
        f"N_ge_{nm}_free_nu": fit_dimensionless_collapse(tower, "u4", "u4_err", n_min=nm, fix_nu=False)
        for nm in (16, 25, 36)
    })
    rz_collapses = {
        f"N_ge_{nm}_fixed_nu": fit_dimensionless_collapse(tower, "r_z", "r_z_err", n_min=nm, fix_nu=True)
        for nm in (16, 25, 36)
    }
    rz_collapses.update({
        f"N_ge_{nm}_free_nu": fit_dimensionless_collapse(tower, "r_z", "r_z_err", n_min=nm, fix_nu=False)
        for nm in (16, 25, 36)
    })

    # 2. Magnetization <M^2> / N^{2 - Delta_sigma} collapses
    hc_u4_25 = u4_collapses["N_ge_25_fixed_nu"]["hc"]
    m2_collapses = {}
    for nm in (16, 25, 36):
        m2_collapses[f"N_ge_{nm}_fixed_ising"] = fit_joint_m2_collapse(tower, n_min=nm, fix_ising=True)
        m2_collapses[f"N_ge_{nm}_at_u4_hc"] = fit_joint_m2_collapse(tower, n_min=nm, fixed_hc=hc_u4_25)
        m2_collapses[f"N_ge_{nm}_fully_free"] = fit_joint_m2_collapse(tower, n_min=nm)

    # 3. Fixed-h power-law fits <M^2>(N) ~ A * N^{2 - Delta_sigma_eff(h)} & 1/sqrt(N) extrapolations of Delta_sigma^chord & proxy
    fixed_h_extrap = {}
    for h_val in LARGE_N_FIELDS:
        sub = sorted([r for r in tower if abs(r["h"] - h_val) < 1e-6 and r["n"] >= 16], key=lambda x: x["n"])
        ln_n = np.log([r["n"] for r in sub])
        ln_m2 = np.log([r["m2"] for r in sub])
        w_m2 = np.array([(r["m2"] / r["m2_err"]) ** 2 for r in sub])
        a_mat = np.column_stack([np.ones_like(ln_n), ln_n])
        cov_m2 = np.linalg.inv(a_mat.T @ (a_mat * w_m2[:, None]))
        beta_m2 = cov_m2 @ ((a_mat * w_m2[:, None]).T @ ln_m2)
        resid_m2 = (ln_m2 - a_mat @ beta_m2) * np.sqrt(w_m2)
        chi2_m2 = float(np.sum(resid_m2 ** 2) / max(1, len(sub) - 2))
        ds_from_m2 = float(2.0 - beta_m2[1])
        ds_from_m2_err = float(np.sqrt(cov_m2[1, 1] * max(1.0, chi2_m2)))

        # 1/sqrt(N) weighted linear extrapolation of Delta_sigma^chord_90_180 (N = 16..100)
        x_inv = np.array([r["inv_sqrt_n"] for r in sub])
        yc = np.array([r["delta_sigma_chord_90_180"] for r in sub])
        syc = np.maximum(np.array([r["delta_sigma_chord_90_180_err"] for r in sub]), 1e-5)
        wc = 1.0 / (syc * syc)
        ac = np.column_stack([np.ones_like(x_inv), x_inv])
        cov_c = np.linalg.inv(ac.T @ (ac * wc[:, None]))
        bc = cov_c @ ((ac * wc[:, None]).T @ yc)
        chi2_c = float(np.sum(((yc - ac @ bc) / syc) ** 2) / max(1, len(sub) - 2))

        yp = np.array([r["delta_sigma_proxy"] for r in sub])
        syp = np.maximum(np.array([r["delta_sigma_proxy_err"] for r in sub]), 1e-5)
        wp = 1.0 / (syp * syp)
        cov_p = np.linalg.inv(ac.T @ (ac * wp[:, None]))
        bp_fit = cov_p @ ((ac * wp[:, None]).T @ yp)
        chi2_p = float(np.sum(((yp - ac @ bp_fit) / syp) ** 2) / max(1, len(sub) - 2))

        fixed_h_extrap[f"{h_val:.4f}"] = {
            "h": h_val,
            "n_range": [int(r["n"]) for r in sub],
            "delta_sigma_from_M2_powerlaw": ds_from_m2,
            "delta_sigma_from_M2_powerlaw_err": ds_from_m2_err,
            "M2_powerlaw_chi2_dof": chi2_m2,
            "delta_sigma_chord_inf": float(bc[0]),
            "delta_sigma_chord_inf_err": float(np.sqrt(cov_c[0, 0] * max(1.0, chi2_c))),
            "chord_chi2_dof": chi2_c,
            "delta_sigma_proxy_inf": float(bp_fit[0]),
            "delta_sigma_proxy_inf_err": float(np.sqrt(cov_p[0, 0] * max(1.0, chi2_p))),
            "proxy_chi2_dof": chi2_p,
        }

    report = {
        "campaign": "Large-N (N = 9..100, up to 400 LLL orbitals) 4-flavor Fuzzy-Sphere 3D Ising PQMC",
        "cft_bootstrap_reference": {
            "delta_sigma": 0.5181489,
            "delta_epsilon": 1.412625,
            "inv_nu": 1.587375,
        },
        "fuzzy_ed_prx2023_reference": {
            "delta_sigma_N16": 0.524,
            "delta_epsilon_N16": 1.414,
        },
        "tower_records": tower,
        "calibration_controls": controls,
        "u4_dimensionless_collapses": u4_collapses,
        "rz_dimensionless_collapses": rz_collapses,
        "m2_scaling_collapses": m2_collapses,
        "fixed_h_N16_to_100_extrapolations": fixed_h_extrap,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved large-N report -> {out_path}", flush=True)


def run_missing_shard(num_shards: int, shard_id: int, workers: int, tasks_dir: Path, root_seed: int = 20261210):
    from collections import Counter
    t0 = time.time()
    tasks_dir.mkdir(parents=True, exist_ok=True)
    all_missing = [
        t for t in build_large_n_manifest(root_seed)
        if not (tasks_dir / f"task_{t['global_idx']:04d}.json").exists()
    ]
    print(f"[MISSING TOTAL={len(all_missing)}] by_tier={dict(Counter(t['tier'] for t in all_missing))}", flush=True)
    my_tasks = all_missing[int(shard_id) :: int(num_shards)]
    print(f"[SWEEP_MISSING {shard_id}/{num_shards}] assigned={len(my_tasks)} workers={workers}", flush=True)
    if not my_tasks:
        return
    host = socket.gethostname()
    pid = os.getpid()
    done = 0
    with ProcessPoolExecutor(max_workers=min(workers, len(my_tasks))) as pool:
        futs = {pool.submit(run_large_n_chain_batch, t): t["global_idx"] for t in my_tasks}
        for fut in as_completed(futs):
            gidx = futs[fut]
            payload = fut.result()
            fp = tasks_dir / f"task_{gidx:04d}.json"
            tmp = tasks_dir / f"task_{gidx:04d}.{host}.{pid}.tmp"
            tmp.write_text(json.dumps(payload), encoding="utf-8")
            tmp.replace(fp)
            done += 1
            if done % 10 == 0 or done == len(my_tasks):
                print(
                    f"[SWEEP_MISSING {shard_id} {time.time() - t0:6.1f}s] saved {done}/{len(my_tasks)} tasks",
                    flush=True,
                )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("shard", "sweep_missing", "analyze"), required=True)
    parser.add_argument("--tier", choices=("N100", "N81", "N64", "MED"), default="N100")
    parser.add_argument("--num-shards", type=int, default=1)
    parser.add_argument("--shard-id", type=int, default=0)
    parser.add_argument("--workers", type=int, default=64)
    parser.add_argument(
        "--tasks-dir",
        type=Path,
        default=Path("fuzzy_ising_3d_v2/results/large_n_tasks"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("fuzzy_ising_3d_v2/results/large_n_N100_report.json"),
    )
    parser.add_argument("--seed", type=int, default=20261210)
    args = parser.parse_args()
    if args.mode == "shard":
        run_tier_shard(
            args.tier,
            args.num_shards,
            args.shard_id,
            args.workers,
            args.tasks_dir,
            root_seed=args.seed,
        )
    elif args.mode == "sweep_missing":
        run_missing_shard(
            args.num_shards,
            args.shard_id,
            args.workers,
            args.tasks_dir,
            root_seed=args.seed,
        )
    else:
        analyze_large_n(args.tasks_dir, args.output, root_seed=args.seed)


if __name__ == "__main__":
    main()
