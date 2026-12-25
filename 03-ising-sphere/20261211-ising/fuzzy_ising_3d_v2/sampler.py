"""Batched per-slice pCN + Z2 cluster flip + collective l=0 mode sampler."""

from __future__ import annotations

import numpy as np
from dqcp_v2.sampler import chain_rng
from dqcp_v2.stabilization import adjoint
from .stabilization import overlap_weight_and_density, qr_history_positive, qr_step_positive


class FuzzyIsingSliceSampler:
    """Stabilized AFQMC sampler for the 4-flavor LLL fuzzy-sphere 3D Ising model.

    Combines three reversible Markov kernels per sweep with respect to the
    standard Gaussian auxiliary-field prior N(0, I) * |det(O_layer)|^2:
      1. Forward per-slice pCN updates across t = 0..L_tau-1 using cached
         backward positive-R QR frames (analogous to dqcp_v2.SlicePCNSampler).
      2. Exact 100%-accepted global Z_2 cluster reflection x^z -> -x^z (applied
         independently per chain with probability 1/2).
      3. Collective temporal zero-mode pCN jump on x^z_{t, l=0, m=0} to suppress
         critical slowing down of |M| and Binder cumulant U_4 near h_c.
    """

    def __init__(
        self,
        propagator,
        slices,
        root_seed,
        task_id,
        chain_ids,
        *,
        step=0.28,
        collective_step=0.45,
        warmup=100,
        target=0.45,
        max_condition=1e10,
    ):
        if isinstance(slices, bool) or not isinstance(slices, int) or slices < 2 or (slices % 2) != 0:
            raise ValueError("even slices >= 2 required")
        if not (0.0 < step < 1.0) or not (0.0 < collective_step < 1.0):
            raise ValueError("pCN step sizes must lie in (0, 1)")
        ids = tuple(int(c) for c in chain_ids)
        if not ids or len(set(ids)) != len(ids):
            raise ValueError("unique nonempty chain_ids required")

        self.propagator = propagator
        self.model = propagator.model
        self.slices = int(slices)
        self.ids = ids
        self.n_chains = len(ids)
        self.warmup = int(warmup)
        self.target = float(target)
        self.max_condition = float(max_condition)
        self.sweeps = 0

        self.rng = [chain_rng(int(root_seed), str(task_id), c) for c in self.ids]
        self.fields = np.stack(
            [r.standard_normal((self.slices, propagator.n_fields)) for r in self.rng]
        )
        self.steps = np.full(self.n_chains, float(step), dtype=np.float64)
        self.collective_steps = np.full(self.n_chains, float(collective_step), dtype=np.float64)

        self.trial = np.broadcast_to(
            self.model.trial, (self.n_chains, self.model.dim_layer, self.model.n)
        ).copy()
        self.layers = propagator.path_layers(self.fields, include_dual=False)

        init_info = self._evaluate_full_weight(self.layers)
        self.log_weight = init_info["log_weight"]
        self.phase_2layer = init_info["phase_2layer"]

    def _evaluate_full_weight(self, layers):
        mid = self.slices // 2
        rf, rv, _rc, _rr = qr_history_positive(
            layers[:mid], self.trial, max_condition=self.max_condition
        )
        lf, lv, _lc, _lr = qr_history_positive(
            adjoint(layers[mid:][::-1]), self.trial, max_condition=self.max_condition
        )
        return overlap_weight_and_density(
            lf[-1], rf[-1], lv[-1], rv[-1], compute_density=False, max_condition=self.max_condition
        )

    def _swap_spin_blocks_inplace(self, chain_mask):
        """Conjugate layers[:, mask] by (I_N x sigma^x), matching x^z -> -x^z."""
        if not np.any(chain_mask):
            return
        n = self.model.n
        sub = self.layers[:, chain_mask, :, :].copy()
        swapped = np.empty_like(sub)
        swapped[:, :, :n, :n] = sub[:, :, n:, n:]
        swapped[:, :, :n, n:] = sub[:, :, n:, :n]
        swapped[:, :, n:, :n] = sub[:, :, :n, n:]
        swapped[:, :, n:, n:] = sub[:, :, :n, :n]
        self.layers[:, chain_mask, :, :] = swapped

    def sweep(self):
        """Execute one full slice-pCN + Z2-cluster + collective-l0 sweep."""
        back_frames, back_vols, _bc, _br = qr_history_positive(
            adjoint(self.layers[::-1]), self.trial, max_condition=self.max_condition
        )
        q_curr = self.trial.copy()
        vol_curr = np.zeros(self.n_chains, dtype=np.float64)
        accepted = np.zeros((self.n_chains, self.slices), dtype=bool)

        for t in range(self.slices):
            noise = np.stack([r.standard_normal(self.propagator.n_fields) for r in self.rng])
            unif = np.array([r.random() for r in self.rng], dtype=np.float64)
            old_x = self.fields[:, t, :]
            s_vec = self.steps[:, None]
            prop_x = np.sqrt(1.0 - s_vec * s_vec) * old_x + s_vec * noise

            new_layer = self.propagator.layer(prop_x)
            old_layer = self.layers[t]

            q_left = back_frames[self.slices - t - 1]
            v_left = back_vols[self.slices - t - 1]

            qo, _ro, lado, _co, _reso = qr_step_positive(
                old_layer @ q_curr, max_condition=self.max_condition
            )
            vo = vol_curr + lado
            info_old = overlap_weight_and_density(
                q_left, qo, v_left, vo, compute_density=False, max_condition=self.max_condition
            )

            qn, _rn, ladn, _cn, _resn = qr_step_positive(
                new_layer @ q_curr, max_condition=self.max_condition
            )
            vn = vol_curr + ladn
            info_new = overlap_weight_and_density(
                q_left, qn, v_left, vn, compute_density=False, max_condition=self.max_condition
            )

            acc = np.log(unif) < (info_new["log_weight"] - info_old["log_weight"])
            accepted[:, t] = acc
            if np.any(acc):
                self.fields[acc, t, :] = prop_x[acc]
                self.layers[t, acc] = new_layer[acc]

            q_curr = np.where(acc[:, None, None], qn, qo)
            vol_curr = np.where(acc, vn, vo)
            self.log_weight = np.where(acc, info_new["log_weight"], info_old["log_weight"])
            self.phase_2layer = np.where(acc, info_new["phase_2layer"], info_old["phase_2layer"])

        # 2. Exact 100%-accepted global Z_2 cluster reflection x^z -> -x^z with prob 1/2
        flip_mask = np.array([r.random() < 0.5 for r in self.rng], dtype=bool)
        if np.any(flip_mask):
            self.fields[flip_mask, :, self.propagator.n_fields_0 :] *= -1.0
            self._swap_spin_blocks_inplace(flip_mask)

        # 3. Collective temporal zero-mode pCN jump on x^z_{t, l=0, m=0}
        z00_idx = self.propagator.z00_field_index
        inv_sqrt_l = 1.0 / np.sqrt(float(self.slices))
        c0_old = np.sum(self.fields[:, :, z00_idx], axis=1) * inv_sqrt_l
        xi_col = np.array([r.standard_normal() for r in self.rng], dtype=np.float64)
        u_col = np.array([r.random() for r in self.rng], dtype=np.float64)
        cs = self.collective_steps
        c0_new = np.sqrt(1.0 - cs * cs) * c0_old + cs * xi_col

        prop_fields = self.fields.copy()
        prop_fields[:, :, z00_idx] += ((c0_new - c0_old) * inv_sqrt_l)[:, None]
        prop_layers = self.propagator.path_layers(prop_fields, include_dual=False)
        col_info = self._evaluate_full_weight(prop_layers)

        acc_col = np.log(u_col) < (col_info["log_weight"] - self.log_weight)
        if np.any(acc_col):
            self.fields[acc_col] = prop_fields[acc_col]
            self.layers[:, acc_col] = prop_layers[:, acc_col]
            self.log_weight[acc_col] = col_info["log_weight"][acc_col]
            self.phase_2layer[acc_col] = col_info["phase_2layer"][acc_col]

        if self.sweeps < self.warmup:
            gain = (self.sweeps + 10.0) ** (-0.6)
            slice_rate = accepted.mean(axis=1)
            logits = np.log(self.steps / (1.0 - self.steps)) + gain * (slice_rate - self.target)
            self.steps = np.clip(1.0 / (1.0 + np.exp(-logits)), 0.03, 0.92)

            logits_c = np.log(self.collective_steps / (1.0 - self.collective_steps)) + gain * (
                acc_col.astype(float) - 0.40
            )
            self.collective_steps = np.clip(1.0 / (1.0 + np.exp(-logits_c)), 0.05, 0.90)

        self.sweeps += 1
        return {
            "slice_accept_rate": float(accepted.mean()),
            "collective_accept_rate": float(acc_col.mean()),
        }
