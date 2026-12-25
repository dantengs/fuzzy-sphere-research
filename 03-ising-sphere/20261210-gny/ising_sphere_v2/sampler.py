"""Joint whole-layer samplers: Force-Bias MALA (arXiv:2611.37075) and SlicePCN (dqcp_v2).

Both samplers use deterministic per-chain RNG streams from dqcp_v2.sampler.chain_rng,
alternating forward-and-reverse thin-QR stabilized sweeps with positive-real triangular
diagonals, and freeze step-size adaptation strictly after warmup.
"""

import numpy as np
from dqcp_v2.sampler import chain_rng
from .stabilization import qr_positive, overlap_det_and_green, UnresolvedIsingNumerics


class _BaseJointLayerSampler:
    """Shared alternating forward-reverse QR cache engine for a single Markov chain."""

    def __init__(
        self,
        propagator,
        slices,
        root_seed,
        task_id,
        chain_id,
        *,
        step,
        warmup_pairs,
        target_accept,
        max_condition=1e10,
        max_residual=1e-11,
    ):
        if isinstance(slices, bool) or not isinstance(slices, (int, np.integer)) or slices < 2 or (slices % 2) != 0:
            raise ValueError("slices must be an even integer >= 2")
        if not np.isfinite(step) or step <= 0:
            raise ValueError("initial proposal step must be positive and finite")
        if isinstance(warmup_pairs, bool) or not isinstance(warmup_pairs, (int, np.integer)) or warmup_pairs < 0:
            raise ValueError("warmup_pairs must be a nonnegative integer")
        if not (0.0 < target_accept < 1.0):
            raise ValueError("target_accept must lie in (0, 1)")

        self.propagator = propagator
        self.model = propagator.model
        self.slices = int(slices)
        self.mid = self.slices // 2
        self.chain_id = int(chain_id)
        self.warmup_pairs = int(warmup_pairs)
        self.target_accept = float(target_accept)
        self.max_condition = float(max_condition)
        self.max_residual = float(max_residual)

        self.rng = chain_rng(int(root_seed), str(task_id), self.chain_id)
        self.fields = self.rng.standard_normal((self.slices, propagator.n_fields))
        self.layers = [propagator.layer(self.fields[t]) for t in range(self.slices)]
        self.step = float(step)
        self.pair_index = 0
        self.worst_condition = 1.0
        self.worst_qr_residual = 0.0

        # Cut caches R_cut[0..L] and L_cut[0..L]
        self.r_cut = [None] * (self.slices + 1)
        self.r_vol = np.zeros(self.slices + 1, dtype=np.float64)
        self.l_cut = [None] * (self.slices + 1)
        self.l_vol = np.zeros(self.slices + 1, dtype=np.float64)
        self.r_cut[0] = self.model.trial.copy()
        self.l_cut[self.slices] = self.model.trial.copy()
        self._rebuild_left_from(self.slices - 1)

    def _rebuild_left_from(self, start_slice):
        for t in range(start_slice, -1, -1):
            q, lad, cond, res = qr_positive(
                self.layers[t].conj().T @ self.l_cut[t + 1],
                max_condition=self.max_condition,
                max_residual=self.max_residual,
            )
            self.l_cut[t] = q
            self.l_vol[t] = self.l_vol[t + 1] + lad
            self.worst_condition = max(self.worst_condition, cond)
            self.worst_qr_residual = max(self.worst_qr_residual, res)

    def _rebuild_right_until(self, end_cut):
        for t in range(end_cut):
            q, lad, cond, res = qr_positive(
                self.layers[t] @ self.r_cut[t],
                max_condition=self.max_condition,
                max_residual=self.max_residual,
            )
            self.r_cut[t + 1] = q
            self.r_vol[t + 1] = self.r_vol[t] + lad
            self.worst_condition = max(self.worst_condition, cond)
            self.worst_qr_residual = max(self.worst_qr_residual, res)

    def _slice_overlap(self, l_left, y_right):
        """Return (log_abs_det(L^H Y), phase, Z = Y (L^H Y)^{-1}, cond)."""
        ov = l_left.conj().T @ y_right
        if not np.isfinite(ov).all():
            raise UnresolvedIsingNumerics("nonfinite slice overlap")
        sv = np.linalg.svd(ov, compute_uv=False)
        if sv[-1] <= 64.0 * self.model.dim * np.finfo(float).eps:
            raise UnresolvedIsingNumerics("singular slice overlap")
        cond = float(sv[0] / sv[-1])
        if cond > self.max_condition or not np.isfinite(cond):
            raise UnresolvedIsingNumerics(f"slice overlap condition exceeded: {cond:.3e}")
        self.worst_condition = max(self.worst_condition, cond)
        sign, logabs = np.linalg.slogdet(ov)
        if sign == 0 or not np.isfinite(logabs):
            raise UnresolvedIsingNumerics("slogdet failed on slice overlap")
        z_right = np.linalg.solve(ov.T, y_right.T).T
        return float(logabs), complex(sign / abs(sign)), z_right

    def _propose_and_accept_slice(self, t, r_right, l_left):
        raise NotImplementedError

    def _adapt_step(self, accept_rate):
        raise NotImplementedError

    def sweep_pair(self):
        """Run one forward (0..L-1) + reverse (L-1..0) sweep pair and return accept fraction."""
        n_acc = 0
        # 1. Forward sweep t = 0 .. L - 1 (l_cut[1..L] valid)
        self.r_cut[0] = self.model.trial
        self.r_vol[0] = 0.0
        for t in range(self.slices):
            acc, y_ret = self._propose_and_accept_slice(t, self.r_cut[t], self.l_cut[t + 1])
            n_acc += int(acc)
            q_next, lad, cond, res = qr_positive(
                y_ret, max_condition=self.max_condition, max_residual=self.max_residual
            )
            self.r_cut[t + 1] = q_next
            self.r_vol[t + 1] = self.r_vol[t] + lad
            self.worst_condition = max(self.worst_condition, cond)
            self.worst_qr_residual = max(self.worst_qr_residual, res)

        # 2. Reverse sweep t = L - 1 .. 0 (r_cut[0..L-1] valid)
        self.l_cut[self.slices] = self.model.trial
        self.l_vol[self.slices] = 0.0
        for t in range(self.slices - 1, -1, -1):
            acc, _ = self._propose_and_accept_slice(t, self.r_cut[t], self.l_cut[t + 1])
            n_acc += int(acc)
            q_prev, lad, cond, res = qr_positive(
                self.layers[t].conj().T @ self.l_cut[t + 1],
                max_condition=self.max_condition,
                max_residual=self.max_residual,
            )
            self.l_cut[t] = q_prev
            self.l_vol[t] = self.l_vol[t + 1] + lad
            self.worst_condition = max(self.worst_condition, cond)
            self.worst_qr_residual = max(self.worst_qr_residual, res)

        acc_rate = n_acc / float(2 * self.slices)
        self.pair_index += 1
        if self.pair_index <= self.warmup_pairs:
            self._adapt_step(acc_rate)
        return acc_rate

    def midpoint_state(self):
        """Refresh right QR up to midpoint c = L/2 and return exact midpoint state."""
        self._rebuild_right_until(self.mid)
        cut = overlap_det_and_green(
            self.l_cut[self.mid],
            self.r_cut[self.mid],
            self.l_vol[self.mid],
            self.r_vol[self.mid],
            max_condition=self.max_condition,
            max_residual=self.max_residual,
        )
        cut["l_left"] = self.l_cut[self.mid]
        return cut


class JointLayerMALASampler(_BaseJointLayerSampler):
    """Exact Joint-Layer Force-Bias MALA sampler of Liao & Meng, arXiv:2611.37075.

    Proposal [Eq. (7), Eq. (S27)]:
        x'_{qt} = x_{qt} + (b^2 / 2) * [F_q(X) - x_{qt}] + b * xi_q,  xi_q ~ N(0, 1),
    with F_q(X) = -alpha Im tr[bar T_q e^{+dt K/2} rho_t e^{-dt K/2}] [Eq. (S26)]
    and warmup rule b_{i+1} = b_i * exp[(a_i - 0.574) / sqrt(i)] [Eq. (S28)].
    """

    def __init__(
        self,
        propagator,
        slices,
        root_seed,
        task_id,
        chain_id,
        *,
        step=0.25,
        warmup_pairs=100,
        target_accept=0.574,
        max_condition=1e10,
        max_residual=1e-11,
    ):
        super().__init__(
            propagator,
            slices,
            root_seed,
            task_id,
            chain_id,
            step=step,
            warmup_pairs=warmup_pairs,
            target_accept=target_accept,
            max_condition=max_condition,
            max_residual=max_residual,
        )

    def _propose_and_accept_slice(self, t, r_right, l_left):
        x_old = self.fields[t]
        b_old = self.layers[t]
        y_old = b_old @ r_right
        logabs_old, _, z_old = self._slice_overlap(l_left, y_old)
        f_old = self.propagator.determinant_drift_from_factors(z_old, l_left)

        b = self.step
        half_b2 = 0.5 * b * b
        mean_fwd = x_old + half_b2 * (f_old - x_old)
        xi = self.rng.standard_normal(self.propagator.n_fields)
        x_new = mean_fwd + b * xi

        b_new = self.propagator.layer(x_new)
        y_new = b_new @ r_right
        logabs_new, _, z_new = self._slice_overlap(l_left, y_new)
        f_new = self.propagator.determinant_drift_from_factors(z_new, l_left)
        mean_rev = x_new + half_b2 * (f_new - x_new)

        # log(|r_D| * P[X']/P[X] * Q(X|X')/Q(X'|X))
        log_r_det = logabs_new - logabs_old
        log_prior_ratio = 0.5 * float(np.dot(x_old, x_old) - np.dot(x_new, x_new))
        diff_rev = x_old - mean_rev
        diff_fwd = x_new - mean_fwd
        log_q_ratio = (float(np.dot(diff_fwd, diff_fwd)) - float(np.dot(diff_rev, diff_rev))) / (2.0 * b * b)
        log_acc = log_r_det + log_prior_ratio + log_q_ratio

        if np.log(self.rng.random()) < log_acc:
            self.fields[t] = x_new
            self.layers[t] = b_new
            return True, y_new
        return False, y_old

    def _adapt_step(self, accept_rate):
        # Eq. (S28): b_{i+1} = b_i * exp[(a_i - 0.574) / sqrt(i)]
        self.step = float(
            np.clip(
                self.step * np.exp((accept_rate - self.target_accept) / np.sqrt(self.pair_index)),
                1e-4,
                2.5,
            )
        )


class JointLayerSlicePCNSampler(_BaseJointLayerSampler):
    """dqcp_v2-style SlicePCN whole-layer sampler adapted to single-determinant |w|.

    Proposal:
        x'_{qt} = sqrt(1 - beta^2) * x_{qt} + beta * xi_q,  0 < beta < 1.
    Leaves the Gaussian prior P[X] strictly invariant, so MH acceptance is
    min(1, |det O'_t / det O_t|) without evaluating determinant forces.
    """

    def __init__(
        self,
        propagator,
        slices,
        root_seed,
        task_id,
        chain_id,
        *,
        step=0.30,
        warmup_pairs=100,
        target_accept=0.45,
        max_condition=1e10,
        max_residual=1e-11,
    ):
        if not (0.0 < step < 1.0):
            raise ValueError("SlicePCN step beta must lie in (0, 1)")
        super().__init__(
            propagator,
            slices,
            root_seed,
            task_id,
            chain_id,
            step=step,
            warmup_pairs=warmup_pairs,
            target_accept=target_accept,
            max_condition=max_condition,
            max_residual=max_residual,
        )

    def _propose_and_accept_slice(self, t, r_right, l_left):
        x_old = self.fields[t]
        b_old = self.layers[t]
        y_old = b_old @ r_right
        logabs_old, _, _ = self._slice_overlap(l_left, y_old)

        beta = self.step
        xi = self.rng.standard_normal(self.propagator.n_fields)
        x_new = np.sqrt(1.0 - beta * beta) * x_old + beta * xi

        b_new = self.propagator.layer(x_new)
        y_new = b_new @ r_right
        logabs_new, _, _ = self._slice_overlap(l_left, y_new)

        if np.log(self.rng.random()) < (logabs_new - logabs_old):
            self.fields[t] = x_new
            self.layers[t] = b_new
            return True, y_new
        return False, y_old

    def _adapt_step(self, accept_rate):
        gain = (self.pair_index + 10.0) ** (-0.6)
        logit = np.log(self.step / (1.0 - self.step)) + gain * (accept_rate - self.target_accept)
        self.step = float(np.clip(1.0 / (1.0 + np.exp(-logit)), 1e-4, 0.999))
