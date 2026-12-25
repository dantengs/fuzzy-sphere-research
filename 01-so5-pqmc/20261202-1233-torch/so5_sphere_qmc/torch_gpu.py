"""Batched FP64 projector AFQMC. Time is sequential and chains share tensor kernels.

Torch validates absolute principal angles at two-sided cuts (including proposed
updates), rather than testing a subtractively formed J metric.  This detects
unresolved opposing boosts; it is not the CPU full tangent-cocycle error bound.
"""

import math
import platform
from functools import lru_cache
from time import perf_counter

import numpy as np
import torch

from .afqmc import _measurement_summary
from .angular import spherical_harmonic_bands, summarize_angular, summarize_multipoles
from .banded import BandedChannels
from .contact_measure import ContactMeasurement
from .correlators import CorrelatorEstimator, build_time_pairs, summarize_correlators


REAL = torch.float64
COMPLEX = torch.complex128


def _device(device):
    if device is None:
        device = "cuda" if torch.cuda.is_available() else "cpu"
    device = torch.device(device)
    if device.type == "cuda":
        torch.backends.cuda.matmul.allow_tf32 = False
        if device.index is None:
            device = torch.device("cuda", torch.cuda.current_device())
        if torch.cuda.get_device_capability(device) < (8, 0):
            torch.backends.cuda.preferred_linalg_library("cusolver")
    elif device.type != "cpu":
        raise ValueError("device must be cpu or cuda")
    return device


def _trace(x):
    return x.diagonal(dim1=-2, dim2=-1).sum(-1)


def _pair_trace(x, y):
    return (x * y.mT).sum((-2, -1))


def _metric(n, device):
    return torch.tensor([1., -1.], device=device, dtype=REAL).repeat(n)


def _dual(x, metric):
    return metric[:, None] * x.mH * metric


class TorchBandedChannels:
    """Reuse the audited orbital-band tables, including inactive-channel elimination."""

    def __init__(self, n, g, dt, device=None):
        self.device = _device(device)
        ref = BandedChannels(n, g, dt)
        self.n, self.n_channels, self.n_fields = n, ref.n_channels, ref.n_fields
        for name in ("_x_idx", "_x_scale", "_d_out", "_r_out", "_t_out", "_j0",
                     "_dv", "_jv", "_pg_flat", "_pg_trace_T", "_f_pad_T"):
            setattr(self, name, torch.tensor(getattr(ref, name), device=self.device))
        self._f_pad = torch.tensor(ref._f_pad, dtype=COMPLEX, device=self.device)

    def assemble(self, fields):
        fields = torch.as_tensor(fields, dtype=REAL, device=self.device)
        if fields.ndim != 2 or fields.shape[1] != self.n_fields:
            raise ValueError("expected (batch, n_fields)")
        b, n, c = len(fields), self.n, self.n_channels
        rows = fields.reshape(b, n*n, c)[:, self._x_idx] * self._x_scale[..., None]
        rhs = rows.permute(1, 2, 0, 3, 4).reshape(n, n, -1)
        proj = (self._f_pad_T @ rhs).reshape(n, n, b, 2, c)
        blocks = torch.empty((b, n, n, 4), dtype=COMPLEX, device=self.device)
        j = self._j0
        blocks[:, j, j] = (proj[0, :, :, 0].to(COMPLEX) @ self._pg_flat).transpose(0, 1)
        d, j = self._dv, self._jv
        cos, sin = proj[d, j].unbind(2)
        off = torch.complex(cos, sin)
        blocks[:, j+d, j] = (off @ self._pg_flat).transpose(0, 1)
        blocks[:, j, j+d] = (off.conj() @ self._pg_flat).transpose(0, 1)
        return blocks.reshape(b, n, n, 2, 2).transpose(2, 3).reshape(b, 2*n, 2*n)

    def traces(self, kernels):
        n, c = self.n, self.n_channels
        kernels = torch.as_tensor(kernels, dtype=COMPLEX, device=self.device)
        if kernels.ndim != 3 or kernels.shape[1:] != (2*n, 2*n):
            raise ValueError("expected (batch, 2*n, 2*n)")
        b = len(kernels)
        blocks = kernels.reshape(b, n, 2, n, 2).transpose(2, 3)
        paired = blocks.reshape(b, n, n, 4) @ self._pg_trace_T
        stacked = kernels.new_zeros((n, n, 2, b, c))
        j = self._j0
        stacked[0, :, 0] = paired[:, j, j].transpose(0, 1)
        d, j = self._dv, self._jv
        fwd, bwd = paired[:, j, j+d], paired[:, j+d, j]
        stacked[d, j, 0] = ((fwd + bwd) / math.sqrt(2)).transpose(0, 1)
        stacked[d, j, 1] = ((fwd - bwd) * (1j / math.sqrt(2))).transpose(0, 1)
        out = (self._f_pad @ stacked.reshape(n, n, -1)).reshape(n, n, 2, b, c)
        rows = out[self._d_out, self._r_out, self._t_out]
        return rows.transpose(0, 1).reshape(b, self.n_fields)


class TorchContactMeasurement:
    def __init__(self, n, g, device=None):
        self.device = _device(device)
        ref = ContactMeasurement(n, g)
        self.n, self.g = n, g
        self.metric = _metric(n, self.device)
        self.eye = torch.eye(2*n, dtype=COMPLEX, device=self.device)
        self.quartets = torch.tensor(ref.quartets, device=self.device)
        self.weights = torch.tensor(ref.weights, device=self.device)

    def __call__(self, rho_up):
        ru = torch.as_tensor(rho_up, dtype=COMPLEX, device=self.device)
        n = self.n
        if ru.ndim != 3 or ru.shape[1:] != (2*n, 2*n) or len(ru) == 0:
            raise ValueError("expected (chains, 2*n, 2*n)")
        rd = self.eye - _dual(ru, self.metric)
        up, dn = (r.reshape(-1, n, 2, n, 2).transpose(2, 3) for r in (ru, rd))
        charge = _trace(up) + _trace(dn)
        energy = ru.new_zeros(len(ru))
        chunk = max(1, 16 * 1024**2 // (len(ru) * 16 * 24))
        for start in range(0, len(self.weights), chunk):
            part = slice(start, start + chunk)
            a, b, c, d = self.quartets[:, part]
            density = charge[:, c, a] * charge[:, d, b]
            for r in (up, dn):
                density -= _pair_trace(r[:, d, a], r[:, c, b])
            pairing = (up[:, c, a] * dn[:, d, b].flip((-1, -2))).sum((-1, -2))
            energy += ((density - self.g * pairing) * self.weights[part]).sum(-1)
        mu, md = self.metric[:, None] * ru, self.metric[:, None] * rd
        m2 = (_trace(mu-md)**2 + 2*n - _pair_trace(mu, mu) - _pair_trace(md, md)) / n**2
        return torch.stack((energy.real, m2.real), dim=-1)


@lru_cache(maxsize=16)
def _harmonics(n, device, avg_spatial):
    """Y acts on orbitals with identity in valley space. Include both M signs."""
    modes = []
    for ell, bands in spherical_harmonic_bands(n).items():
        matrices = []
        for m, vec in bands if avg_spatial else bands[:1]:
            y = torch.diag(torch.tensor(vec, dtype=COMPLEX, device=device), -m)
            y = torch.kron(y, torch.eye(2, dtype=COMPLEX, device=device))
            matrices.append(y)
            if m:
                matrices.append(y.mT)
        modes.append((matrices, 2*ell+1 if avg_spatial else 1))
    return modes


def _multipoles(rho_up, avg_spatial, max_ell, transverse):
    ru = torch.as_tensor(rho_up, dtype=COMPLEX)
    if ru.ndim != 3 or ru.shape[1] != ru.shape[2] or not ru.shape[1] or ru.shape[1] % 2:
        raise ValueError("expected a batch of square densities of dimension 2*n")
    n, device = ru.shape[-1] // 2, _device(ru.device)
    metric = _metric(n, device)
    eye = torch.eye(2*n, dtype=COMPLEX, device=device)
    rd = eye - _dual(ru, metric)
    gu, gd = eye - ru, eye - rd
    para, perp = [], []
    for matrices, denom in _harmonics(n, device, avg_spatial)[:max_ell+1]:
        longitudinal = spin_flip = 0.
        for y in matrices:
            op = y * metric
            yu, yd = op @ ru, op @ rd
            xg, yg = op.mT @ gu, op.mT @ gd
            disc = _pair_trace(op, ru-rd) * _pair_trace(op.mT, ru-rd)
            longitudinal += disc + _pair_trace(xg, yu) + _pair_trace(yg, yd)
            if transverse:
                spin_flip += _pair_trace(yg, yu) + _pair_trace(xg, yd)
        para.append(longitudinal.real / (n*n*denom))
        if transverse:
            perp.append(spin_flip.real / (n*n*denom))
    return torch.stack(para + perp, dim=-1)


def torch_multipole_qmc(rho_up, avg_spatial=True):
    return _multipoles(rho_up, avg_spatial, 2, True)


def torch_angular_qmc(rho_up):
    return _multipoles(rho_up, False, 1, False)


def _factor(matrix, stabilization):
    if stabilization == "udv":
        # Only the square occupied-space factor enters SVD. At N <= 32 it
        # fits the small-matrix batched CUDA kernel even when 2*N exceeds 32.
        q0, r0 = torch.linalg.qr(matrix, mode="reduced")
        u_r, s, vh = torch.linalg.svd(r0, full_matrices=False)
        if not ((s > 0) & torch.isfinite(s)).all():
            raise FloatingPointError("nonpositive or nonfinite slice singular value")
        return q0 @ u_r, s.unsqueeze(-1) * vh, s.log().sum(-1)
    if stabilization == "qr":
        q, r = torch.linalg.qr(matrix)
        diag = r.diagonal(dim1=-2, dim2=-1).abs()
        if not ((diag > 0) & torch.isfinite(diag)).all():
            raise FloatingPointError("nonpositive or nonfinite slice QR diagonal")
        return q, r, diag.log().sum(-1)
    raise ValueError("stabilization must be udv or qr")


def _left_stack(layers, trial, stabilization):
    left, scales = [trial], [trial.real.new_zeros(len(trial))]
    for t in reversed(range(len(layers))):
        q, _, scale = _factor(layers[t].mH @ left[-1], stabilization)
        left.append(q)
        scales.append(scales[-1] + scale)
    return left[::-1], scales[::-1]


def _right_stack(layers, trial, stabilization):
    right, transitions = [trial], []
    for layer in layers:
        q, g, _ = _factor(layer @ right[-1], stabilization)
        right.append(q)
        transitions.append(g)
    return right, transitions


def _qr_logabsdet(matrix):
    diag = torch.linalg.qr(matrix, mode="r").R.diagonal(dim1=-2, dim2=-1).abs()
    if not ((diag > 0) & torch.isfinite(diag)).all():
        raise FloatingPointError("singular or nonfinite target overlap determinant")
    return diag.log().sum(-1)


def _logabsdet(matrix):
    """Compute log|det(matrix)| and enforce nonsingularity on all CUDA architectures."""
    if matrix.is_cuda and torch.cuda.get_device_capability(matrix.device) < (8, 0):
        return _qr_logabsdet(matrix)
    try:
        res = torch.linalg.slogdet(matrix)
    except RuntimeError as exc:
        if "no kernel image" not in str(exc).lower():
            raise
        return _qr_logabsdet(matrix)
    if not ((res.sign != 0) & torch.isfinite(res.sign) & torch.isfinite(res.logabsdet)).all():
        raise FloatingPointError("singular or nonfinite target overlap determinant")
    return res.logabsdet


def _solve(a, b):
    """Solve a @ x = b, falling back to Householder QR + triangular solve if needed."""
    try:
        return torch.linalg.solve(a, b)
    except RuntimeError as exc:
        if "no kernel image" not in str(exc).lower():
            raise
        q, r = torch.linalg.qr(a, mode="reduced")
        diag = r.diagonal(dim1=-2, dim2=-1).abs()
        if not ((diag > 0) & torch.isfinite(diag)).all():
            raise FloatingPointError("singular linear system in QR solve")
        return torch.linalg.solve_triangular(r, q.mH @ b, upper=True)


def _coordinates(left, right):
    _check_cut_overlap(left, right)
    return _solve(left.mH @ right, left.mH)


def _check_cut_overlap(left, right, *, normalized=True):
    """Reject unresolved principal angles, including uniformly tiny overlaps.

    A condition number alone misses a scalar times a unitary matrix.  Check
    the absolute smallest singular value between orthonormal subspaces.
    """
    if not normalized:
        left = torch.linalg.qr(left, mode="reduced")[0]
        right = torch.linalg.qr(right, mode="reduced")[0]
    overlap = left.mH @ right
    if not torch.isfinite(overlap).all():
        raise FloatingPointError("nonfinite two-sided projector overlap")
    smallest = torch.linalg.svdvals(overlap)[..., -1]
    if not (smallest > math.sqrt(torch.finfo(REAL).eps)).all():
        raise FloatingPointError("unresolved two-sided projector principal angle")


class TorchPropagatorCache:
    """Stabilized spin subspaces and displaced Green functions for one configuration."""

    def __init__(self, layers, *, stabilization="udv", left_up=None, right_qr_up=None):
        layers = torch.as_tensor(layers, dtype=COMPLEX)
        device = _device(layers.device)
        self.slices, self.chains, dim, _ = layers.shape
        self.metric = _metric(dim//2, device)
        self.eye = torch.eye(dim, dtype=COMPLEX, device=device)
        trials = [self.eye[:, v::2].expand(self.chains, -1, -1) for v in (0, 1)]
        self.q_up, self.g_up = (right_qr_up if right_qr_up is not None else
                                _right_stack(layers, trials[0], stabilization))
        self.l_up = (left_up if left_up is not None else
                     _left_stack(layers, trials[0], stabilization)[0])
        self.q_dn, self.g_dn = _right_stack(layers, trials[1], stabilization)
        self.l_dn, _ = _left_stack(layers, trials[1], stabilization)
        for t in range(self.slices + 1):
            _check_cut_overlap(self.l_up[t], self.q_up[t])
            _check_cut_overlap(self.l_dn[t], self.q_dn[t])
        self._densities = {}

    def equal_time(self, t):
        if t not in self._densities:
            ru = self.q_up[t] @ _coordinates(self.l_up[t], self.q_up[t])
            self._densities[t] = ru, self.eye - _dual(ru, self.metric)
        return self._densities[t]

    def iter_pairs(self, pairs):
        by_end = {}
        for t1, t2 in pairs:
            if not 0 <= t1 <= t2 <= self.slices:
                raise ValueError("invalid time pair")
            by_end.setdefault(t2, set()).add(t1)
        for t2, targets in sorted(by_end.items()):
            ru2, rd2 = self.equal_time(t2)
            xu = _coordinates(self.l_up[t2], self.q_up[t2])
            xd = _coordinates(self.l_dn[t2], self.q_dn[t2])
            for t in range(t2, min(targets)-1, -1):
                if t < t2:
                    xu = _solve(self.g_up[t], xu)
                    xd = _solve(self.g_dn[t], xd)
                    if not (torch.isfinite(xu).all() and torch.isfinite(xd).all()):
                        raise FloatingPointError("nonfinite displaced projector transport")
                if t in targets:
                    hu, hd = (ru2, rd2) if t == t2 else (self.q_up[t] @ xu, self.q_dn[t] @ xd)
                    yield (t, t2), (*self.equal_time(t), ru2, rd2, hu, hd,
                                    _dual(hd, self.metric), _dual(hu, self.metric))

    def displaced_pair(self, t1, t2):
        return next(self.iter_pairs([(t1, t2)]))[1]


class TorchCorrelatorEvaluator:
    """Batched Wick contractions in the CPU estimator's operator basis."""

    def __init__(self, n, g, device=None, *, avg_spatial=True):
        self.n = n
        self.device = _device(device)
        self.metric = _metric(n, self.device)
        self.harmonics = _harmonics(n, self.device, avg_spatial)
        ref = CorrelatorEstimator(n, g, avg_spatial=avg_spatial)
        self.singlet_labels = ref.singlet_labels
        self.p = torch.tensor(ref._p_val, device=self.device)
        self.partner = torch.tensor(ref._b_for_a, device=self.device)
        groups = [m for m in (ref.v0_modes, ref.v2_modes, ref.v4_modes) if m]
        # Rows select the singlet operators and the quadrupole-weighted V0 stress.
        weights = np.zeros((len(groups) + int(n >= 2), ref.k_modes))
        start = 0
        for row, modes in enumerate(groups):
            weights[row, start:start+len(modes)] = 1.
            start += len(modes)
        if n >= 2:
            weights[-1, :ref.n_v0] = ref.stress_w
        self.weights = torch.tensor(weights, dtype=COMPLEX, device=self.device)

        # A pair mode conserves a+b=c+d. Its effective one-body operator maps
        # each orbital diagonal to itself, reversing both valley indices.
        kernel = np.zeros((n, len(weights), n, n))
        for k, (total, lo, hi, _) in enumerate(sum(groups, [])):
            a, c = np.meshgrid(np.arange(lo, hi), np.arange(lo, hi), indexing="ij")
            for row in np.flatnonzero(weights[:, k]):
                kernel[(c-a) % n, row, a, total-c] += (
                    weights[row, k] * ref._p_val[k, a] * ref._p_val[k, c])
        self.kernel = torch.tensor(kernel.reshape(n, -1, n), dtype=COMPLEX, device=self.device)
        self.i = torch.arange(n, device=self.device)
        self.j = (self.i[:, None] + self.i) % n   # [diagonal offset, orbital]
        self.offset = (self.i[None, :] - self.i[:, None]) % n

    def _effective(self, rho):
        b, n = len(rho), self.n
        blocks = rho.reshape(b, n, 2, n, 2).transpose(2, 3)
        diagonals = blocks[:, self.i, self.j].transpose(-1, -2).flip((-1, -2))
        rhs = diagonals.permute(1, 2, 0, 3, 4).reshape(n, n, b*4)
        meff = (self.kernel @ rhs).reshape(n, -1, n, b, 2, 2)
        # Unpack [offset, operator, orbital] to [batch, operator, row, col].
        blocks = meff[self.offset, :, self.i[:, None]].permute(3, 2, 0, 4, 1, 5)
        return blocks.reshape(b, -1, 2*n, 2*n)

    def _ladder_half(self, up, down):
        b, n, k = len(up), self.n, len(self.p)
        up, down = (x.reshape(b, n, 2, n, 2) for x in (up, down))
        result = up.new_zeros((b, k, k))
        # Tile Hahn modes to bound the largest gather at large N.
        tile = max(1, (128 * 1024**2) // (b*n*n*16))
        for v in range(2):
            for w in range(2):
                u, d = up[:, :, v, :, w], down[:, :, 1-v, :, 1-w]
                for a in range(0, k, tile):
                    rows = slice(a, a+tile)
                    left = (self.p[rows, :, None] * d[:, self.partner[rows], :]).flatten(2)
                    for col in range(0, k, tile):
                        cols = slice(col, col+tile)
                        right = u[:, :, self.partner[cols]].transpose(1, 2)
                        right = (right * self.p[cols, None, :]).flatten(2)
                        result[:, rows, cols] += left @ right.mT
        return result

    def _pair_channels(self, greens):
        ru1, rd1, ru2, rd2, hu, hd, gu, gd = greens
        mu1, md1, mu2, md2 = map(self._effective, greens[:4])
        o1, o2 = _pair_trace(mu1, rd1[:, None]), _pair_trace(mu2, rd2[:, None])
        ladder = self._ladder_half(gu, gd) * self._ladder_half(hu, hd).mT
        values = o2[:, :, None] * o1[:, None, :] + self.weights @ ladder @ self.weights.mT
        for m2, g, m1, h in ((mu2, gd, mu1, hd), (md2, gu, md1, hu)):
            left, right = m2 @ g[:, None], m1 @ h[:, None]
            values += left.flatten(2) @ right.mT.flatten(2).mT
        return values.real, o2.real, o1.real

    def evaluate_pair(self, greens):
        ru1, rd1, ru2, rd2, hu, hd, gu, gd = greens
        two, end, start = {}, {}, {}
        tz = self.metric
        spin_names = ("phi_perp", "dphi", "ddphi")
        for ell, (matrices, denom) in enumerate(self.harmonics):
            if ell == 2 and self.n < 3:
                continue
            spin = current = tensor = 0.
            for g, h in ((gu, hd), (gd, hu)):
                gz = tz[:, None] * g * tz
                base = gz @ h
                for y in matrices:
                    yd_g, y_h = y.mT @ gz, y @ h
                    spin += _pair_trace(yd_g, y_h)
                    if ell:
                        current += _pair_trace(y.mT @ g, y_h)
                    if ell == 0:
                        tensor += _trace(base)**2 - _pair_trace(base, base)
                    elif ell == 1:
                        l0, zl, ll = yd_g @ h, gz @ y_h, yd_g @ y_h
                        tensor += 0.5 * (_trace(l0)*_trace(zl) + _trace(ll)*_trace(base)
                                         - _pair_trace(ll, base) - _pair_trace(l0, zl))
            two[spin_names[ell]] = spin.real / denom
            if ell:
                two[("current_J", "dJ")[ell-1]] = current.real / denom
            if ell < 2:
                two[("tensor_T", "dT")[ell]] = tensor.real / denom

            name = ("phi_para", "dphi_para", "rho_odd_L2")[ell]
            vec = matrices[0].diagonal()
            sign = 1 if ell == 2 else -1
            if sign == -1:
                vec = vec * tz
            o1 = ((ru1 + sign*rd1).diagonal(dim1=-2, dim2=-1) * vec).sum(-1)
            o2 = ((ru2 + sign*rd2).diagonal(dim1=-2, dim2=-1) * vec).sum(-1)
            conn = _pair_trace(vec[:, None]*gu, vec[:, None]*hu)
            conn += _pair_trace(vec[:, None]*gd, vec[:, None]*hd)
            two[name], end[name], start[name] = (o2*o1 + conn).real, o2.real, o1.real

        matrix, o2, o1 = self._pair_channels(greens)
        k = len(self.singlet_labels)
        two["singlet_S"], end["singlet_S"], start["singlet_S"] = (
            matrix[:, :k, :k], o2[:, :k], o1[:, :k])
        if self.n >= 2:
            two["stress_Tmn"], end["stress_Tmn"], start["stress_Tmn"] = (
                matrix[:, -1, -1], o2[:, -1], o1[:, -1])
        return two, end, start


_MEANS = ("means_2pt", "means_1pt_t2", "means_1pt_t1", "means_1pt_by_time")


class TorchCorrelatorAccumulator:
    """Deterministic-weight chain sums, with one VEV per distinct time per sweep."""

    def __init__(self, n, g, slices, dt, tau_steps, device=None, *,
                 n_anchors=1, min_buffer=0, avg_spatial=True):
        self.unique_pairs, self.step_map = build_time_pairs(
            slices, tau_steps, n_anchors=n_anchors, min_buffer=min_buffer)
        self.estimator = TorchCorrelatorEvaluator(n, g, device, avg_spatial=avg_spatial)
        self.unique_times = sorted({t for pair in self.unique_pairs for t in pair})
        self.time_index = {t: i for i, t in enumerate(self.unique_times)}
        steps = sorted(self.step_map)
        self.lag_index = {d: i for i, d in enumerate(steps)}
        self.meta = dict(n=n, slices=slices, theta=slices*dt, dt=dt, n_anchors=n_anchors,
                         min_buffer=min_buffer, tau_steps=steps, taus=[d*dt for d in steps],
                         unique_times=self.unique_times, singlet_labels=self.estimator.singlet_labels,
                         step_map={d: list(map(list, pairs)) for d, pairs in self.step_map.items()},
                         min_exterior_buffer_tau=dt*min(min(t, slices-u) for t, u in self.unique_pairs))
        self.sums = {key: {} for key in _MEANS}
        self.count = 0

    def _add(self, key, values, index, n_bins, weight):
        for name, x in values.items():
            buf = self.sums[key]
            if name not in buf:
                buf[name] = x.new_zeros((len(x), n_bins, *x.shape[1:]))
            buf[name][:, index].add_(x, alpha=weight)

    def accumulate(self, layers, *, stabilization="udv", left_up=None, right_qr_up=None):
        cache = TorchPropagatorCache(layers, stabilization=stabilization,
                                    left_up=left_up, right_qr_up=right_qr_up)
        seen = set()
        for (t1, t2), greens in cache.iter_pairs(self.unique_pairs):
            two, end, start = self.estimator.evaluate_pair(greens)
            d = t2-t1
            for key, values in zip(_MEANS, (two, end, start)):
                self._add(key, values, self.lag_index[d], len(self.step_map), 1./len(self.step_map[d]))
            for t, values in ((t1, start), (t2, end)):
                if t not in seen:
                    self._add(_MEANS[-1], values, self.time_index[t], len(self.time_index), 1.)
                    seen.add(t)
        self.count += 1

    def export_chain_means(self):
        if not self.count:
            raise ValueError("no correlator measurements accumulated")
        result = dict(self.meta, count=self.count)
        for key, sums in self.sums.items():
            result[key] = {}
            for name, total in sums.items():
                arr = (total/self.count).cpu().numpy()
                if not np.isfinite(arr).all():
                    raise FloatingPointError("nonfinite correlator in " + name)
                result[key][name] = arr
        chains = len(next(iter(result["means_2pt"].values())))
        result["chain_weights"] = np.full(chains, self.count, dtype=float)
        result["chain_weights_xf"] = np.frexp(result["chain_weights"])
        return result


def _target(channels, left, right, layer, fields, mala):
    propagated = layer @ right
    # left is already an orthonormal stack basis; normalize only the new side.
    _check_cut_overlap(left, torch.linalg.qr(propagated, mode="reduced")[0])
    overlap = left.mH @ propagated
    log_weight = 2 * _logabsdet(overlap)
    drift = None
    if mala:
        kernel = propagated @ _solve(overlap, left.mH)
        drift = 2 * channels.traces(kernel).real - fields
    return log_weight, drift


def _check_sweep(trial, right, right_mid, scale, scale_mid, left, scales, rho):
    mid = len(left)//2
    ld0 = scales[0] + _logabsdet(left[0].mH @ trial)
    ldm = scales[mid] + scale_mid + _logabsdet(left[mid].mH @ right_mid)
    lde = scale + _logabsdet(trial.mH @ right)
    cross = torch.maximum((ld0-ldm).abs(), (lde-ldm).abs()).max()
    idem = (rho @ rho - rho).abs().max()
    cross, idem = torch.stack((cross, idem)).tolist()
    if not cross <= 1e-5:
        raise FloatingPointError(f"cross-slice log determinant error {cross:.3e}")
    if not idem <= 1e-7:
        raise FloatingPointError(f"midpoint projector idempotency error {idem:.3e}")
    return cross, idem


def _clock(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return perf_counter()


def _run_chunk(channels, contact, theta, slices, warmup, sweeps, chains, rng, step,
               method, stabilization, angular, multipoles, tau_steps, measure_every,
               n_anchors, min_buffer, avg_spatial, auto_tune_step):
    device, n = channels.device, channels.n
    opts = dict(dtype=REAL, device=device)
    fields = torch.randn((slices, chains, channels.n_fields), generator=rng, **opts)
    layers = torch.empty((slices, chains, 2*n, 2*n), device=device, dtype=COMPLEX)
    for t in range(slices):
        layers[t] = torch.linalg.matrix_exp(channels.assemble(fields[t]))
    trial = contact.eye[:, ::2].expand(chains, -1, -1)
    left, _ = _left_stack(layers, trial, stabilization)
    mala = method == "mala"
    steps = torch.full((chains, 1), step, **opts)
    accepts = torch.zeros(chains, **opts)
    acc = (TorchCorrelatorAccumulator(n, contact.g, slices, theta/slices, tau_steps, device,
                                      n_anchors=n_anchors, min_buffer=min_buffer,
                                      avg_spatial=avg_spatial) if tau_steps else None)
    samples = {"samples": []}
    if multipoles:
        samples["multipoles"] = []
    if angular:
        samples["angular"] = []
    update_time = corr_time = cross_max = idem_max = 0.
    tune_end = int(0.6 * warmup) if auto_tune_step else 0
    for sweep in range(warmup + sweeps):
        start = _clock(device)
        record = acc is not None and sweep >= warmup and (sweep-warmup) % measure_every == 0
        right, scale = trial, torch.zeros_like(accepts)
        sweep_accept = torch.zeros_like(accepts)
        memory = None if mala else (1-steps.square()).sqrt()
        half_var = 0.5 * steps.square()
        rights, factors = [trial], []
        for t in range(slices):
            old = fields[t]
            old_weight, drift = _target(channels, left[t+1], right, layers[t], old, mala)
            forward = steps * torch.randn(old.shape, generator=rng, **opts)
            candidate = old + half_var*drift + forward if mala else memory*old + forward
            proposal = torch.linalg.matrix_exp(channels.assemble(candidate))
            new_weight, new_drift = _target(channels, left[t+1], right, proposal, candidate, mala)
            ratio = new_weight - old_weight
            if mala:
                reverse = old - candidate - half_var*new_drift
                ratio += 0.5 * (old.square() - candidate.square()).sum(-1)
                ratio += ((forward.square()-reverse.square()) / (4*half_var)).sum(-1)
            if not torch.isfinite(ratio).all():
                raise FloatingPointError("nonfinite Metropolis log ratio")
            accepted = torch.rand(chains, generator=rng, **opts).log() < ratio
            fields[t] = torch.where(accepted[:, None], candidate, old)
            layers[t] = torch.where(accepted[:, None, None], proposal, layers[t])
            sweep_accept += accepted
            right, factor, increment = _factor(layers[t] @ right, stabilization)
            scale = scale + increment
            if record:
                rights.append(right)
                factors.append(factor)
            if t+1 == slices//2:
                right_mid, scale_mid = right, scale
        left, scales = _left_stack(layers, trial, stabilization)
        rho = right_mid @ _coordinates(left[slices//2], right_mid)
        cross, idem = _check_sweep(trial, right, right_mid, scale, scale_mid, left, scales, rho)
        cross_max, idem_max = max(cross, cross_max), max(idem, idem_max)
        update_time += _clock(device) - start
        if sweep < tune_end:
            gain = 0.35 / math.sqrt(sweep+4)
            target = 0.57 if mala else 0.45
            steps = (steps * (gain*(sweep_accept[:, None]/slices-target)).exp()).clamp(
                0.03, 2.5 if mala else 0.995)
        if sweep >= warmup:
            accepts += sweep_accept
            samples["samples"].append(contact(rho).cpu().numpy())
            if angular:
                samples["angular"].append(torch_angular_qmc(rho).cpu().numpy())
            if multipoles:
                samples["multipoles"].append(torch_multipole_qmc(rho, avg_spatial).cpu().numpy())
        if record:
            start = _clock(device)
            acc.accumulate(layers, stabilization=stabilization, left_up=left,
                           right_qr_up=(rights, factors))
            corr_time += _clock(device) - start
    result = {key: np.stack(rows) for key, rows in samples.items()}
    if not all(np.isfinite(arr).all() for arr in result.values()):
        raise FloatingPointError("nonfinite midpoint measurement")
    result.update(acceptance=(accepts/(slices*sweeps)).tolist(), steps=steps.flatten().tolist(),
                  update_time=update_time, corr_time=corr_time, cross=cross_max, idem=idem_max,
                  pair_count=acc.count*len(acc.unique_pairs)*chains if acc else 0,
                  corr=acc.export_chain_means() if acc else None)
    return result


@torch.no_grad()
def run_gpu(
    n, g, theta, slices, warmup, sweeps, chains,
    seed=0, step=0.5, method="pcn", stabilization="udv",
    device=None, chunk_chains=None,
    angular=False, multipoles=True, correlator_tau_steps=None,
    measure_every=2, n_anchors=3, min_buffer=0, avg_spatial=True,
    auto_tune_step=True,
):
    """Run independent chains, transferring only measurement arrays for CPU statistics.

    Kernel times are synchronized wall milliseconds per chain-operation, summed
    over sequential chunks. Initialization and host inference are excluded.
    """
    chunk = chains if chunk_chains is None else chunk_chains
    for name, value, minimum in (("n", n, 1), ("chains", chains, 2), ("slices", slices, 2),
                                 ("warmup", warmup, 0), ("sweeps", sweeps, 1),
                                 ("chunk_chains", chunk, 1), ("measure_every", measure_every, 1)):
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if slices % 2 or method not in ("mala", "pcn") or stabilization not in ("udv", "qr"):
        raise ValueError("require even slices, method pcn/mala, and stabilization udv/qr")
    if (not math.isfinite(step) or step < math.sqrt(2*np.finfo(float).tiny)
            or step > math.sqrt(np.finfo(float).max/2) or (method == "pcn" and step > 1)):
        raise ValueError("invalid proposal step")
    n, slices, chains, warmup, sweeps = map(int, (n, slices, chains, warmup, sweeps))
    device = _device(device)
    start = _clock(device)
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
    dt = float(theta)/slices
    channels = TorchBandedChannels(n, g, dt, device)
    contact = TorchContactMeasurement(n, g, device)
    steps = [] if correlator_tau_steps is None else list(correlator_tau_steps)
    if steps:
        build_time_pairs(slices, steps, n_anchors=n_anchors, min_buffer=min_buffer)
    chunks = []
    offsets = range(0, chains, chunk)
    seeds = np.random.SeedSequence(seed).spawn(len(offsets))
    for offset, child in zip(offsets, seeds):
        rng = torch.Generator(device=device)
        rng.manual_seed(int(child.generate_state(1, dtype=np.uint64)[0]))
        chunks.append(_run_chunk(
            channels, contact, theta, slices, warmup, sweeps, min(chunk, chains-offset), rng,
            step, method, stabilization, angular, multipoles, steps, measure_every, n_anchors,
            min_buffer, avg_spatial, auto_tune_step))

    def merged(key):
        return np.concatenate([c[key] for c in chunks], axis=1)

    acceptance = [x for c in chunks for x in c["acceptance"]]
    tuned = [x for c in chunks for x in c["steps"]]
    pairs = sum(c["pair_count"] for c in chunks)
    result = dict(n=n, g=float(g), theta=float(theta), dt=dt, slices=slices, warmup=warmup,
                  sweeps=sweeps, chains=chains, method=method, stabilization=stabilization,
                  seed=int(seed), backend="torch", step=float(step), bridge_weight=0.,
                  chunk_chains=int(min(chunk, chains)), device=str(device),
                  device_name=(torch.cuda.get_device_name(device) if device.type == "cuda"
                               else platform.processor() or "CPU"),
                  peak_cuda_mem_mib=(torch.cuda.max_memory_allocated(device)/1024**2
                                     if device.type == "cuda" else 0.),
                  acceptance=float(np.mean(acceptance)), acceptance_by_chain=acceptance,
                  tuned_step=float(np.mean(tuned)), tuned_step_mean=float(np.mean(tuned)),
                  tuned_step_by_chain=tuned,
                  slice_update_ms_per_chain=1000*sum(c["update_time"] for c in chunks) /
                  ((sweeps+warmup)*slices*chains),
                  correlator_ms_per_pair_per_chain=(1000*sum(c["corr_time"] for c in chunks)
                                                    / pairs if pairs else 0.),
                  cross_slice_max_err=max(c["cross"] for c in chunks),
                  idempotency_max_err=max(c["idem"] for c in chunks))
    result.update(_measurement_summary(merged("samples")))
    if angular:
        result.update(summarize_angular(merged("angular")))
    if multipoles:
        result["multipoles"] = summarize_multipoles(merged("multipoles"))
    if pairs:
        raw = dict(chunks[0]["corr"])
        for key in _MEANS:
            raw[key] = {name: np.concatenate([c["corr"][key][name] for c in chunks])
                        for name in raw[key]}
        raw["chain_weights"] = np.concatenate([c["corr"]["chain_weights"] for c in chunks])
        raw["chain_weights_xf"] = np.frexp(raw["chain_weights"])
        result["correlators"] = summarize_correlators(raw, deterministic_weights=True)
    result["wall_seconds"] = _clock(device) - start
    return result
