"""Batched FP64 projector AFQMC aligned with the CPU full-space QR & bridge engine.

Time is sequential and chains share FP64/complex128 tensor kernels. By default,
propagation uses the same full-space block QR tangent-cocycle error bound
(TorchFrameTransport), single-layer J-pseudo-unitary check, absolute cut-overlap
singularity guard, unitary two-bridge importance sampling (bridge_weight >= 0),
exponent-normalized weighted correlator accumulation, centered single-anchor
insertion geometry (n_anchors = 1), and adaptive cross-slice determinant
consistency check as the audited CPU engine. Optional "udv" and "qr" modes
remain available for controlled comparisons.
"""

from copy import copy
from functools import lru_cache
import math
import platform
from time import perf_counter

import numpy as np
import torch

from ._xfloat import xf_add, xf_to_float
from .afqmc import (
    _bridge_weight_log_scale,
    _make_unitary_bridges,
    _measurement_summary,
)
from .angular import spherical_harmonic_bands, summarize_angular, summarize_multipoles
from .banded import BandedChannels
from .contact_measure import ContactMeasurement
from .correlators import CorrelatorEstimator, build_time_pairs, summarize_correlators
from .stabilization import MAX_CERTIFIED_RADIUS


REAL = torch.float64
COMPLEX = torch.complex128
_EPS = float(torch.finfo(REAL).eps)
_TINY = float(torch.finfo(REAL).tiny)
_ROOT_EPS = math.sqrt(_EPS)
_LOG_EPS = math.log(_EPS)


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


def _norm_bound(a):
    """Upper bound for spectral norm (exact for a scalar), matching stabilization._norm_bound."""
    a_abs = a.abs()
    one = a_abs.sum(dim=-2).amax(dim=-1)
    inf = a_abs.sum(dim=-1).amax(dim=-1)
    frob = torch.linalg.matrix_norm(a, ord="fro")
    return torch.minimum(one.sqrt() * inf.sqrt(), frob)


def _log_volume(factor):
    pivots = factor.diagonal(dim1=-2, dim2=-1).abs()
    if not ((pivots > 0) & torch.isfinite(pivots)).all():
        raise FloatingPointError("singular or nonfinite diagonal in block QR")
    return pivots.log().sum(dim=-1)


def _check_layers(layers, metric):
    """Check the model's J-pseudo-unitary identity on individual, unmultiplied layers."""
    slices, chains, dim, _ = layers.shape
    diag_metric = torch.diag(metric.to(COMPLEX))
    thresh = 64.0 * dim * _EPS
    # Account for the Gram matrix, residual and norm workspace, not only B.
    chunk = max(1, (64 * 1024**2) // max(1, 4 * chains * dim * dim * 16))
    bad = torch.zeros((), dtype=torch.bool, device=layers.device)
    for start in range(0, slices, chunk):
        part = layers[start:start + chunk]
        gram = part.mH @ (metric[:, None] * part)
        error = _norm_bound(gram - diag_metric)
        scale = (part.real.square() + part.imag.square()).sum(dim=(-2, -1))
        bad = bad | (~torch.isfinite(error)).any() | (~torch.isfinite(scale)).any() | (error > thresh * scale).any()
    if bad.item():
        raise FloatingPointError("layer violates the J-pseudo-unitary transfer identity")


def _overlap_error(scale, left_radius, right_radius, reference):
    """Enclose a contraction using the two incoming frame certificates."""
    rl = torch.as_tensor(_ROOT_EPS if left_radius is None else left_radius,
                         dtype=REAL, device=reference.device)
    rr = torch.as_tensor(_ROOT_EPS if right_radius is None else right_radius,
                         dtype=REAL, device=reference.device)
    if not (torch.isfinite(rl).all() & torch.isfinite(rr).all()
            & (rl >= 0).all() & (rr >= 0).all()).item():
        raise FloatingPointError("invalid projector frame radius")
    scale = torch.as_tensor(scale, dtype=REAL, device=reference.device)
    delta = (rl + rr + rl * rr + 32.0 * reference.shape[-1] * _EPS) * scale
    if not (torch.isfinite(delta).all() & (scale >= 0).all()).item():
        raise FloatingPointError("invalid occupied overlap error budget")
    return delta


def _check_overlap(overlap, scale, *, left_radius=None, right_radius=None,
                   message="unresolved occupied overlap at a projector cut"):
    """Distance to singularity relative to pre-contraction operand norm scale."""
    if not torch.isfinite(overlap).all():
        raise FloatingPointError("nonfinite occupied overlap")
    minimum = torch.linalg.svdvals(overlap)[..., -1]
    bound = _overlap_error(scale, left_radius, right_radius, overlap)
    if ((~torch.isfinite(minimum)) | (~torch.isfinite(bound)) | (bound < 0) | (minimum <= bound)).any().item():
        raise FloatingPointError(message)


def _certified_radius(a0, a2):
    """Same outward-rounded strict small-root test as the NumPy transport."""
    device = a0.device if isinstance(a0, torch.Tensor) else (
        a2.device if isinstance(a2, torch.Tensor) else torch.device("cpu"))
    a0 = torch.as_tensor(a0, dtype=REAL, device=device)
    a2 = torch.as_tensor(a2, dtype=REAL, device=device)
    inf = torch.full_like(a0, math.inf)
    disc = torch.nextafter(4.0 * a0 * a2, inf)
    denom = 1.0 + torch.sqrt(torch.clamp(1.0 - disc, min=0.0))
    radius = torch.nextafter((2.0 * (1. + 4.*_EPS)) * a0 / denom, inf)
    valid = ((a0 >= 0) & (a2 >= 0) & (disc < 1.0)
             & (radius < MAX_CERTIFIED_RADIUS) & (2.0 * a2 * radius < 1.0))
    if not valid.all().item():
        raise FloatingPointError("full-space projector transport cannot resolve transverse roundoff "
                                 "(no strict contraction within the graph radius cutoff)")
    return radius


def _frob(a):
    return torch.linalg.matrix_norm(a, ord="fro")


class TorchFrameTransport:
    """Binary64 full-space QR with the NumPy prefix Banach certificate."""

    def __init__(self, trial):
        n = trial.shape[-1]
        if trial.shape[-2] != 2*n or trial.dtype not in (REAL, COMPLEX):
            raise ValueError("full-space QR requires a binary64 half-dimensional frame")
        self.q = trial
        self.v = torch.linalg.qr(trial, mode="complete")[0][..., n:]
        self.eye = torch.eye(n, dtype=trial.dtype, device=trial.device)
        self.full_eye = torch.eye(2*n, dtype=trial.dtype, device=trial.device)
        batch_shape = trial.shape[:-2]
        self.p = torch.zeros(batch_shape + (n, n), dtype=trial.dtype, device=trial.device)
        self.s = torch.zeros_like(self.p)
        self.radius = torch.zeros(batch_shape, dtype=REAL, device=trial.device)
        self.p_norm = self.s_norm = self.radius
        self.gain = self.linear = self.quadratic = self.radius
        self.slack = 64. * n * n * _EPS
        if self.slack >= 1.e-3:
            raise FloatingPointError("full-space QR roundoff model exceeded")
        self._check_basis(torch.cat((self.q, self.v), dim=-1))

    def _check_basis(self, full):
        defect = _frob(full.mH @ full - self.full_eye)
        if not (defect <= self.slack).all().item():
            raise FloatingPointError("full-space QR frame lost orthogonality")
        return defect

    def _update(self, weight, linear, quadratic):
        inflate = 1. + self.slack
        self.p_norm = _frob(self.p) * inflate
        self.s_norm = _frob(self.s) * inflate
        gain = self.p_norm.sqrt() * self.s_norm.sqrt() * inflate
        self.gain = torch.maximum(self.gain, gain)
        self.linear = torch.maximum(self.linear, linear / weight)
        self.quadratic = torch.maximum(self.quadratic, quadratic / weight)
        a = self.gain
        b = self.gain * self.linear * inflate
        c = self.gain * self.quadratic * inflate
        denom = torch.clamp(1. - b, min=0.)
        self.radius = _certified_radius(a * inflate / denom, c * inflate / denom)

    def rotated(self, rotation):
        """Retain the prefix certificate and bound both rotated bases."""
        new = copy(self)
        new.q = rotation @ self.q
        new.v = rotation @ self.v
        new._check_basis(torch.cat((new.q, new.v), dim=-1))
        n = self.q.shape[-1]
        err = (4. * (2*n + 1) * _EPS * _frob(rotation)
               * math.sqrt(2*n) * (1. + 8*self.slack))
        new.p = self.p + (err*(1.+self.slack) + self.slack*self.p_norm)[..., None, None] * self.eye
        new.s = self.s + (err*(1.+self.slack) + self.slack*self.s_norm)[..., None, None] * self.eye
        new._update(err, 2. * err, err)
        return new

    def advance(self, layer):
        n = self.q.shape[-1]
        occupied = layer @ self.q
        full, r = torch.linalg.qr(occupied, mode="complete")
        # Retained cuts need only Q and A, not their unused QR storage.
        q, v = full[..., :n].clone(), full[..., n:]
        a = r[..., :n, :].clone()
        log_scale = _log_volume(a)
        self._check_basis(full)
        inv = _solve_upper(a, self.eye.expand_as(a), check_finite=False)
        transverse = full.mH @ (layer @ self.v)
        k, d = transverse[..., :n, :], transverse[..., n:, :]
        slack = self.slack
        guard = 1. + 8. * slack
        layer_norm = _frob(layer) * guard
        a_norm = _frob(a) * guard
        inv_norm = _norm_bound(inv) * guard
        mul_error = torch.maximum(32. * n * _EPS * layer_norm,
                                  1.5 * math.sqrt(n) * _EPS *
                                  ((2*n + 1) * layer_norm + (n + 1) * a_norm))
        col_error = (_frob(occupied - q @ a) + mul_error) * guard
        eta = col_error * inv_norm
        transverse_error = 4. * slack * layer_norm
        inverse_residual = (_frob(self.eye - a @ inv)
                            + 4.*(n+1)*_EPS * a_norm * math.sqrt(n) * inv_norm) * guard
        linear = eta + transverse_error * inv_norm + inverse_residual
        beta = (_frob(k) * guard + transverse_error) * inv_norm
        pad = 16.*(n+1)*_EPS
        wp = eta*(1.+slack) + pad * layer_norm.square() * self.p_norm
        ws = eta*(1.+slack) + pad * n * inv_norm.square() * self.s_norm
        self.p = (d @ self.p) @ d.mH + wp[..., None, None] * self.eye
        self.s = (inv.mH @ self.s) @ inv + ws[..., None, None] * self.eye
        self._update(eta, linear, beta)
        self.q, self.v = q, v
        return q, a, log_scale


class _BackwardFrames(list):
    """Indexed environment stack carrying the angular error budget at each cut."""

    def __init__(self, length, q_end, radius_end, *, certified=True):
        super().__init__([None] * length + [q_end])
        self.radii = [None] * length + [radius_end]
        self.certified = certified


class _ForwardFrames(list):
    """Forward frames with per-cut certificates, retained through batching."""

    def __init__(self, trial, radius, *, certified=True):
        super().__init__([trial])
        self.radii = [radius]
        self.certified = certified


def _require_cut_entries(entries, length):
    if entries is None or len(entries) != length or any(x is None for x in entries):
        raise ValueError("cached frames and radii must cover every projector cut")


def _validate_frames(frames, cuts):
    if cuts == 0:
        raise ValueError("cached frames and radii must cover every projector cut")
    _require_cut_entries(frames, cuts)
    if hasattr(frames, "radii"):
        _require_cut_entries(frames.radii, cuts)


def _validate_right_stack(right_qr, slices):
    _require_cut_entries(right_qr, 2)
    frames, factors = right_qr
    _validate_frames(frames, slices + 1)
    _require_cut_entries(factors, slices)


def _frame_radius(radius, frame):
    radius = torch.as_tensor(radius, dtype=REAL, device=frame.device)
    try:
        return torch.broadcast_to(radius, frame.shape[:-2])
    except RuntimeError as exc:
        raise ValueError("frame radius must broadcast to the frame batch shape") from exc


def _select_frames(frames, index):
    _validate_frames(frames, len(frames))
    selected = [frame[index] for frame in frames]
    if hasattr(frames, "radii"):
        radii = [_frame_radius(radius, frame)[index]
                 for frame, radius in zip(frames, frames.radii)]
        result = _ForwardFrames(selected[0], radii[0], certified=getattr(frames, "certified", True))
        result.extend(selected[1:])
        result.radii.extend(radii[1:])
        return result
    return selected


class TorchBandedChannels:
    """Reuse the audited orbital-band tables, including inactive-channel elimination."""

    def __init__(self, n, g, dt, device=None):
        self.device = _device(device)
        ref = BandedChannels(n, g, dt)
        self.n, self.n_channels, self.n_fields = n, ref.n_channels, ref.n_fields
        self.generator_norm_bound = float(ref.generator_norm_bound)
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
        return q, r, _log_volume(r)
    raise ValueError("stabilization must be full_qr, udv, or qr")


def _left_stack_and_scales(layers, trial, stabilization, bridges=None, *, verify_j=True):
    slices = len(layers)
    mid = slices // 2
    chains = len(trial)
    zero_scale = trial.real.new_zeros(chains)
    if stabilization == "full_qr":
        if verify_j:
            _check_layers(layers, _metric(trial.shape[-1], trial.device))
        sweep = TorchFrameTransport(trial)
        left = _BackwardFrames(slices, sweep.q, sweep.radius)
        scales = [None] * slices + [zero_scale]
        bridge_lefts = []
        bridge_transports = []
        for t in reversed(range(slices)):
            if bridges and t + 1 == mid:
                for u in bridges:
                    branch = sweep.rotated(u.mH)
                    bridge_transports.append(branch)
                    bridge_lefts.append((
                        _BackwardFrames(mid, branch.q, branch.radius),
                        [None] * mid + [scales[mid]],
                    ))
            layer_h = layers[t].mH
            q, _, inc = sweep.advance(layer_h)
            left[t] = q
            left.radii[t] = sweep.radius
            scales[t] = scales[t + 1] + inc
            for branch, (b_frames, b_scales) in zip(bridge_transports, bridge_lefts):
                bq, _, b_inc = branch.advance(layer_h)
                b_frames[t] = bq
                b_frames.radii[t] = branch.radius
                b_scales[t] = b_scales[t + 1] + b_inc
        return left, scales, bridge_lefts

    zero_rad = torch.full_like(zero_scale, _ROOT_EPS)
    left = _BackwardFrames(slices, trial, zero_rad, certified=False)
    scales = [None] * slices + [zero_scale]
    bridge_lefts = []
    for t in reversed(range(slices)):
        if bridges and t + 1 == mid:
            for u in bridges:
                b_frames = _BackwardFrames(mid, u.mH @ left[mid], zero_rad, certified=False)
                bridge_lefts.append((b_frames, [None] * mid + [scales[mid]]))
        layer_h = layers[t].mH
        q, _, inc = _factor(layer_h @ left[t + 1], stabilization)
        left[t] = q
        left.radii[t] = zero_rad
        scales[t] = scales[t + 1] + inc
        for b_frames, b_scales in bridge_lefts:
            bq, _, b_inc = _factor(layer_h @ b_frames[t + 1], stabilization)
            b_frames[t] = bq
            b_frames.radii[t] = zero_rad
            b_scales[t] = b_scales[t + 1] + b_inc
    return left, scales, bridge_lefts


def _left_stack(layers, trial, stabilization, *, verify_j=True):
    left, scales, _ = _left_stack_and_scales(
        layers, trial, stabilization, bridges=None, verify_j=verify_j
    )
    return left, scales


def _right_stack(layers, trial, stabilization, *, verify_j=True):
    if stabilization == "full_qr":
        if verify_j:
            _check_layers(layers, _metric(trial.shape[-1], trial.device))
        sweep = TorchFrameTransport(trial)
        right, transitions = _ForwardFrames(trial, sweep.radius), []
        for layer in layers:
            q, a, _ = sweep.advance(layer)
            right.append(q)
            right.radii.append(sweep.radius)
            transitions.append(a)
        return right, transitions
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


def _slogdet_allow_singular(matrix, *, near_node=None):
    """Return (nonzero_mask, logabsdet), allowing exact singular bridge overlaps."""
    def _qr_fallback():
        diag = torch.linalg.qr(matrix, mode="r").R.diagonal(dim1=-2, dim2=-1).abs()
        if not torch.isfinite(diag).all():
            raise FloatingPointError("nonfinite bridge overlap QR diagonal")
        nonzero = (diag > 0).all(dim=-1)
        safe = torch.where(nonzero[..., None], diag, torch.ones_like(diag))
        logabs = safe.log().sum(dim=-1)
        # Householder QR can leave tiny nonzero pivots for an exactly singular
        # matrix (e.g. duplicate columns). On older CUDA devices where the LU
        # kernel is unavailable, resolve only these rare ambiguous components
        # with the CPU engine's slogdet. Never classify every tiny pivot as zero.
        candidates = near_node
        if candidates is None:
            candidates = diag.amin(dim=-1) <= _ROOT_EPS * torch.linalg.matrix_norm(matrix, ord="fro")
        if candidates.any():
            sign, cpu_logabs = np.linalg.slogdet(matrix[candidates].detach().cpu().numpy())
            cpu_nonzero = sign != 0
            if not np.all(np.isfinite(sign) & (~cpu_nonzero | np.isfinite(cpu_logabs))):
                raise FloatingPointError("nonfinite bridge overlap log-determinant")
            nonzero[candidates] = torch.as_tensor(cpu_nonzero, device=matrix.device)
            logabs[candidates] = torch.as_tensor(cpu_logabs, dtype=REAL, device=matrix.device)
        return nonzero, logabs

    if matrix.is_cuda and torch.cuda.get_device_capability(matrix.device) < (8, 0):
        return _qr_fallback()
    try:
        res = torch.linalg.slogdet(matrix)
    except RuntimeError as exc:
        if "no kernel image" not in str(exc).lower():
            raise
        return _qr_fallback()
    nonzero = res.sign != 0
    if not (torch.isfinite(res.sign) & (~nonzero | torch.isfinite(res.logabsdet))).all():
        raise FloatingPointError("nonfinite bridge overlap log-determinant")
    return nonzero, res.logabsdet


def _solve_upper(a, b, *, check_finite=True):
    """Solve upper-triangular a @ x = b."""
    out = torch.linalg.solve_triangular(a, b, upper=True)
    if check_finite and not torch.isfinite(out).all().item():
        raise FloatingPointError("nonfinite triangular linear solve")
    return out


def _solve(a, b):
    """Solve a @ x = b, falling back to Householder QR + triangular solve if needed."""
    def _qr_solve():
        q, r = torch.linalg.qr(a, mode="reduced")
        diag = r.diagonal(dim1=-2, dim2=-1).abs()
        if not ((diag > 0) & torch.isfinite(diag)).all().item():
            raise FloatingPointError("singular linear system in QR solve")
        return torch.linalg.solve_triangular(r, q.mH @ b, upper=True)

    # Some supported CUDA wheels omit the small LU kernels on sm75. Select
    # the same Householder route as the determinant helpers on those devices.
    use_qr = a.is_cuda and torch.cuda.get_device_capability(a.device) < (8, 0)
    try:
        if use_qr:
            out = _qr_solve()
            failed = (~torch.isfinite(out)).any()
        else:
            out, info = torch.linalg.solve_ex(a, b, check_errors=False)
            failed = (info != 0).any() | (~torch.isfinite(out)).any()
    except RuntimeError as exc:
        if "no kernel image" not in str(exc).lower():
            raise
        out = _qr_solve()
        failed = (~torch.isfinite(out)).any()
    if failed.item():
        raise FloatingPointError("singular or nonfinite linear solve")
    return out


def _coordinates(left, right, *, left_radius=None, right_radius=None):
    overlap = left.mH @ right
    _check_overlap(overlap, 1.0, left_radius=left_radius, right_radius=right_radius,
                   message="unresolved two-sided projector principal angle")
    return _solve(overlap, left.mH)


def _check_cut_overlap(left, right, *, normalized=True, left_radius=None, right_radius=None):
    """Reject unresolved principal angles, including uniformly tiny overlaps."""
    if not normalized:
        left = torch.linalg.qr(left, mode="reduced")[0]
        right = torch.linalg.qr(right, mode="reduced")[0]
    _check_overlap(
        left.mH @ right,
        1.0,
        left_radius=left_radius, right_radius=right_radius,
        message="unresolved two-sided projector principal angle",
    )


class TorchPropagatorCache:
    """Stabilized Green functions, optionally retaining only preselected pairs.

    ``pairs`` restricts displaced requests, but never limits the full-path
    transport or cut-conditioning checks performed by the constructor.
    """

    def __init__(self, layers, *, stabilization="full_qr", left_up=None, right_qr_up=None,
                 verify_j=True, pairs=None):
        if stabilization not in ("full_qr", "udv", "qr"):
            raise ValueError("stabilization must be full_qr, udv, or qr")
        layers = torch.as_tensor(layers, dtype=COMPLEX)
        device = _device(layers.device)
        self.stabilization = stabilization
        self.slices, self.chains, dim, _ = layers.shape
        self.metric = _metric(dim // 2, device)
        self.eye = torch.eye(dim, dtype=COMPLEX, device=device)
        if verify_j and stabilization == "full_qr":
            _check_layers(layers, self.metric)
        trials = [self.eye[:, v::2].expand(self.chains, -1, -1) for v in (0, 1)]
        # Only full-space transport supplies a certificate. The comparison
        # modes carry a fallback tolerance solely for their own cut checks.
        if right_qr_up is not None:
            _validate_right_stack(right_qr_up, self.slices)
            frames = right_qr_up[0]
            if stabilization == "full_qr" and not getattr(frames, "certified", hasattr(frames, "radii")):
                right_qr_up = None
        if left_up is not None:
            _validate_frames(left_up, self.slices + 1)
            if stabilization == "full_qr" and not getattr(left_up, "certified", hasattr(left_up, "radii")):
                left_up = None
        self.q_up, self.g_up = (
            right_qr_up if right_qr_up is not None
            else _right_stack(layers, trials[0], stabilization, verify_j=False)
        )
        self.l_up = (
            left_up if left_up is not None
            else _left_stack(layers, trials[0], stabilization, verify_j=False)[0]
        )
        self._layers = layers
        self._down = None
        self._down_pairs = None if pairs is None else set(pairs)
        self._check_frame_cuts(self.l_up, self.q_up)
        self._build_down(self._down_pairs)
        self._densities = {}
        self._density_limit = max(1, (32 * 1024**2) // max(1, 2 * self.chains * dim * dim * 16))

    def _check_frame_cuts(self, left, right):
        # Avoid materializing copies of all four time stacks for validation.
        # The budget includes both frames, their overlap and SVD workspace.
        dim = self.eye.shape[-1]
        chunk = max(1, (32 * 1024**2) // max(1, 4 * self.chains * dim * dim * 16))
        for start in range(0, self.slices + 1, chunk):
            stop = start + chunk
            left_batch, right_batch = left[start:stop], right[start:stop]
            lr = (torch.stack([_frame_radius(r, f) for r, f in zip(left.radii[start:stop], left_batch)])
                  if hasattr(left, "radii") else None)
            rr = (torch.stack([_frame_radius(r, f) for r, f in zip(right.radii[start:stop], right_batch)])
                  if hasattr(right, "radii") else None)
            _check_cut_overlap(torch.stack(left_batch), torch.stack(right_batch), left_radius=lr, right_radius=rr)

    def _build_down(self, pairs):
        # Validate both directions and every cut even for equal-time-only
        # measurements. When requests are known, retain only the down-spin
        # data needed by their displaced solves, rather than three full stacks.
        if pairs is None:
            q_cuts = l_cuts = set(range(self.slices + 1))
            g_cuts = set(range(self.slices))
        else:
            q_cuts, l_cuts, g_cuts = set(), set(), set()
            for t1, t2 in pairs:
                if not 0 <= t1 <= t2 <= self.slices:
                    raise ValueError("invalid time pair")
                if t1 < t2:
                    q_cuts.update((t1, t2))
                    l_cuts.add(t2)
                    g_cuts.update(range(t1, t2))
        trial = self.eye[:, 1::2].expand(self.chains, -1, -1)
        left, _ = _left_stack(self._layers, trial, self.stabilization, verify_j=False)
        default_radius = trial.real.new_full((self.chains,), _ROOT_EPS)
        q = _ForwardFrames(None, None, certified=self.stabilization == "full_qr")
        q.extend([None] * self.slices)
        q.radii.extend([None] * self.slices)
        g = [None] * self.slices
        right = trial
        transport = TorchFrameTransport(trial) if self.stabilization == "full_qr" else None
        overlaps, left_radii, right_radii = [], [], []
        n = trial.shape[-1]
        chunk = max(1, (16 * 1024**2) // max(1, 4 * self.chains * n * n * 16))
        for cut in range(self.slices + 1):
            if cut:
                if transport is not None:
                    right, factor, _ = transport.advance(self._layers[cut - 1])
                else:
                    right, factor, _ = _factor(self._layers[cut - 1] @ right, self.stabilization)
                if cut - 1 in g_cuts:
                    g[cut - 1] = factor
            if cut in q_cuts:
                q[cut] = right
                q.radii[cut] = transport.radius if transport is not None else default_radius
            overlaps.append(left[cut].mH @ right)
            left_radii.append(left.radii[cut])
            right_radii.append(transport.radius if transport is not None else default_radius)
            if cut not in l_cuts:
                left[cut] = None
            if len(overlaps) == chunk or cut == self.slices:
                _check_overlap(torch.stack(overlaps), 1.0,
                               left_radius=torch.stack(left_radii),
                               right_radius=torch.stack(right_radii),
                               message="unresolved two-sided projector principal angle")
                overlaps.clear()
                left_radii.clear()
                right_radii.clear()
        self._down = q, g, left
        self._down_pairs = pairs

    def _ensure_down(self):
        # Public full-stack access remains compatible with the eager cache.
        if self._down_pairs is not None:
            self._build_down(None)

    @property
    def q_dn(self):
        self._ensure_down()
        return self._down[0]

    @property
    def g_dn(self):
        self._ensure_down()
        return self._down[1]

    @property
    def l_dn(self):
        self._ensure_down()
        return self._down[2]

    def equal_time(self, t):
        if not 0 <= t <= self.slices:
            raise ValueError("invalid time slice")
        if t not in self._densities:
            ru = self.q_up[t] @ _solve(self.l_up[t].mH @ self.q_up[t], self.l_up[t].mH)
            if not torch.isfinite(ru).all():
                raise FloatingPointError(f"nonfinite equal-time density at slice {t}")
            if len(self._densities) >= self._density_limit:
                self._densities.pop(next(iter(self._densities)))
            self._densities[t] = ru, self.eye - _dual(ru, self.metric)
        return self._densities[t]

    def iter_pairs(self, pairs):
        by_end = {}
        for t1, t2 in pairs:
            if not 0 <= t1 <= t2 <= self.slices:
                raise ValueError("invalid time pair")
            by_end.setdefault(t2, set()).add(t1)
        requested = {(t1, t2) for t2, starts in by_end.items() for t1 in starts}
        if self._down_pairs is not None and not requested.issubset(self._down_pairs):
            raise ValueError("time pair was not preselected when constructing the cache")
        q_dn, g_dn, l_dn = self._down
        use_tri = self.stabilization in ("full_qr", "qr")
        step_solve = _solve_upper if use_tri else _solve
        for t2, targets in sorted(by_end.items()):
            ru2, rd2 = self.equal_time(t2)
            if targets == {t2}:
                yield (t2, t2), (ru2, rd2, ru2, rd2, ru2, rd2,
                                 _dual(rd2, self.metric), _dual(ru2, self.metric))
                continue
            xu = _solve(self.l_up[t2].mH @ self.q_up[t2], self.l_up[t2].mH)
            xd = _solve(l_dn[t2].mH @ q_dn[t2], l_dn[t2].mH)
            for t in range(t2, min(targets) - 1, -1):
                if t < t2:
                    xu = step_solve(self.g_up[t], xu)
                    xd = step_solve(g_dn[t], xd)
                    # Each solve above checks its output before returning.
                if t in targets:
                    hu, hd = (ru2, rd2) if t == t2 else (self.q_up[t] @ xu, q_dn[t] @ xd)
                    if not (torch.isfinite(hu).all() & torch.isfinite(hd).all()).item():
                        raise FloatingPointError("nonfinite unequal-time hole propagator")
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
        self.scalar_channels = ref.one_body_channels + ref.tensor_channels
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


def _safe_ldexp(values, exp):
    """Exact IEEE-754 binary scaling on CPU and CUDA without 2**exp overflow/underflow.

    PyTorch CUDA ldexp can materialize 2.0**exp directly and overflow at exp >= 1024
    even when |mantissa| < 1 keeps the scaled value finite. Normalizing first and
    splitting the exponent keeps the first scaling strictly normal (zero rounding),
    leaving at most one final IEEE rounding step.
    """
    m, e = torch.frexp(values)
    total = e.to(torch.int64) + exp.to(torch.int64)
    e1 = total.clamp(-1021, 1022)
    rem1 = total - e1
    e2 = rem1.clamp(-1021, 1022)
    rem2 = rem1 - e2
    out = torch.ldexp(m, e1.to(torch.int32))
    out = torch.ldexp(out, e2.to(torch.int32))
    out = torch.ldexp(out, rem2.clamp(-1022, 1023).to(torch.int32))
    return out


def _scaled_weighted_tensor(values, mantissa, exponent_shift):
    """Apply per-chain weights m * 2**shift after combining observable exponents."""
    shape = (len(mantissa),) + (1,) * (values.ndim - 1)
    ym, ye = torch.frexp(values)
    return _safe_ldexp(ym * mantissa.reshape(shape), ye.to(torch.int64) + exponent_shift.to(torch.int64).reshape(shape))


class TorchCorrelatorAccumulator:
    """Importance-weighted per-chain correlator sums with exponent normalization."""

    def __init__(self, n, g, slices, dt, tau_steps, device=None, *,
                 n_anchors=1, min_buffer=0, avg_spatial=True):
        self.unique_pairs, self.step_map = build_time_pairs(
            slices, tau_steps, n_anchors=n_anchors, min_buffer=min_buffer)
        self.device = _device(device)
        self.estimator = TorchCorrelatorEvaluator(n, g, self.device, avg_spatial=avg_spatial)
        self.unique_times = sorted({t for pair in self.unique_pairs for t in pair})
        self.time_index = {t: i for i, t in enumerate(self.unique_times)}
        steps = sorted(self.step_map)
        self.lag_index = {d: i for i, d in enumerate(steps)}
        self.meta = dict(n=int(n), slices=int(slices), theta=float(slices*dt), dt=float(dt),
                         n_anchors=int(n_anchors), min_buffer=int(min_buffer),
                         tau_steps=steps, taus=[d*dt for d in steps],
                         unique_times=self.unique_times,
                         singlet_labels=list(self.estimator.singlet_labels),
                         step_map={int(d): [list(p) for p in pairs] for d, pairs in self.step_map.items()},
                         min_exterior_buffer_tau=float(
                             dt*min(min(t, slices-u) for t, u in self.unique_pairs)))
        self.sums = {key: {} for key in _MEANS}
        self.chains = None
        self.weight_sum = None
        self.weight_exp = None
        self.count = 0

    def _init_weights(self, chains):
        self.chains = int(chains)
        self.weight_sum = np.zeros(self.chains, dtype=float)
        self.weight_exp = np.full(self.chains, -10**9, dtype=np.int64)
        # The CPU accumulator exports the full schema even if every weight is zero.
        k = len(self.estimator.singlet_labels)
        one_point = {"phi_para": (), "dphi_para": (), "singlet_S": (k,)}
        if self.meta["n"] >= 3:
            one_point["rho_odd_L2"] = ()
        two_point = dict.fromkeys(self.estimator.scalar_channels, ())
        two_point["singlet_S"] = (k, k)
        if self.meta["n"] >= 2:
            one_point["stress_Tmn"] = two_point["stress_Tmn"] = ()
        for key in _MEANS:
            bins = len(self.time_index) if key == "means_1pt_by_time" else len(self.step_map)
            shapes = two_point if key == "means_2pt" else one_point
            self.sums[key] = {name: torch.zeros((chains, bins, *shape), dtype=REAL,
                                                device=self.device)
                              for name, shape in shapes.items()}

    def _add(self, key, values, index, active_idx, wm_t, shift_t, inv_m):
        for name, x in values.items():
            buf = self.sums[key]
            term = _scaled_weighted_tensor(x, inv_m * wm_t, shift_t)
            if active_idx is None:
                buf[name][:, index].add_(term)
            else:
                buf[name][active_idx, index] += term

    def accumulate(self, layers, *, stabilization="full_qr", left_up=None, right_qr_up=None,
                   weights=None, verify_j=True):
        chains = int(layers.shape[1])
        if self.chains is None:
            self._init_weights(chains)
        elif chains != self.chains:
            raise ValueError(f"inconsistent chain count {chains} != {self.chains}")

        if weights is None:
            w_np = np.ones(chains, dtype=float)
        else:
            if isinstance(weights, torch.Tensor):
                w_np = weights.detach().cpu().numpy().astype(float, copy=False)
            else:
                w_np = np.asarray(weights, dtype=float)
            if w_np.shape != (chains,) or not np.isfinite(w_np).all() or np.any(w_np < 0.0):
                raise ValueError("correlator weights must be finite nonnegative of shape (chains,)")

        active = np.where(w_np > 0.0)[0]
        if len(active) == 0:
            self.count += 1
            return

        if len(active) == chains:
            sub_layers, sub_left, sub_rqr = layers, left_up, right_qr_up
            active_idx = None
        else:
            active_idx = torch.tensor(active, dtype=torch.long, device=self.device)
            sub_layers = layers[:, active_idx]
            sub_left = _select_frames(left_up, active_idx) if left_up is not None else None
            if right_qr_up is not None:
                _validate_right_stack(right_qr_up, len(layers))
            sub_rqr = (
                (_select_frames(right_qr_up[0], active_idx), [x[active_idx] for x in right_qr_up[1]])
                if right_qr_up is not None else None
            )

        cache = TorchPropagatorCache(
            sub_layers, stabilization=stabilization, left_up=sub_left, right_qr_up=sub_rqr,
            verify_j=verify_j, pairs=self.unique_pairs,
        )
        pair_results = {}
        for pair, greens in cache.iter_pairs(self.unique_pairs):
            pair_results[pair] = self.estimator.evaluate_pair(greens)
        # Wick outputs have only scalar / small singlet dimensions. Check them
        # together before committing any denominators or numerators.
        values = torch.cat([arr.reshape(-1) for maps in pair_results.values()
                            for d_map in maps for arr in d_map.values()])
        if not torch.isfinite(values).all().item():
            raise FloatingPointError("nonfinite unequal-time correlator measurement")

        wm, we = np.frexp(w_np[active])
        rescale_exp = np.zeros(self.chains, dtype=np.int64)
        need_rescale = False
        for i, c in enumerate(active):
            old_exp = int(self.weight_exp[c])
            total, total_exp = xf_add((self.weight_sum[c], old_exp), (float(wm[i]), int(we[i])))
            if self.weight_sum[c] > 0.0 and old_exp != total_exp:
                rescale_exp[c] = old_exp - total_exp
                need_rescale = True
            self.weight_sum[c] = total
            self.weight_exp[c] = total_exp

        if need_rescale:
            delta_t = torch.tensor(rescale_exp, dtype=torch.int64, device=self.device)
            for sums in self.sums.values():
                for buf in sums.values():
                    shape = (self.chains,) + (1,) * (buf.ndim - 1)
                    buf.copy_(_safe_ldexp(buf, delta_t.reshape(shape)))

        shift = (we - self.weight_exp[active]).astype(np.int64)
        wm_t = torch.tensor(wm, dtype=REAL, device=self.device)
        shift_t = torch.tensor(shift, dtype=torch.int64, device=self.device)

        for d, pairs in self.step_map.items():
            inv_m = 1.0 / len(pairs)
            lag_i = self.lag_index[d]
            for pair in pairs:
                two, end, start = pair_results[pair]
                for key, values in zip(_MEANS[:3], (two, end, start)):
                    self._add(key, values, lag_i, active_idx, wm_t, shift_t, inv_m)

        seen = set()
        for t1, t2 in self.unique_pairs:
            _, end, start = pair_results[(t1, t2)]
            for t, values in ((t1, start), (t2, end)):
                if t not in seen:
                    self._add(_MEANS[-1], values, self.time_index[t],
                              active_idx, wm_t, shift_t, 1.0)
                    seen.add(t)
        self.count += 1

    def export_chain_means(self):
        if not self.count:
            raise ValueError("no correlator measurements accumulated")
        result = dict(self.meta, count=int(self.count))
        for key, sums in self.sums.items():
            result[key] = {}
            for name, total in sums.items():
                raw = total.cpu().numpy()
                wb = self.weight_sum.reshape((self.chains,) + (1,) * (raw.ndim - 1))
                arr = np.divide(raw, wb, out=np.full_like(raw, np.nan), where=wb > 0.0)
                active_mask = self.weight_sum > 0.0
                if not np.isfinite(arr[active_mask]).all():
                    raise FloatingPointError("nonfinite correlator in " + name)
                result[key][name] = arr
        cw_m = np.zeros(self.chains, dtype=float)
        cw_e = np.zeros(self.chains, dtype=np.int64)
        cw_float = np.zeros(self.chains, dtype=float)
        for c in range(self.chains):
            if self.weight_sum[c] > 0.0:
                ms, es = math.frexp(float(self.weight_sum[c]))
                cw_m[c] = ms
                cw_e[c] = int(self.weight_exp[c]) + es
                cw_float[c] = xf_to_float((ms, int(cw_e[c])))
        result["chain_weights"] = cw_float
        result["chain_weights_xf"] = (cw_m, cw_e)
        return result


def _force_from_overlap(channels, right, adj_left, propagated, overlap):
    solved = _solve(overlap, adj_left)
    kernels = propagated @ solved
    force = 2.0 * channels.traces(kernels).real
    if not (torch.isfinite(kernels).all() & torch.isfinite(force).all()):
        raise FloatingPointError("nonfinite force kernel or determinant force")
    return force


def _eval_bridged_target(channels, left, right, layer, fields, *,
                         bridge_terms=None, want_drift=False,
                         left_radius=None, right_radius=None):
    """Evaluate (ell0, log_total_weight, drift) matching mala.eval_bridged_log_weights_and_drift."""
    if not torch.isfinite(layer).all():
        raise FloatingPointError("nonfinite layer exponential in target evaluation")
    adj0 = left.mH
    propagated = layer @ right
    ov0 = adj0 @ propagated
    layer_norm = torch.linalg.matrix_norm(layer, ord="fro")
    _check_overlap(ov0, layer_norm, left_radius=left_radius, right_radius=right_radius)
    ell0 = 2.0 * _logabsdet(ov0)
    if not torch.isfinite(ell0).all():
        raise FloatingPointError("nonfinite bare target log weight")

    if not bridge_terms:
        if not want_drift:
            return ell0, ell0, None
        drift = _force_from_overlap(channels, right, adj0, propagated, ov0) - fields
        if not torch.isfinite(drift).all():
            raise FloatingPointError("nonfinite target drift")
        return ell0, ell0, drift

    ells = [ell0]
    components = [(right, adj0, propagated, ov0)]
    nonzero_components = [torch.ones_like(ell0, dtype=torch.bool)]
    unresolved_components = [torch.zeros_like(ell0, dtype=torch.bool)]
    n = ov0.shape[-1]
    log_force_scale = None
    if want_drift:
        generator_bound = float(channels.generator_norm_bound)
        if not math.isfinite(generator_bound) or generator_bound < 0.0:
            raise FloatingPointError("invalid generator norm bound")
        log_generator = math.log(generator_bound) if generator_bound > 0.0 else -math.inf
        log_force_scale = math.log(2.0 * n) + layer_norm.log() + log_generator
    bridge_terms = tuple(bridge_terms)
    # The production target has two bridges. Bound the additional overlap
    # workspace to two even for callers supplying a longer mixture, and share
    # SVD/determinant launches and guard synchronizations across each pair.
    for start in range(0, len(bridge_terms), 2):
        branch_data, overlaps, prefs, left_errors, right_errors = [], [], [], [], []
        for lb, rb, log_pref, *frame_errors in bridge_terms[start:start+2]:
            prefs.append(torch.broadcast_to(torch.as_tensor(
                log_pref, dtype=REAL, device=ell0.device), ell0.shape))
            if len(frame_errors) == 2:
                lr, rr = frame_errors
            elif len(frame_errors) == 1:
                # Legacy combined budgets do not identify the two operands.
                lr = rr = frame_errors[0]
            elif not frame_errors:
                lr = rr = 0.0
            else:
                raise ValueError("bridge terms require three, four or five entries")
            left_errors.append(torch.broadcast_to(torch.as_tensor(
                lr, dtype=REAL, device=ell0.device), ell0.shape))
            right_errors.append(torch.broadcast_to(torch.as_tensor(
                rr, dtype=REAL, device=ell0.device), ell0.shape))
            # Before the midpoint both bridge terms use the bare right frame.
            # Identity comparison avoids an equality reduction/device sync.
            if rb is right:
                br = propagated
            elif branch_data and rb is branch_data[0][0]:
                br = branch_data[0][2]
            else:
                br = layer @ rb
            adj_b = lb.mH
            overlaps.append(adj_b @ br)
            branch_data.append((rb, adj_b, br))
        log_pref = torch.stack(prefs)
        left_error, right_error = torch.stack(left_errors), torch.stack(right_errors)
        ov_b = torch.stack(overlaps)
        del overlaps
        valid_budget = (torch.isfinite(left_error) & (left_error >= 0.0)
                        & torch.isfinite(right_error) & (right_error >= 0.0))
        valid_inputs = (torch.isfinite(log_pref) & valid_budget).all() & torch.isfinite(ov_b).all()
        if not valid_inputs:
            raise FloatingPointError("nonfinite bridge overlap/prefactor or invalid frame error")
        sigma = torch.linalg.svdvals(ov_b)
        if not torch.isfinite(sigma).all():
            raise FloatingPointError("nonfinite bridge overlap singular value")
        delta = _overlap_error(layer_norm, left_error, right_error, ov_b)
        near_node = sigma[..., -1] <= torch.maximum(_ROOT_EPS * layer_norm, delta)
        # Apply Weyl's bound even to exact singular overlaps: a rounded zero
        # determinant need not have negligible weight or force. Computing the
        # bounds for the whole batch avoids a host sync just to select nodes.
        upper = (sigma + delta[..., None]).log()
        det = upper.sum(dim=-1)
        offset = log_pref - ell0
        weight_bound = offset + 2.0 * det
        bad_bound = torch.isnan(weight_bound) | (weight_bound > _LOG_EPS)
        if want_drift:
            force_bound = offset + det + upper[..., :-1].sum(dim=-1) + log_force_scale
            bad_bound |= torch.isnan(force_bound) | (force_bound > 0.5 * _LOG_EPS)
        if (near_node & bad_bound).any():
            raise FloatingPointError("unresolved bridge overlap contributes to the mixture")
        nonzero, lab = _slogdet_allow_singular(ov_b, near_node=near_node)
        ell_b = torch.where(nonzero, 2.0 * lab + log_pref, torch.full_like(lab, -math.inf))
        ells.extend(ell_b.unbind(0))
        components.extend((*data, ov_b[idx]) for idx, data in enumerate(branch_data))
        nonzero_components.extend(nonzero.unbind(0))
        unresolved_components.extend((sigma[..., -1] <= delta).unbind(0))

    ells_arr = torch.stack(ells, dim=0)
    bad_components = (torch.stack(nonzero_components) & ~torch.isfinite(ells_arr)).any()
    m_max = ells_arr.amax(dim=0)
    finite_max = torch.isfinite(m_max)
    safe_m = torch.where(finite_max, m_max, torch.zeros_like(m_max))
    sum_exp = torch.exp(ells_arr - safe_m[None, :]).sum(dim=0)
    lse = torch.where(
        finite_max,
        safe_m + torch.log(torch.where(finite_max, sum_exp, torch.ones_like(sum_exp))),
        torch.full_like(m_max, -math.inf),
    )
    if bad_components | ~torch.isfinite(lse).all():
        raise FloatingPointError("nonfinite target component log weight or total log weight")

    if not want_drift:
        return ell0, lse, None

    safe_lse = torch.where(finite_max, lse, torch.zeros_like(lse))
    pis = torch.where(finite_max[None, :], torch.exp(ells_arr - safe_lse[None, :]),
                      torch.zeros_like(ells_arr))
    force = torch.zeros_like(fields)
    for idx, (rb, adj_b, br, overlap) in enumerate(components):
        active = pis[idx] > 0.0
        if (active & unresolved_components[idx]).any().item():
            raise FloatingPointError("unresolved bridge overlap cannot support a force solve")
        if active.any():
            force[active] += pis[idx, active, None] * _force_from_overlap(
                channels, rb[active], adj_b[active], br[active], overlap[active]
            )
    drift = force - fields
    if not torch.isfinite(drift).all():
        raise FloatingPointError("nonfinite mixture drift")
    return ell0, lse, drift


def _target(channels, left, right, layer, fields, mala):
    """Backward-compatible wrapper returning (log_weight, drift) for bare target."""
    _, tot, drift = _eval_bridged_target(
        channels, left, right, layer, fields, bridge_terms=None, want_drift=mala
    )
    return tot, drift


def _check_sweep(trial, right, right_mid, scale, scale_mid, left, scales, rho, slices,
                 *, right_radius=None, mid_radius=None):
    mid = len(left) // 2
    n = trial.shape[-1]
    # All three cuts have the same shape; factor and validate them together.
    overlaps = torch.stack((left[0].mH @ trial,
                            left[mid].mH @ right_mid,
                            trial.mH @ right))
    default = trial.real.new_full(trial.shape[:-2], _ROOT_EPS)
    zero = torch.zeros_like(default)
    lr = (torch.stack((_frame_radius(left.radii[0], trial), _frame_radius(left.radii[mid], trial), zero))
          if hasattr(left, "radii") else None)
    rr = torch.stack((zero, default if mid_radius is None else _frame_radius(mid_radius, trial),
                      default if right_radius is None else _frame_radius(right_radius, trial)))
    _check_overlap(overlaps, 1.0, left_radius=lr, right_radius=rr)
    determinants = _logabsdet(overlaps)
    ld0 = scales[0] + determinants[0]
    ldm = scales[mid] + scale_mid + determinants[1]
    lde = scale + determinants[2]
    cross_vec = torch.maximum((ld0 - ldm).abs(), (lde - ldm).abs())
    tol = torch.minimum(
        torch.full_like(ldm, 1e-2),
        64.0 * _EPS * (n * slices + ldm.abs()),
    )
    idem = (rho @ rho - rho).abs().max()
    bad_cross = (~torch.isfinite(cross_vec)).any() | (cross_vec > tol).any()
    cross_max, idem_val, bad_flag = torch.stack((
        cross_vec.max(), idem, bad_cross.to(REAL)
    )).tolist()
    if bad_flag > 0.0:
        raise FloatingPointError(
            f"cross-slice determinant inconsistency {cross_max:.3e} exceeds tolerance"
        )
    if not idem_val <= 1e-7:
        raise FloatingPointError(f"midpoint projector idempotency error {idem_val:.3e}")
    return cross_max, idem_val


def _clock(device):
    if device.type == "cuda":
        torch.cuda.synchronize(device)
    return perf_counter()


def _cuda_chain_chunk(channels, slices, requested, pairs, bridged):
    """Cap a batch using its live FP64 path stacks and available device memory."""
    n = channels.n
    # Per slice: fields, layer (2N x 2N), and backward occupied frame.
    per_slice = 8 * channels.n_fields + (64 + 32) * n*n
    if bridged:
        per_slice += 32 * n*n  # two backward bridge frames over half the path
    retained = 0
    if pairs:
        per_slice += 80 * n*n  # recorded up Q/A, and streamed down-left frames
        right_cuts, left_cuts, transitions = set(), set(), set()
        for t1, t2 in pairs:
            if t1 < t2:
                right_cuts.update((t1, t2))
                left_cuts.add(t2)
                transitions.update(range(t1, t2))
        retained = n*n * (32 * (len(right_cuts) + len(left_cuts)) + 16 * len(transitions))
    # Allow scratch for same-slice QR/expm, batched bridge components and Wick
    # contractions. Leave headroom for tiled gathers and vendor workspaces.
    per_chain = slices * per_slice + retained + 4096 * n*n
    free_bytes, _ = torch.cuda.mem_get_info(channels.device)
    # Free cached PyTorch blocks are reusable by this process on this device.
    reusable = torch.cuda.memory_reserved(channels.device) - torch.cuda.memory_allocated(channels.device)
    budget = int(0.70 * (free_bytes + reusable)) - 512 * 1024**2
    capacity = budget // per_chain
    if capacity < 1:
        raise MemoryError("insufficient available CUDA memory for one AFQMC chain")
    return min(requested, capacity)


def _run_chunk(channels, contact, theta, slices, warmup, sweeps, chains, rng, step,
               method, stabilization, angular, multipoles, tau_steps, measure_every,
               measure_offset, n_anchors, min_buffer, avg_spatial, auto_tune_step,
               bridge_weight, bridge_theta0, verify_j):
    device, n = channels.device, channels.n
    opts = dict(dtype=REAL, device=device)
    mid = slices // 2
    bridged = float(bridge_weight) > 0.0
    bridges = (
        [torch.tensor(u, dtype=COMPLEX, device=device)
         for u in _make_unitary_bridges(n, bridge_theta0)]
        if bridged else None
    )
    log_ck = math.log(float(bridge_weight)) - math.log(len(bridges)) if bridged else -math.inf
    log_w_shift = _bridge_weight_log_scale(bridge_weight)

    fields = torch.randn((slices, chains, channels.n_fields), generator=rng, **opts)
    layers = torch.empty((slices, chains, 2*n, 2*n), device=device, dtype=COMPLEX)
    for t in range(slices):
        layers[t] = torch.linalg.matrix_exp(channels.assemble(fields[t]))
    trial = contact.eye[:, ::2].expand(chains, -1, -1)
    left, ls_left, bridge_lefts = _left_stack_and_scales(
        layers, trial, stabilization, bridges=bridges, verify_j=verify_j
    )
    mala = method == "mala"
    steps = torch.full((chains, 1), step, **opts)
    accepts = torch.zeros(chains, **opts)
    acc = (TorchCorrelatorAccumulator(n, contact.g, slices, theta / slices, tau_steps, device,
                                      n_anchors=n_anchors, min_buffer=min_buffer,
                                      avg_spatial=avg_spatial) if tau_steps else None)
    samples = {"samples": [], "weights": []}
    if multipoles:
        samples["multipoles"] = []
    if angular:
        samples["angular"] = []
    update_time = corr_time = cross_max = idem_max = 0.0
    tune_end = int(0.6 * warmup) if (auto_tune_step and warmup >= 20) else 0
    zero_rad = torch.full((chains,), _ROOT_EPS, **opts)
    use_full_qr = stabilization == "full_qr"

    for sweep in range(warmup + sweeps):
        start = _clock(device)
        record = (
            acc is not None
            and sweep >= warmup
            and ((sweep - warmup + measure_offset) % measure_every == 0)
        )
        transport = TorchFrameTransport(trial) if use_full_qr else None
        right = trial
        scale = torch.zeros_like(accepts)
        bridge_transports = None
        bridge_rights = None
        sweep_accept = torch.zeros_like(accepts)
        memory = None if mala else (1.0 - steps.square()).clamp(min=0.0).sqrt()
        half_var = 0.5 * steps.square()
        rights = _ForwardFrames(trial, transport.radius if use_full_qr else zero_rad,
                                certified=use_full_qr)
        factors = []
        w_sweep = None

        for t in range(slices):
            if bridged and t == mid:
                if use_full_qr:
                    bridge_transports = [transport.rotated(u) for u in bridges]
                    bridge_rights = [[br.q, scale.clone()] for br in bridge_transports]
                else:
                    bridge_rights = [[u @ right, scale.clone()] for u in bridges]

            bridge_terms = None
            if bridged:
                if t < mid:
                    r_rad = transport.radius if use_full_qr else zero_rad
                    bridge_terms = [
                        (lfb[t + 1], right, 2.0 * (llb[t + 1] - ls_left[t + 1]) + log_ck,
                         lfb.radii[t + 1], r_rad)
                        for lfb, llb in bridge_lefts
                    ]
                else:
                    if use_full_qr:
                        bridge_terms = [
                            (left[t + 1], rb, 2.0 * (lrb - scale) + log_ck,
                             left.radii[t + 1], br.radius)
                            for (rb, lrb), br in zip(bridge_rights, bridge_transports)
                        ]
                    else:
                        bridge_terms = [
                            (left[t + 1], rb, 2.0 * (lrb - scale) + log_ck,
                             zero_rad, zero_rad)
                            for rb, lrb in bridge_rights
                        ]

            old = fields[t]
            r_rad = transport.radius if use_full_qr else zero_rad
            old_ell0, old_tot, drift = _eval_bridged_target(
                channels, left[t + 1], right, layers[t], old,
                bridge_terms=bridge_terms, want_drift=mala,
                left_radius=left.radii[t + 1], right_radius=r_rad,
            )
            forward = steps * torch.randn(old.shape, generator=rng, **opts)
            candidate = old + half_var * drift + forward if mala else memory * old + forward
            proposal = torch.linalg.matrix_exp(channels.assemble(candidate))
            new_ell0, new_tot, new_drift = _eval_bridged_target(
                channels, left[t + 1], right, proposal, candidate,
                bridge_terms=bridge_terms, want_drift=mala,
                left_radius=left.radii[t + 1], right_radius=r_rad,
            )
            ratio = new_tot - old_tot
            if mala:
                reverse = old - candidate - half_var * new_drift
                log_prior = 0.5 * (old.square() - candidate.square()).sum(-1)
                log_proposal = (forward.square() - reverse.square()).sum(-1) / (4.0 * half_var[:, 0])
                ratio = ratio + (log_prior + log_proposal)
            # A proposed zero-weight state may have log weight -inf. Check
            # the current target, proposal and ratio before mutating the path.
            valid = torch.isfinite(old_tot) & (new_tot < math.inf) & (ratio < math.inf)
            if not valid.all().item():
                raise FloatingPointError("invalid current/proposal target or Metropolis log ratio")
            accepted = torch.rand(chains, generator=rng, **opts).log() < ratio
            fields[t] = torch.where(accepted[:, None], candidate, old)
            layers[t] = torch.where(accepted[:, None, None], proposal, layers[t])
            sweep_accept += accepted

            if t == slices - 1:
                if bridged:
                    f0 = torch.where(accepted, new_ell0, old_ell0)
                    ft = torch.where(accepted, new_tot, old_tot)
                    w_sweep = torch.exp((f0 - ft) + log_w_shift)
                    valid = torch.isfinite(f0) & torch.isfinite(ft) & torch.isfinite(w_sweep)
                    if not (valid & (w_sweep >= _TINY)).all().item():
                        raise FloatingPointError(
                            "reweighting factor underflowed to subnormal/zero or overflowed float64"
                        )
                else:
                    w_sweep = torch.ones(chains, **opts)

            if use_full_qr:
                right, factor, increment = transport.advance(layers[t])
                if bridged and t >= mid:
                    for br, entry in zip(bridge_transports, bridge_rights):
                        entry[0], _, br_inc = br.advance(layers[t])
                        entry[1] = entry[1] + br_inc
            else:
                right, factor, increment = _factor(layers[t] @ right, stabilization)
                if bridged and t >= mid:
                    for entry in bridge_rights:
                        entry[0], _, br_inc = _factor(layers[t] @ entry[0], stabilization)
                        entry[1] = entry[1] + br_inc
            scale = scale + increment
            if record:
                rights.append(right)
                rights.radii.append(transport.radius if use_full_qr else zero_rad)
                factors.append(factor)
            if t + 1 == mid:
                right_mid, scale_mid = right, scale
                mid_radius = transport.radius if use_full_qr else zero_rad

        # The new backward environments depend only on the updated layers.
        # Release the old stacks before allocating the replacements.
        del left, ls_left, bridge_lefts, bridge_terms
        left, ls_left, bridge_lefts = _left_stack_and_scales(
            layers, trial, stabilization, bridges=bridges, verify_j=verify_j
        )
        rho = right_mid @ _coordinates(left[mid], right_mid,
                                      left_radius=left.radii[mid], right_radius=mid_radius)
        cross, idem = _check_sweep(
            trial, right, right_mid, scale, scale_mid, left, ls_left, rho, slices,
            right_radius=transport.radius if use_full_qr else zero_rad, mid_radius=mid_radius
        )
        cross_max, idem_max = max(cross, cross_max), max(idem, idem_max)
        update_time += _clock(device) - start
        if sweep < tune_end:
            gain = 0.35 / math.sqrt(sweep + 4.0)
            target = 0.57 if mala else 0.45
            log_step = steps.log() + gain * (sweep_accept[:, None] / slices - target)
            steps = log_step.exp().clamp(0.03, 2.5 if mala else 0.995)
        if sweep >= warmup:
            accepts += sweep_accept
            samples["samples"].append(contact(rho).cpu().numpy())
            samples["weights"].append(w_sweep.cpu().numpy())
            if angular:
                samples["angular"].append(torch_angular_qmc(rho).cpu().numpy())
            if multipoles:
                samples["multipoles"].append(torch_multipole_qmc(rho, avg_spatial).cpu().numpy())
        if record:
            start = _clock(device)
            acc.accumulate(
                layers, stabilization=stabilization, left_up=left,
                right_qr_up=(rights, factors), weights=w_sweep, verify_j=False,
            )
            corr_time += _clock(device) - start

    result = {key: np.stack(rows) for key, rows in samples.items()}
    if not all(np.isfinite(arr).all() for arr in result.values()):
        raise FloatingPointError("nonfinite midpoint measurement")
    result.update(acceptance=(accepts / (slices * sweeps)).tolist(),
                  steps=steps.flatten().tolist(),
                  update_time=update_time, corr_time=corr_time,
                  cross=cross_max, idem=idem_max,
                  pair_count=acc.count * len(acc.unique_pairs) * chains if acc else 0,
                  corr=acc.export_chain_means() if acc and acc.count else None)
    return result


@torch.no_grad()
def run_gpu(
    n, g, theta, slices, warmup, sweeps, chains,
    seed=0, step=0.5, method="pcn", stabilization="full_qr",
    device=None, chunk_chains=None,
    angular=False, multipoles=True, correlator_tau_steps=None,
    measure_every=1, measure_offset=0, n_anchors=1, min_buffer=0, avg_spatial=True,
    auto_tune_step=True, bridge_weight=0.0, bridge_theta0=0.9, verify_j=True,
):
    """Run independent chains, transferring only measurement arrays for CPU statistics.

    On CUDA, chunk_chains is an upper bound; long paths may need smaller
    batches. The returned chunk_chains records the actual RNG partition.
    Kernel times are synchronized wall milliseconds per chain-operation, summed
    over sequential chunks. Initialization and host inference are excluded.
    """
    chunk = chains if chunk_chains is None else chunk_chains
    for name, value, minimum in (("n", n, 1), ("chains", chains, 2), ("slices", slices, 2),
                                 ("warmup", warmup, 0), ("sweeps", sweeps, 1),
                                 ("chunk_chains", chunk, 1), ("measure_every", measure_every, 1),
                                 ("measure_offset", measure_offset, 0)):
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    if slices % 2 or method not in ("mala", "pcn") or stabilization not in ("full_qr", "udv", "qr"):
        raise ValueError("require even slices, method pcn/mala, and stabilization full_qr/udv/qr")
    if not math.isfinite(g) or not 0.0 <= g <= 4.0 or not math.isfinite(theta) or theta <= 0.0:
        raise ValueError("require 0 <= g <= 4 and finite theta > 0")
    if not math.isfinite(bridge_weight) or bridge_weight < 0.0:
        raise ValueError("bridge_weight must be finite and >= 0")
    if not math.isfinite(bridge_theta0) or bridge_theta0 <= 0.0:
        raise ValueError("bridge_theta0 must be finite and > 0")
    if (not math.isfinite(step) or step < math.sqrt(2.0 * _TINY)
            or step > math.sqrt(float(np.finfo(float).max) / 2.0)
            or (method == "pcn" and step > 1.0)):
        raise ValueError("invalid proposal step")
    n, slices, chains, warmup, sweeps = map(int, (n, slices, chains, warmup, sweeps))
    chunk, measure_every, measure_offset = int(chunk), int(measure_every), int(measure_offset)
    device = _device(device)
    start = _clock(device)
    if device.type == "cuda":
        torch.cuda.reset_peak_memory_stats(device)
    dt = float(theta) / slices
    channels = TorchBandedChannels(n, g, dt, device)
    contact = TorchContactMeasurement(n, g, device)
    steps = [] if correlator_tau_steps is None else list(correlator_tau_steps)
    pairs = (build_time_pairs(slices, steps, n_anchors=n_anchors, min_buffer=min_buffer)[0]
             if steps else [])
    if device.type == "cuda":
        chunk = _cuda_chain_chunk(channels, slices, min(chains, chunk), pairs, bridge_weight > 0.0)
    chunks = []
    offsets = range(0, chains, chunk)
    seeds = np.random.SeedSequence(seed).spawn(len(offsets))
    for offset, child in zip(offsets, seeds):
        rng = torch.Generator(device=device)
        rng.manual_seed(int(child.generate_state(1, dtype=np.uint64)[0]))
        chunks.append(_run_chunk(
            channels, contact, theta, slices, warmup, sweeps, min(chunk, chains - offset), rng,
            step, method, stabilization, angular, multipoles, steps, measure_every,
            measure_offset, n_anchors, min_buffer, avg_spatial, auto_tune_step,
            bridge_weight, bridge_theta0, verify_j))

    def merged(key):
        return np.concatenate([c[key] for c in chunks], axis=1)

    acceptance = [x for c in chunks for x in c["acceptance"]]
    tuned = [x for c in chunks for x in c["steps"]]
    pairs = sum(c["pair_count"] for c in chunks)
    log_w_shift = _bridge_weight_log_scale(bridge_weight)
    weights = merged("weights")
    result = dict(n=n, g=float(g), theta=float(theta), dt=dt, slices=slices, warmup=warmup,
                  sweeps=sweeps, chains=chains, method=method, stabilization=stabilization,
                  seed=int(seed), backend="torch", step=float(step),
                  bridge_weight=float(bridge_weight), bridge_theta0=float(bridge_theta0),
                  weight_log_scale=float(log_w_shift),
                  n_anchors=int(n_anchors), min_buffer=int(min_buffer),
                  chunk_chains=int(min(chunk, chains)), device=str(device),
                  device_name=(torch.cuda.get_device_name(device) if device.type == "cuda"
                               else platform.processor() or "CPU"),
                  peak_cuda_mem_mib=(torch.cuda.max_memory_allocated(device) / 1024**2
                                     if device.type == "cuda" else 0.),
                  acceptance=float(np.mean(acceptance)), acceptance_by_chain=acceptance,
                  tuned_step=float(np.mean(tuned)), tuned_step_mean=float(np.mean(tuned)),
                  tuned_step_by_chain=tuned,
                  slice_update_ms_per_chain=1000.0 * sum(c["update_time"] for c in chunks) /
                  ((sweeps + warmup) * slices * chains),
                  correlator_ms_per_pair_per_chain=(1000.0 * sum(c["corr_time"] for c in chunks)
                                                    / pairs if pairs else 0.),
                  cross_slice_max_err=max(c["cross"] for c in chunks),
                  idempotency_max_err=max(c["idem"] for c in chunks))
    result.update(_measurement_summary(merged("samples"), weights=weights))
    if angular:
        result.update(summarize_angular(merged("angular"), weights=weights))
    if multipoles:
        result["multipoles"] = summarize_multipoles(merged("multipoles"), weights=weights)
    if pairs:
        raw = dict(chunks[0]["corr"])
        for key in _MEANS:
            raw[key] = {name: np.concatenate([c["corr"][key][name] for c in chunks])
                        for name in raw[key]}
        raw["chain_weights"] = np.concatenate([c["corr"]["chain_weights"] for c in chunks])
        raw["chain_weights_xf"] = (
            np.concatenate([c["corr"]["chain_weights_xf"][0] for c in chunks]),
            np.concatenate([c["corr"]["chain_weights_xf"][1] for c in chunks]),
        )
        result["correlators"] = summarize_correlators(
            raw, deterministic_weights=(float(bridge_weight) == 0.0)
        )
    result["wall_seconds"] = _clock(device) - start
    return result
