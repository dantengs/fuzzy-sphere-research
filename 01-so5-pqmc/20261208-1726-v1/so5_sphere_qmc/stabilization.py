"""Full-space block QR and conditioning of an occupied Slater frame.

In moving orthonormal coordinates [Q,V] a layer has blocks

    [Q',V']^H B [Q,V] = [[A, K], [C, D]],   B Q = Q' A + V' C.

QR makes C zero in exact arithmetic.  A transports occupied coordinates,
and D transports deviations transverse to the occupied subspace.  Dropping
D, even when all diagonal pivots of A are nonzero, loses the information
needed to distinguish a long boost from a boost followed by its inverse.

For a perturbed plane Q + V E the exact graph recurrence is

    E' = D E A^-1 + (C - E' K E) A^-1 .

Use the maximum norm on a prefix of graph matrices. For local source
bounds w_i h, matrix Cauchy-Schwarz gives ||E_t|| <= G_t h, with
G_t^2 = ||sum w_i L_i L_i^H|| ||sum w_i R_i^H R_i||. L_i and R_i
are the intervening products of the computed transverse blocks and local
inverses. Retain the supremum over *all* cuts, including bridge ancestors.

Measured block residuals give h(r) = a + b r + c r^2 on the ball of
radius r, with Lipschitz bound b + 2 c r. With G = max G_t, divide by
1-G b to obtain r >= A0 + A2 r^2. The smaller root encloses the exact
graph when 4 A0 A2 < 1. The cutoff is an additional accuracy requirement:
a graph angle below 1e-5 radians. It is never a replacement for the
contraction test.
"""

from copy import copy

import numpy as np


def adjoint(a):
    return a.conj().swapaxes(-1, -2)


def _norm_bound(a):
    """Upper bound for spectral norm (exact for a scalar)."""
    a_abs = np.abs(a)
    one = a_abs.sum(axis=-2).max(axis=-1)
    inf = a_abs.sum(axis=-1).max(axis=-1)
    # In a long product the positive Gramians are often nearly low rank.
    return np.minimum(np.sqrt(one) * np.sqrt(inf),
                      np.linalg.norm(a, axis=(-2, -1)))


def log_volume(factor):
    pivots = np.abs(factor.diagonal(axis1=-2, axis2=-1))
    if not np.all(np.isfinite(pivots)) or np.any(pivots <= 0):
        raise FloatingPointError("singular or nonfinite diagonal in block QR")
    return np.log(pivots).sum(axis=-1)


def check_layers(layers):
    """Check the model's J identity only on individual, unmultiplied layers."""
    dim = layers.shape[-1]
    metric = np.tile([1., -1.], dim // 2)
    # Bound product roundoff by ||B||_F^2. Account also for expm roundoff.
    for layer in layers:
        gram = adjoint(layer) @ (metric[:, None] * layer)
        error = _norm_bound(gram - np.diag(metric))
        scale = np.sum(np.abs(layer)**2, axis=(-2, -1))
        if np.any(~np.isfinite(error)) or np.any(error > 64 * dim * np.finfo(float).eps * scale):
            raise FloatingPointError("layer violates the J-pseudo-unitary transfer identity")


_EPS = np.finfo(float).eps
MAX_CERTIFIED_RADIUS = 1.e-5


def overlap_error(n, scale, left_radius, right_radius):
    """Weyl perturbation of a cut, including formation of its local product."""
    left = np.asarray(left_radius)
    right = np.asarray(right_radius)
    scale = np.asarray(scale)
    delta = (32 * n * _EPS + left + right + left * right) * scale
    if (np.any(left < 0) or np.any(right < 0) or np.any(scale < 0)
            or not np.all(np.isfinite(delta))):
        raise FloatingPointError("invalid occupied overlap error budget")
    return delta


def check_overlap(overlap, scale, left_radius=None, right_radius=None):
    """Distance to singularity relative to the operands (also works at N=1).

    A relative condition number of the already formed overlap misses a
    cancelled scalar or a cancelled multiple of the identity.  Here scale
    bounds the norm product of the factors *before* contraction. Both
    incoming graph perturbations contribute (r_L + r_R + r_L r_R) ||B||.
    Standalone legacy calls without a transport budget retain their old guard.
    """
    if not np.all(np.isfinite(overlap)):
        raise FloatingPointError("nonfinite occupied overlap")
    minimum = np.linalg.svd(overlap, compute_uv=False)[..., -1]
    left = np.sqrt(_EPS) if left_radius is None else left_radius
    right = np.sqrt(_EPS) if right_radius is None else right_radius
    if np.any(minimum <= overlap_error(overlap.shape[-1], scale, left, right)):
        raise FloatingPointError("unresolved occupied overlap at a projector cut")


def _certified_radius(a0, a2):
    """Upper enclosure of the small root, requiring strict contraction."""
    # Round the discriminant product out and the denominator down. A final
    # upward rounding encloses the quotient, including the linear case.
    a0, a2 = np.asarray(a0), np.asarray(a2)
    disc = np.nextafter(4.0 * a0 * a2, np.inf)
    # The subtraction is exact for disc in [1/2,1] (Sterbenz).
    # Else its relative rounding error is <= u. Four eps cover the
    # subtraction, square root, sum and quotient even if all round inward.
    denom = 1.0 + np.sqrt(np.maximum(0., 1.0 - disc))
    radius = np.nextafter((2.0 * (1. + 4.*_EPS)) * a0 / denom, np.inf)
    if np.any(~((a0 >= 0) & (a2 >= 0) & (disc < 1.)
                & (radius < MAX_CERTIFIED_RADIUS) & (2.0 * a2 * radius < 1.))):
        raise FloatingPointError("full-space projector transport cannot resolve transverse roundoff "
                                 "(no strict contraction within the graph radius cutoff)")
    return radius


def _frob(a):
    return np.linalg.norm(a, axis=(-2, -1))


class FrameTransport:
    """Propagate a binary64 frame and certify its exact same-layer graph."""

    def __init__(self, trial):
        n = trial.shape[-1]
        if trial.shape[-2] != 2*n or trial.dtype not in (np.float64, np.complex128):
            raise ValueError("full-space QR requires a binary64 half-dimensional frame")
        self.q = trial
        self.v = np.linalg.qr(trial, mode="complete")[0][..., n:]
        self.eye = np.eye(n, dtype=trial.dtype)
        self.full_eye = np.eye(2*n, dtype=trial.dtype)
        self.p = np.zeros(trial.shape[:-2] + (n, n), dtype=trial.dtype)
        self.s = np.zeros_like(self.p)
        self.radius = np.zeros(trial.shape[:-2])
        self.p_norm = self.s_norm = self.radius
        self.gain = self.linear = self.quadratic = self.radius
        # Reduction/norm slack also covers complex arithmetic. For an m-term
        # complex dot the absolute error is <= gamma_(2m+2) sqrt(2) |x|^T |y|
        # (u = eps/2). We use 4(m+1) eps, including the norm evaluation.
        self.slack = 64. * n * n * _EPS
        if self.slack >= 1.e-3:
            raise FloatingPointError("full-space QR roundoff model exceeded")
        self._check_basis(np.concatenate((self.q, self.v), axis=-1))

    def _check_basis(self, full):
        # ||fl(F^H F)-F^H F|| <= 4(2n+1) eps ||F||_F^2. The
        # diagonal of the measured Gram establishes ||F||_F^2 <= 2.01 n.
        defect = _frob(adjoint(full) @ full - self.full_eye)
        if np.any(~(defect <= self.slack)):
            raise FloatingPointError("full-space QR frame lost orthogonality")
        # Thus ||F|| and ||F^-1|| are both <= 1+2*slack.
        return defect

    def _update(self, weight, linear, quadratic):
        # p,s dominate the exact PSD sums in Hermitian part. Frobenius is
        # enough here and permits a cheap bound on subsequent GEMM errors.
        inflate = 1. + self.slack
        self.p_norm = _frob(self.p) * inflate
        self.s_norm = _frob(self.s) * inflate
        gain = np.sqrt(self.p_norm) * np.sqrt(self.s_norm) * inflate
        self.gain = np.maximum(self.gain, gain)
        self.linear = np.maximum(self.linear, linear / weight)
        self.quadratic = np.maximum(self.quadratic, quadratic / weight)
        # Monotone upper enclosures for coefficient arithmetic. Store prefix
        # maxima before dividing, since a contraction must hold at every cut.
        a = self.gain
        b = self.gain * self.linear * inflate
        c = self.gain * self.quadratic * inflate
        denom = np.maximum(0., 1. - b)
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            self.radius = _certified_radius(a * inflate / denom, c * inflate / denom)

    def rotated(self, rotation):
        """Bound the rounding of both rotated bases, retaining their history."""
        new = copy(self)
        new.q = rotation @ self.q
        new.v = rotation @ self.v
        full = np.concatenate((new.q, new.v), axis=-1)
        new._check_basis(full)
        n = self.q.shape[-1]
        # The ideal block map in the rounded output coordinates differs
        # from I by F_new^-1 times the residual of the matrix product.
        err = 4. * (2*n + 1) * _EPS * _frob(rotation) * np.sqrt(2*n) * (1. + 8*self.slack)
        new.p = self.p + (err*(1.+self.slack) + self.slack*self.p_norm)[..., None, None] * self.eye
        new.s = self.s + (err*(1.+self.slack) + self.slack*self.s_norm)[..., None, None] * self.eye
        new._update(err, 2. * err, err)
        return new

    def advance(self, layer):
        n = self.q.shape[-1]
        occupied = layer @ self.q
        full, r = np.linalg.qr(occupied, mode="complete")
        q, v = full[..., :n], full[..., n:]
        a = r[..., :n, :]
        log_scale = log_volume(a)
        self._check_basis(full)
        inv = np.linalg.solve(a, np.broadcast_to(self.eye, a.shape))
        transverse = adjoint(full) @ (layer @ self.v)
        k, d = transverse[..., :n, :], transverse[..., n:, :]

        slack = self.slack
        guard = 1. + 8. * slack
        layer_norm = _frob(layer) * guard
        a_norm = _frob(a) * guard
        inv_norm = _norm_bound(inv) * guard
        # Use the *computed* X=inv and d as the exact linear cocycle.
        # Never assume the triangular solve was exact. In the rounded
        # basis F', let BQ=Q'A+F'[U;C], BV=F'[k+H;d+J].
        # Product rounding and ||F'^-1|| give the following joint bounds.
        # sqrt(2)*gamma_(2m+2) < 1.5*(m+1)*eps for our size guard.
        # The inner dimensions of BQ and Q'A are 2n and n respectively.
        # Also retain the historic 32n eps local budget, using ||B||_F.
        mul_error = np.maximum(32. * n * _EPS * layer_norm,
                               1.5 * np.sqrt(n) * _EPS *
                               ((2*n + 1) * layer_norm + (n + 1) * a_norm))
        col_error = (_frob(occupied - q @ a) + mul_error) * guard
        eta = col_error * inv_norm
        transverse_error = 4. * slack * layer_norm
        inverse_residual = (_frob(self.eye - a @ inv)
                            + 4.*(n+1)*_EPS * a_norm * np.sqrt(n) * inv_norm) * guard
        linear = eta + transverse_error * inv_norm + inverse_residual
        beta = (_frob(k) * guard + transverse_error) * inv_norm

        # Diagonal padding dominates the norm error of two rounded GEMMs
        # and an addition. For X P X^H this error is bounded by
        # 16(n+1)eps ||X||_F^2 ||P||_F, including final addition roundoff.
        # ||d||_F <= (1+8*slack)||B||_F, ||inv||_F <= sqrt(n)||inv||_2.
        pad = 16.*(n+1)*_EPS
        wp = eta*(1.+slack) + pad * layer_norm**2 * self.p_norm
        ws = eta*(1.+slack) + pad * n * inv_norm**2 * self.s_norm
        self.p = (d @ self.p) @ adjoint(d) + wp[..., None, None] * self.eye
        self.s = (adjoint(inv) @ self.s) @ inv + ws[..., None, None] * self.eye
        self._update(eta, linear, beta)
        self.q, self.v = q, v
        return q, a, log_scale
