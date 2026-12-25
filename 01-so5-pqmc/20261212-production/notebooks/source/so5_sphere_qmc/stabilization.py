"""Full-space block QR and conditioning of an occupied Slater frame.

In moving orthonormal coordinates [Q,V] a layer has blocks

    [Q',V']^H B [Q,V] = [[A, K], [C, D]],   B Q = Q' A + V' C.

QR makes C zero in exact arithmetic.  A transports occupied coordinates,
and D transports deviations transverse to the occupied subspace.  Dropping
D, even when all diagonal pivots of A are nonzero, loses the information
needed to distinguish a long boost from a boost followed by its inverse.

For a perturbed plane Q + V E the exact graph recurrence is

    E' = D E A^-1 + (C - E' K E) A^-1 .

For additive errors of norms <= h_i the solution of the linear recurrence
is sum L_i F_i R_i. Matrix Cauchy-Schwarz bounds its norm by
sqrt(||sum h_i L_i L_i^H|| ||sum h_i R_i^H R_i||), with L_i and R_i
the intervening products of D and inverse A. Both positive sums are
updated online. With r=sqrt(eps), choose h_i = eta_i + 2 beta_i r^2,
where eta_i budgets the local residual and beta_i bounds ||K|| ||A^-1||.
On the ball ||E||<=r the nonlinear source is bounded by h_i and its
Lipschitz constant by h_i/r. Thus if the bound is < r at every cut the
graph map is a contraction on that ball. Weighting each slice locally
avoids assigning the worst residual to every slice of a long path.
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


def check_overlap(overlap, scale):
    """Distance to singularity relative to the operands (also works at N=1).

    A relative condition number of the already formed overlap misses a
    cancelled scalar or a cancelled multiple of the identity.  Here scale
    bounds the norm product of the factors *before* contraction. Both
    incoming planes can have graph errors of norm r, giving the perturbation
    bound (2 r + r^2) ||B|| for the normalized cut L^H B R.
    """
    if not np.all(np.isfinite(overlap)):
        raise FloatingPointError("nonfinite occupied overlap")
    minimum = np.linalg.svd(overlap, compute_uv=False)[..., -1]
    radius = np.sqrt(np.finfo(float).eps)
    if np.any(minimum <= (2 * radius + radius**2) * scale):
        raise FloatingPointError("unresolved occupied overlap at a projector cut")


class FrameTransport:
    """Propagate an orthonormal frame and its full-space stability data."""

    def __init__(self, trial):
        self.q = trial
        # This also supports general orthonormal starting frames (bridges).
        n = trial.shape[-1]
        self.v = np.linalg.qr(trial, mode="complete")[0][..., n:]
        self.eye = np.eye(n, dtype=trial.dtype)
        self.p = np.zeros_like(adjoint(trial) @ trial)
        self.s = np.zeros_like(self.p)
        self.radius = np.zeros(trial.shape[:-2])

    def rotated(self, rotation):
        """A unitary insertion rotates both frames with unit graph gain."""
        new = copy(self)
        new.q = rotation @ self.q
        new.v = rotation @ self.v
        source = 32 * self.q.shape[-1] * self.eye
        new.p = self.p + source
        new.s = self.s + source
        new.radius = self.radius + 32 * self.q.shape[-1] * np.finfo(float).eps
        return new

    def advance(self, layer):
        n = self.q.shape[-1]
        occupied = layer @ self.q
        full, r = np.linalg.qr(occupied, mode="complete")
        q, v = full[..., :n], full[..., n:]
        a = r[..., :n, :]
        log_scale = log_volume(a)
        # This is a local inverse of the triangular coordinate change. Never
        # form the inverse of a long transfer product.
        inv = np.linalg.solve(a, np.broadcast_to(self.eye, a.shape))
        transverse = adjoint(full) @ (layer @ self.v)
        k, d = transverse[..., :n, :], transverse[..., n:, :]
        inv_norm = np.sqrt(_norm_bound(adjoint(inv) @ inv))
        eps = np.finfo(float).eps
        # Enclose the measured QR residual plus roundoff of local matrix
        # products. Unit roundoff errors in either input frame matter even
        # when the observed lower-left block happens to round exactly to 0.
        scale = np.sqrt(_norm_bound(adjoint(layer) @ layer))
        roundoff = 32 * n * eps * scale
        residual = _norm_bound(occupied - q @ a)
        eta = (residual + roundoff) * inv_norm
        beta = (_norm_bound(k) + roundoff) * inv_norm
        source = ((eta / eps + 2 * beta)[..., None, None]) * self.eye
        self.p = source + (d @ self.p) @ adjoint(d)
        self.s = source + (adjoint(inv) @ self.s) @ inv
        radius = eps * np.sqrt(_norm_bound(self.p)) * np.sqrt(_norm_bound(self.s))
        if not np.all(np.isfinite(radius)) or np.any(radius >= np.sqrt(eps)):
            raise FloatingPointError(
                f"full-space projector transport cannot resolve transverse roundoff "
                f"(graph radius {np.max(radius):.3g}, local error {np.max(eta):.3g})"
            )
        self.radius = radius
        self.q, self.v = q, v
        return q, a, log_scale
