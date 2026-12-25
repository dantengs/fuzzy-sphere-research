"""Midpoint Wick estimators in the physical density and pair channels."""

import numpy as np

from .model import _max_spin_coefficient


class ContactMeasurement:
    """Measure energy and one vector component squared from an up-spin density.

    Each row of the result holds (energy, m2) for one independent chain.
    Orbital sums select a+b=c+d in the maximum-pair-spin pseudopotential.
    The setup stores O(n^3) nonzero entries and each chain costs O(n^3).
    """

    def __init__(self, n, g):
        if not isinstance(n, int) or isinstance(n, bool) or n < 1 or not np.isfinite(g):
            raise ValueError("require a positive integer n and a finite coupling")
        self.n = n
        self.g = float(g)
        self.metric = np.tile([1., -1.], n)
        indices = []
        weights = []
        for total in range(2*n - 1):
            first = np.arange(max(0, total - n + 1), min(total, n - 1) + 1)
            second = total - first
            coeff = np.array([_max_spin_coefficient(n, int(a), int(b))
                              for a, b in zip(first, second)])
            a, c = np.meshgrid(first, first, indexing="ij")
            indices.append(np.stack((a.ravel(), (total-a).ravel(),
                                     c.ravel(), (total-c).ravel())))
            weights.append(np.outer(coeff, coeff).ravel())
        self.quartets = np.concatenate(indices, axis=1)
        self.weights = np.concatenate(weights)

    def __call__(self, rho_up):
        rho_up = np.asarray(rho_up)
        n = self.n
        if rho_up.ndim != 3 or rho_up.shape[1:] != (2*n, 2*n) or len(rho_up) == 0:
            raise ValueError("rho_up must have shape (chains, 2*n, 2*n) with at least one chain")
        rho_down = (np.eye(2*n) - self.metric[:, None] *
                    rho_up.conj().swapaxes(1, 2) * self.metric[None, :])
        # Block rho[c,a] carries <c†_(a,v) c_(c,w)> at indices [w,v].
        up = rho_up.reshape(-1, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
        down = rho_down.reshape(-1, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
        charge = up.trace(axis1=3, axis2=4) + down.trace(axis1=3, axis2=4)
        chains = len(up)
        dtype = np.result_type(up, down, np.complex128)
        energy = np.zeros(chains, dtype=dtype)
        # Cap advanced-index gather buffers. Each orbital block is 2×2.
        chunk = max(1, 16 * 1024**2 // (chains * dtype.itemsize * 24))
        for start in range(0, len(self.weights), chunk):
            part = slice(start, start + chunk)
            a, b, c, d = self.quartets[:, part]
            density = charge[:, c, a] * charge[:, d, b]
            for spin in (up, down):
                density -= np.einsum("bqij,bqji->bq", spin[:, d, a], spin[:, c, b])
            # P creates ↑0,↓1 plus ↑1,↓0. Spin is block diagonal, so both
            # contractions conserve spin and there is no interspin exchange.
            pairing = np.einsum("bqij,bqij->bq", up[:, c, a], down[:, d, b, ::-1, ::-1])
            energy += np.einsum("bq,q->b", density - self.g * pairing, self.weights[part])

        # M = tau_z spin_z. Normal-ordering M² adds particle number 2*n.
        mu = self.metric[:, None] * rho_up
        md = self.metric[:, None] * rho_down
        mean = (mu - md).trace(axis1=1, axis2=2)
        exchange = np.einsum("bij,bji->b", mu, mu) + np.einsum("bij,bji->b", md, md)
        m2 = (mean**2 + 2*n - exchange) / n**2
        return np.column_stack((energy.real, m2.real))
