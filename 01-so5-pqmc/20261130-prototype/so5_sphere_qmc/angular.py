"""Projected vector structure factors for the uniform and axial dipole modes.

The flavor component is Gamma = tau_z * spin_z. The orbital weights are
integrals of Y_00 and Y_10 against an LLL orbital, in units of Y_00.
Only the spatial M=0 component enters. It has the same expectation as the
average over the 2L+1 components for the rotationally scalar trial used here.
"""

import numpy as np


def orbital_weights(n):
    """Return weights (L=0, L=1) for orbitals ordered from m=-s to +s."""
    if not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError("n must be a positive orbital count")
    s = (n - 1) / 2
    m = np.arange(n) - s
    return np.stack([np.ones(n), np.sqrt(3) * m / (s + 1)])


def angular_qmc(rho_up):
    """Return the real midpoint Wick estimates (S0, S1) for each chain."""
    rho_up = np.asarray(rho_up)
    if (rho_up.ndim != 3 or rho_up.shape[1] != rho_up.shape[2]
            or rho_up.shape[1] == 0 or rho_up.shape[1] % 2):
        raise ValueError("expected a batch of square up-spin densities of dimension 2*n")
    dim = rho_up.shape[-1]
    n = dim // 2
    metric = np.tile([1, -1], n)
    rho_down = np.eye(dim) - metric[:, None] * rho_up.conj().swapaxes(-1, -2) * metric
    weights = np.repeat(orbital_weights(n), 2, axis=1) * metric
    diag_up = rho_up.diagonal(axis1=-2, axis2=-1)
    diag_down = rho_down.diagonal(axis1=-2, axis2=-1)
    mean = (diag_up - diag_down) @ weights.T
    one_body = (diag_up + diag_down) @ (weights**2).T
    # tr(W rho W rho), with no conjugation: a midpoint density is oblique.
    exchange = rho_up * rho_up.swapaxes(-1, -2) + rho_down * rho_down.swapaxes(-1, -2)
    two_body_exchange = np.einsum("li,cij,lj->cl", weights, exchange, weights)
    return (mean**2 + one_body - two_body_exchange).real / n**2


def angular_ed(states, state, n):
    """Return (S0, S1) from the diagonal operators in the ED Fock basis."""
    psi = np.asarray(state)
    if psi.shape != (len(states),):
        raise ValueError("ED ket and basis lengths differ")
    probabilities = np.abs(psi)**2
    norm = probabilities.sum()
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("ED ket must have finite, positive norm")
    weights = orbital_weights(n)
    charge = np.empty((len(states), n))
    for i, bits in enumerate(states):
        for m in range(n):
            occ = int(bits) >> (4 * m)
            charge[i, m] = (occ & 1) - ((occ >> 1) & 1) - ((occ >> 2) & 1) + ((occ >> 3) & 1)
    return probabilities @ ((charge @ weights.T / n)**2) / norm


def summarize_angular(samples):
    """Compute independent-chain errors and a paired delete-one-chain ratio SE."""
    samples = np.asarray(samples, dtype=float)
    if samples.ndim != 3 or samples.shape[0] == 0 or samples.shape[1] < 2 or samples.shape[2] != 2:
        raise ValueError("expected (sweeps>=1, chains>=2, 2) angular samples")
    if not np.isfinite(samples).all():
        raise ValueError("angular samples must be finite")
    means = samples.mean(axis=0)
    chains = len(means)
    total = means.mean(axis=0)
    se = means.std(axis=0, ddof=1) / np.sqrt(chains)
    result = {}
    for i, name in enumerate(("s0", "s1")):
        result[name] = float(total[i])
        result[name + "_se"] = float(se[i])
        result[name + "_chain_means"] = means[:, i].tolist()
    ratio, ratio_se = None, None
    tolerance = 8 * np.finfo(float).eps * np.max(abs(means[:, 0]))
    if abs(total[0]) <= tolerance:
        status = "zero_mean_s0"
    else:
        ratio = float(1 - total[1] / total[0])
        leave_one = (means.sum(axis=0) - means) / (chains - 1)
        if np.any(abs(leave_one[:, 0]) <= tolerance):
            status = "zero_leave_one_chain_s0"
        else:
            ratios = 1 - leave_one[:, 1] / leave_one[:, 0]
            ratio_se = float(np.sqrt((chains - 1) * np.mean((ratios - ratios.mean())**2)))
            status = "ok"
    result.update(correlation_ratio=ratio, correlation_ratio_se=ratio_se,
                  correlation_ratio_status=status)
    return result
