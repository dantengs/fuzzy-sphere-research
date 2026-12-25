"""Conservative numerical resolution for the profiled protected-spectrum score.

Requires an identified eigenenergy error bound epsilon for every selected energy.
Small eigenpair residuals provide spectral distance, not eigenstate identification;
the caller must separately pass representation and low-window completeness gates.
"""
import math

ENERGY_NAMES = ("vacuum", "phi", "S", "T2", "J", "stress", "dphi", "dS", "dT2", "ddphi")
TARGETS = (2.0, 3.0, 1.0, 1.0, 1.0, 2.0)


def _finite(x, name):
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise ValueError(f"{name} must be a finite real number")
    try:
        value = float(x)
    except OverflowError as exc:
        raise ValueError(f"{name} exceeds finite float range") from exc
    if not math.isfinite(value):
        raise ValueError(f"{name} must be a finite real number")
    return value


def score_error_bound(energies, energy_error):
    """Return a bound on |Q_true-Q_observed|, including the refitted scale.

    For x=e/t, u=ones/sqrt(6), v=x/||x||, profiled Q=||(I-u*u')v||.
    Each difference e has error <=2*epsilon, so ||delta x|| <= rho with
    rho=2*epsilon*sqrt(sum(1/t**2)). Normalization obeys
    ||(x+dx)/||x+dx||-x/||x|||| <= 2*||dx||/||x||.
    The orthogonal projector has norm one, hence the bound below, capped by
    Q's [0,1] range. No min-core-gap approximation or fixed-alpha assumption.
    """
    epsilon = _finite(energy_error, "energy_error")
    if epsilon < 0:
        raise ValueError("energy_error must be nonnegative")
    try:
        E = {k: _finite(energies[k], k) for k in ENERGY_NAMES}
    except (KeyError, TypeError) as exc:
        raise ValueError("all ten identified energies are required") from exc
    gaps = (E["J"]-E["vacuum"], E["stress"]-E["vacuum"],
            E["dphi"]-E["phi"], E["dS"]-E["S"],
            E["dT2"]-E["T2"], E["ddphi"]-E["phi"])
    if not all(math.isfinite(e) and e > 0 for e in gaps):
        raise ValueError("protected gaps must be finite and positive")
    norm_x = math.hypot(*(e/t for e, t in zip(gaps, TARGETS)))
    rho = epsilon * (2 * math.sqrt(math.fsum(1/t**2 for t in TARGETS)))
    if not math.isfinite(norm_x) or not math.isfinite(rho) or rho >= norm_x:
        raise ValueError("energy precision cannot resolve the protected score direction")
    return min(1.0, 2 * (rho/norm_x))


def score_resolution(energies, energy_error):
    """Ten times the score-error bound; sum both candidates' values to compare.

    The factor ten is an explicit safety margin, not a statistical confidence level.
    """
    return 10.0 * score_error_bound(energies, energy_error)
