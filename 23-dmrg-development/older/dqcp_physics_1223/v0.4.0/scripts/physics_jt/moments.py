"""A diagnostic for one angular sector, not a replacement for variational H."""
from math import isfinite, sqrt


def estimate(ell, energy, l2, r_h, r_l2, r_sum):
    """r_sum refers to H+L2. Constant shifts cancel in residual norms.

    Only for commuting real H and L2, fixed Lz=ell and moments above
    numerical noise. Drop the diagnostic if nonzero leakage is unresolved.
    """
    if ell not in (1, 2) or not all(isfinite(v) for v in (energy, l2, r_h, r_l2, r_sum)):
        raise ValueError("invalid angular diagnostic input")
    mu = l2 - ell*(ell+1)
    if min(r_h, r_sum) < 0. or r_l2 <= 0. or mu <= 0.:
        raise ValueError("need resolved nonzero leakage")
    nu = r_l2*r_l2 + mu*mu
    lower = mu*mu / nu
    upper = min(1., mu / (2*(ell+1)))
    if lower > upper or upper >= 1.:
        raise ValueError("inconsistent moments or insufficient overlap")
    cov = (r_sum*r_sum - r_h*r_h - r_l2*r_l2)/2
    mixed = energy - mu*cov/(r_l2*r_l2)
    bound = r_h*sqrt((upper-lower)/((1.-upper)*(1.-lower)))
    return dict(mu=mu, nu=nu, lower=lower, upper=upper, covariance=cov,
                mixed=mixed, bound=bound)
