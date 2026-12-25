"""Sector-weight diagnostics for verified AB J and T states.

For the project's Sp(4) weights (a,b), the restriction to (s_A,s_B)
contains (1,0) only at a=b+2, and (0,0) only at a=b. Thus the first Casimir
gap is 3 for J and 2 for T. At fixed Lz=L, the angular gap is 2*(L+1).
"""
from math import isfinite, sqrt

QUANTA = {"current": (1, 3., 3.), "stress": (2, 0., 2.)}


def impurities(target, l2, c2, h_residual=None):
    """Upper estimates on target leakage, assuming exact symmetry and moments.

    The optional energy bound covers *only* the change upon exact projection
    onto these two quantum numbers. It does not bound truncation or root errors.
    """
    ell, casimir, gap = QUANTA[target]
    dl = l2 - ell*(ell+1)
    dc = c2 - casimir
    if not all(isfinite(x) and x >= -1e-8 for x in (dl, dc)):
        raise ValueError("moment below the sector floor")
    internal = min(1., max(dc, 0.) / gap)
    angular = min(1., max(dl, 0.) / (2*(ell+1)))
    union = min(1., internal + angular)
    shift = None
    if h_residual is not None:
        if not isfinite(h_residual) or h_residual < 0:
            raise ValueError("invalid residual norm")
        if union < 1:
            shift = h_residual * sqrt(union/(1.-union))
    return dict(internal=internal, angular=angular, union=union, shift=shift)
