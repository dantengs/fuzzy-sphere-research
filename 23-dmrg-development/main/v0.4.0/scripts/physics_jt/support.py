"""Scalar cross-check for two candidate minima of one affine variational problem."""
from math import fsum, isfinite


def exchange(x0, x1, a0, a1, slope0, slope1):
    """Compare each candidate against the other at its own parameter.

    For a coupling scan, use x=g, a=<H(g)>+lambda*<C2>+eta*<L2>, slope=-<H_p>.
    Keep lambda, eta and sector fixed. The slope must be the expectation
    of the coefficient of x on that same normalized state, not a fitted derivative.
    For a penalty scan at fixed g use x=lambda and slope=<C2>, for example.

    A negative left_margin means candidate 1 beats candidate 0 at x0.
    A negative right_margin means candidate 0 beats candidate 1 at x1.
    All outputs are in energy units. Choose tolerances outside this helper.
    No ordering is required. The check is necessary for two global minima
    of the same feasible set, not sufficient for convergence or branch identity.
    """
    vals = tuple(float(v) for v in (x0, x1, a0, a1, slope0, slope1))
    if not all(map(isfinite, vals)):
        raise ValueError("non-finite support input")
    x0, x1, a0, a1, slope0, slope1 = vals
    dx = x1-x0
    left = fsum((a1, -a0, -dx*slope1))
    right = fsum((a0, -a1, dx*slope0))
    if not (isfinite(left) and isfinite(right)):
        raise ValueError("non-finite support margin")
    return dict(left_margin=left, right_margin=right, violation=max(0., -left, -right))
