"""Unweighted sensitivity check using only https://arxiv.org/html/2611.20214v1#S4.T6."""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

HERE = Path(__file__).resolve().parent
MODELS = [("sqrt_linear", .5, 1), ("inverse_linear", 1., 1),
          ("sqrt_quadratic", .5, 2), ("inverse_quadratic", 1., 2),
          ("free_power", None, 1)]


def fit(n, y, model, p, degree):
    # Scaling x by a constant keeps x**0, x, x**2 comparable and leaves D unchanged.
    q = n[0] / n

    def design(power):
        return np.vander(q**power, degree + 1, increasing=True)

    def mse(power):
        X = design(power)
        coef = np.linalg.lstsq(X, y, rcond=None)[0]
        return np.mean((X @ coef - y)**2)

    free = p is None
    if free:
        opt = minimize_scalar(mse, bounds=(.001, 30.), method="bounded",
                              options={"xatol": 1e-10})
        assert opt.success and .002 < opt.x < 29.999
        p = opt.x
    X = design(p)
    coef, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    assert rank == degree + 1
    D, a = coef[:2]
    b = coef[2] if degree == 2 else 0.
    turn = n[0] * (-2*b/a)**(1/p) if a*b < 0 else ""
    if free:
        # Independent simultaneous nonlinear fit from p=1, without profiling.
        ref = least_squares(lambda z: z[0] + z[1]*q**z[2] - y,
                            [y[-1], y[0]-y[-1], 1.], bounds=([-np.inf, -np.inf, 0.], np.inf),
                            ftol=1e-14, xtol=1e-14, gtol=1e-14)
        assert ref.success
        np.testing.assert_allclose([D, a, p], ref.x, atol=2e-6, rtol=0)
        rounding = ""  # Refitting p is nonlinear. No linear bound applies.
    else:
        # Verify D using a centered, rescaled polynomial in unscaled N**(-p).
        ref = np.polynomial.Polynomial.fit(n**(-p), y, degree)
        np.testing.assert_allclose(D, ref(0.), atol=1e-10, rtol=0)
        w = np.linalg.pinv(X)[0]
        np.testing.assert_allclose(w @ X, np.eye(degree+1)[0], atol=1e-10, rtol=0)
        rounding = .0005 * np.abs(w).sum()
    max_abs = np.max(np.abs(X @ coef - y))
    return (int(n[0]), len(n), model, p, D, a, b, mse(p)**.5, max_abs, rounding, turn)


if __name__ == "__main__":
    N, g, y = np.loadtxt(HERE / "table6.csv", delimiter=",", skiprows=1).T
    np.testing.assert_array_equal(N, np.arange(5, 13))
    assert np.isfinite(g).all() and np.all(np.diff(y) < -.001)
    print("Successive decreases in Delta_s_eff:", np.round(-np.diff(y), 3))
    rows = [fit(N[i:], y[i:], *m) for i in (0, 2, 4) for m in MODELS]
    with (HERE / "fits.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow("Nmin n model p D a b rms max_abs max_rounding_shift_D N_turn".split())
        writer.writerows(rows)
    print("Cross-checks passed for all", len(rows), "fits.")
