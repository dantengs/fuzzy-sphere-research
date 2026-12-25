"""Synthetic spectral identity, with no fit and no reads of any real data.

Use units Theta_0=1. Source energies 0,2 with equal trial amplitudes.
Each row of O_i is a different target state. Columns label source states.
"""
import json
import numpy as np


def spectrum(case):
    u, v, w = np.array([[1., 2., 1.], [1., -1., 2.], [2., 1., -1.]])
    op = np.zeros((3, 3, 2))  # operator, target, source
    op[:, 0, 0] = u
    op[:, 2, 0] = w
    if case == "A":
        op[:, 1, 1] = v
        return np.array([2., 3., 4.]), op
    if case == "B":
        op[:, 1, 0] = np.exp(-1)*v
        return np.array([2., 1., 4.]), op
    raise ValueError(case)


def matrix(case, theta, tau, fraction):
    gap, op = spectrum(case)
    ds = np.array([0., 2.])
    left = fraction*(theta-tau)
    right = theta-tau-left
    early = op @ np.exp(-left*ds)
    late = op @ np.exp(-right*ds)
    return (late*np.exp(-tau*gap)) @ early.T / np.exp(-theta*ds).sum()


def check():
    grids = [j/192 for j in range(1, 17)]  # 0.08*j / 15.36
    fractions = (.25, .5, .75)
    results = {}
    for theta in (1., 2.):
        diff, smallest = [], []
        for tau in grids:
            for fraction in fractions:
                a, b = [matrix(s, theta, tau, fraction) for s in ("A", "B")]
                for c in (a, b):
                    assert np.allclose(c, c.T)
                    smallest.append(float(np.linalg.eigvalsh(c)[0]))
                diff.append(float(np.abs(a-b).max()))
        assert min(smallest) > 0.
        if theta == 1.:
            assert max(diff) < 1.e-13
        else:
            assert min(diff) > .1
        results[theta] = dict(matrix_pairs=len(diff), max_abs_diff=max(diff),
                              min_over_pairs_of_max_abs_diff=min(diff))
    gaps = {}
    for s in ("A", "B"):
        e, o = spectrum(s)
        assert np.linalg.norm(o[:, e.argmin(), 0]) > 0.
        gaps[s] = float(e.min())
    return dict(synthetic_only=True, lowest_gaps_in_inverse_Theta0=gaps,
                by_Theta_over_Theta0=results)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, allow_nan=False))
