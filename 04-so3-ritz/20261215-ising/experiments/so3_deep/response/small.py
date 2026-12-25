"""Blind small-shell contact validation for n = 3 through 6.

Stage alongside explicit.py, charges.py and neutral.py.
All columns use the real determinant convention of capped/explicit.py.
No solver inputs, stored moments or Hamiltonian eigensystems are used.
Source-only implementation, not numerically executed during preparation.
"""

from itertools import combinations

import numpy as np

import explicit as cap
from charges import states
from neutral import Shell, _contact, _incidence


__all__ = ["calculate"]

_REAL = np.longdouble
_PSD_TOL = 1.0e-9


def _psd(matrix, label):
    """Check a possibly singular small Gram matrix without modifying it."""
    cap._check(matrix, matrix.T, label + " symmetry")
    a = np.asarray(matrix, dtype=np.float64)
    if not np.all(np.isfinite(a)):
        raise ArithmeticError(label + " nonfinite")
    scale = max(1.0, float(np.max(np.abs(a))))
    try:
        np.linalg.cholesky(
            0.5 * (a + a.T) + _PSD_TOL * scale * np.eye(len(a))
        )
    except np.linalg.LinAlgError as exc:
        raise ArithmeticError(label + " positivity") from exc


def _as_list(array):
    a = np.asarray(array, dtype=np.float64)
    if not np.all(np.isfinite(a)):
        raise ArithmeticError("nonfinite JSON output")
    return a.tolist()


def calculate(n):
    """Return depth-major pole lengths and unrestricted scalar G, X, X2."""
    if type(n) is not int or not 3 <= n <= 6:
        raise ValueError("n must be an integer from 3 through 6")

    u = 2 * n - 1
    shell = Shell(n)
    basis = shell.states
    if not np.array_equal(states(n), basis):
        raise ArithmeticError("independent neutral enumeration")

    filled = sum(9 << (4 * i) for i in range(n))
    pos = int(np.searchsorted(basis, filled))
    if pos >= len(basis) or int(basis[pos]) != filled:
        raise ArithmeticError("filled determinant")

    f = np.zeros(len(basis))
    f[pos] = 1.0

    # Independent density action from all six flavor-pair channels.
    density_modes = [
        _incidence(basis, _contact(n, [(a, b, 1.0)]), True)
        for a, b in combinations(range(4), 2)
    ]

    def density(z):
        return 2 * shell.squared(density_modes, z)

    casimir = sum(op.T @ op for op in shell.spin).tocsr()

    def project(z):
        return cap._project(n, casimir, 0, z)

    # Literal analytic scalar seeds in orbital-major coordinates.
    rs, transfers, _ = cap._transfers(n, basis, filled)
    df = shell.h(f) - u * f
    xf = shell.potential(f) - u * f
    af = density(f) - 2 * u * f

    cap._check(df, -transfers[:, 0], "DF transfer")
    cap._check(xf, transfers[:, 0], "XF transfer")
    cap._check(xf, -df, "XF equals minus DF")
    cap._zero(af, "AF vanishes")

    projected = project(transfers)
    cap._check(project(f[:, None])[:, 0], shell.a, "singlet shell")
    cap._check(projected.sum(axis=1), n * shell.a, "scalar closure")
    cap._check(
        projected[:, 0],
        shell.potential(shell.a) - u * shell.a,
        "projected contact transfer",
    )

    d = n * (n + 1) // 2
    seeds = [f]
    anchors = [shell.a]
    for j, r in enumerate(rs[1:-1], start=1):
        dr = 2 * (n - 1 - r) + 1
        coefficient = _REAL(dr) / _REAL(d - u)
        seeds.append(transfers[:, j] + coefficient * transfers[:, 0])
        anchors.append(projected[:, j] + coefficient * projected[:, 0])

    initial = np.column_stack(seeds)
    anchor = np.column_stack(anchors)
    count = initial.shape[1]
    width = cap._DEPTH * count

    # Preserve the exact capped scalar recurrence, CAR bridge, branch
    # order, rejected lengths and zero columns of the explicit validator.
    bridge, d_op, c_raw, excitation = cap._raw_operators(n, basis)
    seed = bridge.T @ np.asarray(initial, dtype=_REAL)
    cap._check(bridge @ seed, initial, "CAR coordinate bridge")

    occupation = sum(
        (basis >> (4 * i + flavor)) & 1
        for i in range(n) for flavor in (1, 2)
    )
    cap._check(
        np.asarray(abs(bridge) @ excitation).ravel(),
        occupation,
        "excitation coordinates",
    )

    pole, lengths, dpole = cap._chains(
        seed, d_op, excitation <= 4, _REAL(1)
    )
    if pole.shape != (len(basis), width) or lengths.shape != (width,):
        raise ArithmeticError("pole dimensions")
    if not np.array_equal(
        np.any(pole != 0, axis=0), lengths > cap._CUTOFF
    ):
        raise ArithmeticError("pole deflation mask")

    raw = bridge @ pole
    draw = bridge @ dpole
    cap._check(draw, shell.h(raw) - u * raw, "full raw D action")
    cap._zero(raw[occupation > 4], "raw pole support")

    # Project on the complete neutral space before taking any moments.
    psi = project(raw)
    raw_projected = cap._project(n, c_raw, 0, pole)
    cap._check(bridge @ raw_projected, psi, "independent singlet projection")
    cap._check(
        psi[:, :count] * lengths[None, :count],
        anchor,
        "absolute projected seed normalization",
    )

    # Every action below includes all reachable neutral determinants.
    hpsi = shell.h(psi)
    vpsi = shell.potential(psi)
    rhopsi = density(psi)
    dp = hpsi - u * psi
    xp = vpsi - u * psi
    ap = rhopsi - 2 * u * psi

    cap._check(hpsi + vpsi, rhopsi, "density decomposition")
    cap._check(xp, ap - dp, "X equals A minus D")
    cap._check(dp, bridge @ (d_op @ raw_projected), "independent full D")
    cap._check(dp, project(draw), "D projector commutation")

    del d_op, c_raw, dpole, raw_projected, pole, seed

    vraw = shell.potential(raw)
    rhoraw = density(raw)
    cap._check(draw + u * raw + vraw, rhoraw, "raw density decomposition")
    cap._check(project(vraw), vpsi, "V projector commutation")
    cap._check(project(rhoraw), rhopsi, "density projector commutation")
    cap._check(
        density(occupation[:, None] * raw),
        occupation[:, None] * rhoraw,
        "density excitation commutation",
    )
    cap._zero(rhoraw[occupation > 4], "density preserves pole support")

    for vector, name in ((psi, "Psi"), (dp, "D"), (xp, "X"), (ap, "A")):
        for error, label in zip(
            shell.differences(vector, "S"),
            ("orbital L2", "internal C2", "raw PH"),
        ):
            cap._zero(error, name + " " + label)

    # Direct unrestricted moments. No projection or support mask is
    # inserted between the two contact actions.
    g, x1, x2 = cap._moments(psi, xp)
    b = psi.T @ dp
    k = dp.T @ dp
    a1 = psi.T @ ap
    a2 = ap.T @ ap
    m = ap.T @ dp

    for matrix, label in (
        (g, "G"), (x1, "X"), (x2, "X2"),
        (b, "B"), (k, "K"), (a1, "A1"), (a2, "A2"),
    ):
        if matrix.shape != (width, width):
            raise ArithmeticError(label + " dimensions")
        cap._check(matrix, matrix.T, label + " Hermiticity")

    cap._check(x1, a1 - b, "first contact reconstruction")
    cap._check(x2, a2 + k - m - m.T, "second contact reconstruction")
    cap._check(raw.T @ psi, g, "one-sided G projection")
    cap._check(raw.T @ xp, x1, "one-sided X projection")
    cap._check(
        (vraw - u * raw).T @ xp,
        x2,
        "one-sided X2 projection",
    )

    # Test unrestricted adjoint identities, including both orders of
    # mixed insertions. H and V need not commute with each other.
    for action, shift, left, name in (
        (shell.h, u, dp, "D"),
        (shell.potential, u, xp, "X"),
        (density, 2 * u, ap, "A"),
    ):
        for right, other in ((dp, "D"), (xp, "X"), (ap, "A")):
            cap._check(
                psi.T @ (action(right) - shift * right),
                left.T @ right,
                name + " " + other + " adjoint",
            )

    # Positivity is checked on the actual trial columns, including
    # dependent and deflated directions. No shifted matrix is returned.
    for vectors, hv, vv, rv, name in (
        (raw, draw + u * raw, vraw, rhoraw, "raw"),
        (psi, hpsi, vpsi, rhopsi, "projected"),
    ):
        _psd(vectors.T @ hv, name + " H")
        _psd(vectors.T @ vv, name + " V")
        _psd(vectors.T @ rv, name + " density")

    _psd(g, "G")
    _psd(x2, "X2")
    _psd(
        np.block([[g, x1], [x1.T, x2]]),
        "joint Psi X",
    )
    _psd(
        np.block([
            [g, b, a1],
            [b.T, k, m.T],
            [a1.T, m, a2],
        ]),
        "joint Psi D A",
    )

    return {
        "n": n,
        "lengths": _as_list(lengths),
        "G": _as_list(g),
        "X": _as_list(x1),
        "X2": _as_list(x2),
    }
