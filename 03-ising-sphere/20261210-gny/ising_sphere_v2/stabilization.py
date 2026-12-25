"""Thin-QR stabilized transport with positive-real diagonal phase preservation.

Implements Supplemental Material Sec. D [Eqs. (S22)-(S25)] of arXiv:2611.37075,
retaining fail-closed condition, QR residual, and cross-cut log-determinant/phase
consistency checks in the style of dqcp_v2.stabilization.
"""

from dataclasses import dataclass
from decimal import Decimal, getcontext
import numpy as np


class UnresolvedIsingNumerics(FloatingPointError):
    """Raised when a conditioning, residual, or cross-cut consistency gate fails."""


@dataclass(frozen=True)
class CutDiagnostics:
    max_condition: float
    max_qr_residual: float
    max_cut_logabs_spread: float
    max_cut_phase_spread: float


def qr_positive(raw, *, max_condition=1e10, max_residual=1e-11):
    """Thin QR with positive-real diagonal on R, returning (Q, log_abs_det_R, cond, res).

    Because R has strictly positive real diagonal entries, det(R) = exp(log_abs_det_R) > 0,
    so every complex phase of the Slater determinant remains untouched in the final overlap.
    """
    a = np.asarray(raw, dtype=np.complex128)
    if a.ndim != 2 or not np.isfinite(a).all():
        raise UnresolvedIsingNumerics("nonfinite matrix in qr_positive")
    q, r = np.linalg.qr(a, mode="reduced")
    diag = np.diag(r)
    abs_diag = np.abs(diag)
    if np.any(abs_diag <= 0.0) or not np.isfinite(abs_diag).all():
        raise UnresolvedIsingNumerics("singular triangular factor in qr_positive")
    phases = diag / abs_diag
    q = q * phases[None, :]
    r = phases.conj()[:, None] * r

    sv = np.linalg.svd(r, compute_uv=False)
    if sv[-1] <= 0.0 or not np.isfinite(sv).all():
        raise UnresolvedIsingNumerics("singular value underflow in qr_positive")
    cond = float(sv[0] / sv[-1])
    norm_a = max(float(np.linalg.norm(a)), np.finfo(float).tiny)
    res = float(np.linalg.norm(a - q @ r) / norm_a)
    if cond > max_condition or res > max_residual:
        raise UnresolvedIsingNumerics(f"QR gate failed: cond={cond:.3e}, res={res:.3e}")
    log_abs_det = float(np.sum(np.log(np.diag(r).real)))
    return q, log_abs_det, cond, res


def qr_transport_positive(layers, trial, *, max_condition=1e10, max_residual=1e-11):
    """Propagate orthonormal trial frame through layers[0..L-1] with positive-R QR."""
    q = np.asarray(trial, dtype=np.complex128).copy()
    eye = np.eye(q.shape[1])
    if np.max(np.abs(q.conj().T @ q - eye)) > max_residual:
        raise UnresolvedIsingNumerics("initial trial frame is not orthonormal")
    frames = [q]
    vols = [0.0]
    total_vol = 0.0
    worst_cond = 1.0
    worst_res = 0.0
    for layer in layers:
        q, lad, cond, res = qr_positive(
            layer @ q, max_condition=max_condition, max_residual=max_residual
        )
        total_vol += lad
        worst_cond = max(worst_cond, cond)
        worst_res = max(worst_res, res)
        frames.append(q)
        vols.append(total_vol)
    return np.asarray(frames), np.asarray(vols), worst_cond, worst_res


def overlap_det_and_green(q_left, q_right, vol_left, vol_right, *, max_condition=1e10, max_residual=1e-11):
    """Evaluate log|D|, unit phase D/|D|, and projector density rho = R (L^H R)^{-1} L^H."""
    ov = q_left.conj().T @ q_right
    if not np.isfinite(ov).all():
        raise UnresolvedIsingNumerics("nonfinite cut overlap")
    sv = np.linalg.svd(ov, compute_uv=False)
    dim = q_right.shape[0]
    if sv[-1] <= 64.0 * dim * np.finfo(float).eps:
        raise UnresolvedIsingNumerics("nearly singular cut overlap")
    cond = float(sv[0] / sv[-1])
    if cond > max_condition or not np.isfinite(cond):
        raise UnresolvedIsingNumerics(f"overlap condition gate failed: cond={cond:.3e}")
    phase, logabs = np.linalg.slogdet(ov)
    if phase == 0 or not np.isfinite(logabs):
        raise UnresolvedIsingNumerics("slogdet failed on cut overlap")
    phase = complex(phase / abs(phase))
    log_abs_total = float(vol_left + vol_right + logabs)
    # Right solve Z @ ov = q_right  <=>  ov.T @ Z.T = q_right.T
    z_mat = np.linalg.solve(ov.T, q_right.T).T
    rho = z_mat @ q_left.conj().T
    norm_rho = max(float(np.linalg.norm(rho)), 1.0)
    proj_res = float(np.linalg.norm(rho @ rho - rho) / norm_rho)
    if not np.isfinite(rho).all() or proj_res > max_residual:
        raise UnresolvedIsingNumerics(f"projector idempotency residual failed: {proj_res:.3e}")
    return {
        "rho": rho,
        "z_right": z_mat,
        "log_abs_det": log_abs_total,
        "phase": phase,
        "overlap_condition": cond,
        "projector_residual": proj_res,
    }


def midpoint_green_and_phase(layers, trial, *, max_condition=1e10, max_residual=1e-11):
    """Compute midpoint projector density rho_X, log|D[X]|, and phase e^{i phi_X}."""
    n_slices = len(layers)
    if n_slices < 2 or (n_slices % 2) != 0:
        raise ValueError("even number of slices >= 2 required for midpoint projection")
    mid = n_slices // 2
    r_frames, r_vols, rc, rr = qr_transport_positive(
        layers[:mid], trial, max_condition=max_condition, max_residual=max_residual
    )
    adj_left_layers = [layers[t].conj().T for t in range(n_slices - 1, mid - 1, -1)]
    l_frames, l_vols, lc, lr = qr_transport_positive(
        adj_left_layers, trial, max_condition=max_condition, max_residual=max_residual
    )
    cut = overlap_det_and_green(
        l_frames[-1], r_frames[-1], l_vols[-1], r_vols[-1],
        max_condition=max_condition, max_residual=max_residual,
    )
    return {
        **cut,
        "max_condition": max(rc, lc, cut["overlap_condition"]),
        "max_qr_residual": max(rr, lr, cut["projector_residual"]),
    }


def cross_cut_diagnostics(layers, trial, *, max_condition=1e10, max_residual=1e-11):
    """Evaluate rho_t, log|D|, and phase across ALL cuts t = 0..L_tau to certify stability."""
    n_slices = len(layers)
    r_frames, r_vols, rc, rr = qr_transport_positive(
        layers, trial, max_condition=max_condition, max_residual=max_residual
    )
    adj_layers = [layers[t].conj().T for t in range(n_slices - 1, -1, -1)]
    l_frames, l_vols, lc, lr = qr_transport_positive(
        adj_layers, trial, max_condition=max_condition, max_residual=max_residual
    )
    logabs_list = []
    phase_list = []
    greens = []
    worst_cond = max(rc, lc)
    worst_res = max(rr, lr)
    for t in range(n_slices + 1):
        ql = l_frames[n_slices - t]
        vl = l_vols[n_slices - t]
        cut = overlap_det_and_green(
            ql, r_frames[t], vl, r_vols[t],
            max_condition=max_condition, max_residual=max_residual,
        )
        logabs_list.append(cut["log_abs_det"])
        phase_list.append(cut["phase"])
        greens.append(cut["rho"])
        worst_cond = max(worst_cond, cut["overlap_condition"])
        worst_res = max(worst_res, cut["projector_residual"])
    logabs_arr = np.asarray(logabs_list)
    phase_arr = np.asarray(phase_list)
    log_spread = float(np.ptp(logabs_arr))
    phase_spread = float(np.max(np.abs(phase_arr - phase_arr[0])))
    if log_spread > max_residual or phase_spread > max_residual:
        raise UnresolvedIsingNumerics(
            f"cross-cut invariance gate failed: log_spread={log_spread:.3e}, phase_spread={phase_spread:.3e}"
        )
    return np.asarray(greens), logabs_arr, phase_arr, CutDiagnostics(
        max_condition=worst_cond,
        max_qr_residual=worst_res,
        max_cut_logabs_spread=log_spread,
        max_cut_phase_spread=phase_spread,
    )


def verify_path_high_precision(layers, trial, *, precision_digits=50):
    """50-digit Decimal spot-check of midpoint rho_X, log|D[X]|, and phase e^{i phi_X}.

    Directly multiplies the exact supplied binary64 slice matrices in high-precision
    complex Decimal arithmetic without QR truncation and solves the midpoint overlap
    via Gaussian elimination with partial pivoting, providing an empirical check on
    transverse QR rounding accumulation.
    """
    b64 = midpoint_green_and_phase(layers, trial)
    n_slices = len(layers)
    mid = n_slices // 2
    dim, n0 = trial.shape

    with local_decimal_precision(precision_digits):
        def to_dec_mat(arr):
            out = [[(Decimal(0), Decimal(0)) for _ in range(arr.shape[1])] for _ in range(arr.shape[0])]
            for i in range(arr.shape[0]):
                for j in range(arr.shape[1]):
                    z = complex(arr[i, j])
                    out[i][j] = (Decimal.from_float(z.real), Decimal.from_float(z.imag))
            return out

        def c_add(a, b):
            return (a[0] + b[0], a[1] + b[1])

        def c_sub(a, b):
            return (a[0] - b[0], a[1] - b[1])

        def c_mul(a, b):
            return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

        def c_conj(a):
            return (a[0], -a[1])

        def c_abs2(a):
            return a[0] * a[0] + a[1] * a[1]

        def c_div(a, b):
            den = c_abs2(b)
            return ((a[0] * b[0] + a[1] * b[1]) / den, (a[1] * b[0] - a[0] * b[1]) / den)

        def mat_mul(a, b):
            r, k_dim, c = len(a), len(b), len(b[0])
            out = [[(Decimal(0), Decimal(0)) for _ in range(c)] for _ in range(r)]
            for i in range(r):
                ai = a[i]
                oi = out[i]
                for k in range(k_dim):
                    aik = ai[k]
                    if aik[0] == 0 and aik[1] == 0:
                        continue
                    bk = b[k]
                    for j in range(c):
                        oi[j] = c_add(oi[j], c_mul(aik, bk[j]))
            return out

        def mat_conj_T(a):
            r, c = len(a), len(a[0])
            return [[c_conj(a[i][j]) for i in range(r)] for j in range(c)]

        r_mat = to_dec_mat(trial)
        for t in range(mid):
            r_mat = mat_mul(to_dec_mat(layers[t]), r_mat)

        l_mat = to_dec_mat(trial)
        for t in range(n_slices - 1, mid - 1, -1):
            l_mat = mat_mul(mat_conj_T(to_dec_mat(layers[t])), l_mat)

        lh = mat_conj_T(l_mat)
        ov = mat_mul(lh, r_mat)

        # Solve ov @ X = lh (n0 x n0 system with dim RHS columns) and compute det(ov)
        aug = [ov[i][:] + lh[i][:] for i in range(n0)]
        det_sign = 1
        det_prod = (Decimal(1), Decimal(0))
        for col in range(n0):
            piv = max(range(col, n0), key=lambda r: c_abs2(aug[r][col]))
            if piv != col:
                aug[col], aug[piv] = aug[piv], aug[col]
                det_sign = -det_sign
            piv_val = aug[col][col]
            det_prod = c_mul(det_prod, piv_val)
            for j in range(col, n0 + dim):
                aug[col][j] = c_div(aug[col][j], piv_val)
            for r in range(n0):
                if r == col:
                    continue
                factor = aug[r][col]
                if factor[0] == 0 and factor[1] == 0:
                    continue
                for j in range(col, n0 + dim):
                    aug[r][j] = c_sub(aug[r][j], c_mul(factor, aug[col][j]))

        if det_sign < 0:
            det_prod = (-det_prod[0], -det_prod[1])
        sol = [row[n0:] for row in aug]
        rho_dec = mat_mul(r_mat, sol)

        rho_hp = np.array(
            [[complex(float(rho_dec[i][j][0]), float(rho_dec[i][j][1])) for j in range(dim)] for i in range(dim)],
            dtype=np.complex128,
        )
        abs_det = c_abs2(det_prod).sqrt()
        log_abs_hp = float(abs_det.ln())
        phase_hp = complex(float(det_prod[0] / abs_det), float(det_prod[1] / abs_det))

    return {
        "precision_digits": precision_digits,
        "max_abs_rho_diff": float(np.max(np.abs(b64["rho"] - rho_hp))),
        "abs_log_weight_diff": abs(b64["log_abs_det"] - log_abs_hp),
        "abs_phase_diff": float(abs(b64["phase"] - phase_hp)),
        "max_condition": b64["max_condition"],
    }


class local_decimal_precision:
    def __init__(self, prec):
        self.prec = int(prec)
        self._old = None

    def __enter__(self):
        self._old = getcontext().prec
        getcontext().prec = self.prec

    def __exit__(self, exc_type, exc_val, exc_tb):
        getcontext().prec = self._old
