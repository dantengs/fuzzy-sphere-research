"""Positive-diagonal batched QR stabilization and general-matrix unequal-time Greens.

Reuses dqcp_v2.stabilization primitives while tracking the exact 2-layer complex
phase (det O_layer)^2 / |det O_layer|^2 and generalizing unequal_time_greens_qr_many
from J-pseudo-unitary paths to arbitrary invertible single-layer paths via the
inverse-adjoint dual path (B_t^{-1})^dagger on the orthogonal trial complement.
"""

import numpy as np
from dqcp_v2.stabilization import (
    UnresolvedNumerics,
    adjoint,
    stabilized_cut_greens,
)


def qr_step_positive(raw, *, max_condition=1e10, max_residual=1e-11):
    """Batched thin QR with strictly positive real diagonal on R.

    raw has shape (chains, dim, n_occ). Returns (q, r, log_abs_det_r, worst_cond, worst_res).
    """
    a = np.asarray(raw, dtype=np.complex128)
    if a.ndim != 3 or not np.isfinite(a).all():
        raise UnresolvedNumerics("nonfinite input in qr_step_positive")
    q, r = np.linalg.qr(a, mode="reduced")
    diag = np.diagonal(r, axis1=-2, axis2=-1)
    abs_diag = np.abs(diag)
    if np.any(abs_diag <= 0.0) or not np.isfinite(abs_diag).all():
        raise UnresolvedNumerics("singular R factor in qr_step_positive")
    phases = diag / abs_diag
    q = q * phases[:, None, :]
    r = phases.conj()[:, :, None] * r

    sv = np.linalg.svd(r, compute_uv=False)
    if np.any(sv[:, -1] <= 0.0) or not np.isfinite(sv).all():
        raise UnresolvedNumerics("SVD underflow in qr_step_positive")
    cond = sv[:, 0] / sv[:, -1]
    norm_a = np.maximum(np.linalg.norm(a, axis=(-2, -1)), np.finfo(float).tiny)
    res = np.linalg.norm(a - q @ r, axis=(-2, -1)) / norm_a
    worst_cond = float(np.max(cond))
    worst_res = float(np.max(res))
    if worst_cond > max_condition or worst_res > max_residual:
        raise UnresolvedNumerics(
            f"positive QR gate failed: cond={worst_cond:.3e}, res={worst_res:.3e}"
        )
    log_det = np.sum(np.log(np.diagonal(r, axis1=-2, axis2=-1).real), axis=-1)
    return q, r, log_det, worst_cond, worst_res


def qr_history_positive(layers, frame, *, max_condition=1e10, max_residual=1e-11):
    """Batched forward QR history with det(R_t) > 0 so determinant phases stay intact."""
    b = np.asarray(layers, dtype=np.complex128)
    q = np.asarray(frame, dtype=np.complex128).copy()
    if b.ndim != 4 or q.ndim != 3 or b.shape[1] != q.shape[0] or b.shape[2:] != (q.shape[1], q.shape[1]):
        raise ValueError("incompatible batched layers/frame")
    eye = np.eye(q.shape[-1], dtype=np.complex128)
    if np.max(np.abs(adjoint(q) @ q - eye)) > max_residual:
        raise UnresolvedNumerics("initial frame is not orthonormal")

    vols = np.zeros(q.shape[0], dtype=np.float64)
    frames = [q.copy()]
    history = [vols.copy()]
    worst_cond = 1.0
    worst_res = 0.0
    for layer in b:
        q, _r, lad, c_max, r_max = qr_step_positive(
            layer @ q, max_condition=max_condition, max_residual=max_residual
        )
        vols = vols + lad
        worst_cond = max(worst_cond, c_max)
        worst_res = max(worst_res, r_max)
        frames.append(q.copy())
        history.append(vols.copy())
    return np.asarray(frames), np.asarray(history), worst_cond, worst_res


def overlap_weight_and_density(
    q_left, q_right, vol_left, vol_right, *, compute_density=True, max_condition=1e10, max_residual=1e-11
):
    """Evaluate 2-layer log|det|^2, exact 2-layer phase e^{2i theta}, and single-layer density D."""
    ov = adjoint(q_left) @ q_right
    if not np.isfinite(ov).all():
        raise UnresolvedNumerics("nonfinite overlap")
    sv = np.linalg.svd(ov, compute_uv=False)
    dim = q_right.shape[-2]
    if np.any(sv[:, -1] <= 64.0 * dim * np.finfo(float).eps):
        raise UnresolvedNumerics("nearly singular overlap")
    cond = sv[:, 0] / sv[:, -1]
    worst_cond = float(np.max(cond))
    if not np.isfinite(cond).all() or worst_cond > max_condition:
        raise UnresolvedNumerics(f"overlap condition gate failed: {worst_cond:.3e}")

    phase1, logabs = np.linalg.slogdet(ov)
    if np.any(phase1 == 0) or not np.isfinite(logabs).all():
        raise UnresolvedNumerics("slogdet failed on overlap")
    phase1 = phase1 / np.abs(phase1)
    log_weight_2layer = 2.0 * (vol_left + vol_right + logabs)
    phase_2layer = phase1 * phase1

    density = None
    if compute_density:
        density = q_right @ np.linalg.solve(ov, adjoint(q_left))
        norm_d = np.maximum(np.linalg.norm(density, axis=(-2, -1)), 1.0)
        proj_res = np.linalg.norm(density @ density - density, axis=(-2, -1)) / norm_d
        if not np.isfinite(density).all() or float(np.max(proj_res)) > max_residual:
            raise UnresolvedNumerics("projector residual gate failed")

    return {
        "log_weight": log_weight_2layer,
        "phase_2layer": phase_2layer,
        "phase_1layer": phase1,
        "density": density,
        "max_condition": worst_cond,
    }


def midpoint_state(layers, trial, *, max_condition=1e10, max_residual=1e-11):
    """Return midpoint single-layer density D, 2-layer log|det|^2, and 2-layer phase."""
    b = np.asarray(layers, dtype=np.complex128)
    n_slices = len(b)
    if n_slices < 2 or (n_slices % 2) != 0:
        raise ValueError("even number of slices >= 2 required")
    mid = n_slices // 2
    t = np.asarray(trial, dtype=np.complex128)
    if t.ndim == 2:
        t = np.broadcast_to(t, (b.shape[1], t.shape[0], t.shape[1])).copy()

    r_frames, r_vols, rc, rr = qr_history_positive(
        b[:mid], t, max_condition=max_condition, max_residual=max_residual
    )
    l_frames, l_vols, lc, lr = qr_history_positive(
        adjoint(b[mid:][::-1]), t, max_condition=max_condition, max_residual=max_residual
    )
    cut = overlap_weight_and_density(
        l_frames[-1],
        r_frames[-1],
        l_vols[-1],
        r_vols[-1],
        compute_density=True,
        max_condition=max_condition,
        max_residual=max_residual,
    )
    return {
        **cut,
        "max_condition": max(rc, lc, cut["max_condition"]),
        "max_qr_residual": max(rr, lr),
    }


def unequal_time_greens_general_many(
    layers, dual_layers, trial, trial_perp, pairs, *, max_condition=1e10, max_residual=1e-11
):
    """Stabilized G(t2,t1) and H(t1,t2) for arbitrary invertible single-layer paths.

    By exact complementary subspace duality:
      - History 0 on (B_t, Q_T) yields H(t1, t2) = <c^dag(t2)^T c(t1)^T>
      - History 1 on ((B_t^{-1})^dag, Q_T^perp) yields tilde_H(t1, t2) = G(t2, t1)^dagger,
        where G_ij(t2, t1) = <c_i(t2) c_j^dag(t1)> for 0 <= t1 <= t2 <= L_tau.
    Both histories invert only growing upper-triangular QR factors R_t.
    """
    b = np.asarray(layers, dtype=np.complex128)
    bd = np.asarray(dual_layers, dtype=np.complex128)
    if b.shape != bd.shape or b.ndim != 4:
        raise ValueError("layers and dual_layers must have identical 4D shape")
    chains = b.shape[1]
    dim = b.shape[2]
    t = np.asarray(trial, dtype=np.complex128)
    tp = np.asarray(trial_perp, dtype=np.complex128)
    if t.ndim == 2:
        t = np.broadcast_to(t, (chains, t.shape[0], t.shape[1])).copy()
    if tp.ndim == 2:
        tp = np.broadcast_to(tp, (chains, tp.shape[0], tp.shape[1])).copy()

    pairs = tuple((int(p[0]), int(p[1])) for p in pairs)
    if not pairs or any(not (0 <= p0 <= p1 <= len(b)) for p0, p1 in pairs):
        raise ValueError("invalid time pairs")

    # Equal-time cut densities and cross-cut diagnostics directly from dqcp_v2
    densities, diagnostics = stabilized_cut_greens(
        b, t, max_condition=max_condition, max_residual=max_residual
    )

    # Also evaluate exact 2-layer phase at midpoint cut
    rh0 = qr_history_positive(b, t, max_condition=max_condition, max_residual=max_residual)
    lh0 = qr_history_positive(adjoint(b[::-1]), t, max_condition=max_condition, max_residual=max_residual)
    mid = len(b) // 2
    mid_info = overlap_weight_and_density(
        lh0[0][len(b) - mid],
        rh0[0][mid],
        lh0[1][len(b) - mid],
        rh0[1][mid],
        compute_density=False,
        max_condition=max_condition,
        max_residual=max_residual,
    )

    rh1 = qr_history_positive(bd, tp, max_condition=max_condition, max_residual=max_residual)
    lh1 = qr_history_positive(adjoint(bd[::-1]), tp, max_condition=max_condition, max_residual=max_residual)

    holes = [{}, {}]
    for h_idx, (path_b, rh, lh) in enumerate(((b, rh0, lh0), (bd, rh1, lh1))):
        right_frames = rh[0]
        left_frames = lh[0]
        for start in sorted({p[0] for p in pairs}):
            targets = sorted({p[1] for p in pairs if p[0] == start})
            q = right_frames[start].copy()
            factors = []
            current = start
            for end in targets:
                while current < end:
                    q, r_fac, _lad, _c, _r = qr_step_positive(
                        path_b[current] @ q,
                        max_condition=max_condition,
                        max_residual=max_residual,
                    )
                    factors.append(r_fac)
                    current += 1
                ql = left_frames[len(path_b) - end]
                ov = adjoint(ql) @ q
                sv = np.linalg.svd(ov, compute_uv=False)
                if np.any(sv[:, -1] <= 64.0 * dim * np.finfo(float).eps) or np.any(
                    sv[:, 0] / sv[:, -1] > max_condition
                ):
                    raise UnresolvedNumerics("interval overlap unresolved")
                x = np.linalg.solve(ov, adjoint(ql))
                for fac in reversed(factors):
                    x = np.linalg.solve(fac, x)
                h_mat = right_frames[start] @ x
                if not np.isfinite(h_mat).all():
                    raise UnresolvedNumerics("nonfinite interval hole Green function")
                holes[h_idx][(start, end)] = h_mat

    pair_results = [
        {
            "G_t2_t1": adjoint(holes[1][p]),
            "H_t1_t2": holes[0][p],
            "density_t1": densities[p[0]],
            "density_t2": densities[p[1]],
        }
        for p in pairs
    ]
    return {
        "pairs": pair_results,
        "densities": densities,
        "log_weight": mid_info["log_weight"],
        "phase_2layer": mid_info["phase_2layer"],
        "diagnostics": diagnostics,
    }
