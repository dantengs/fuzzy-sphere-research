"""Portable 106-bit complex Double-Double (float64 hi+lo) linear algebra and QR stabilization.

Works identically on Windows and Linux (independent of platform longdouble width).
Used for adaptive precision promotion on ill-conditioned projector paths so no
high-condition configuration is ever discarded or degraded past binary64 accuracy.
"""
from functools import lru_cache
import numpy as np

try:
    import numba as _nb
    _njit = lambda fn: _nb.njit(cache=True)(fn)
except ImportError:  # pragma: no cover
    _njit = lambda fn: fn


@_njit
def _two_sum(a, b):
    s = a + b
    v = s - a
    e = (a - (s - v)) + (b - v)
    return s, e


@_njit
def _two_prod(a, b):
    p = a * b
    c = 134217729.0  # 2^27 + 1 Veltkamp split
    ca = c * a
    ah = ca - (ca - a)
    al = a - ah
    cb = c * b
    bh = cb - (cb - b)
    bl = b - bh
    e = ((ah * bh - p) + ah * bl + al * bh) + al * bl
    return p, e


@_njit
def dd_add(ah, al, bh, bl):
    sh, sl = _two_sum(ah, bh)
    th, tl = _two_sum(al, bl)
    sl += th
    sh, sl = _two_sum(sh, sl)
    sl += tl
    sh, sl = _two_sum(sh, sl)
    return sh, sl


@_njit
def dd_mul(ah, al, bh, bl):
    ph, pl = _two_prod(ah, bh)
    pl += ah * bl + al * bh
    ph, pl = _two_sum(ph, pl)
    return ph, pl


@_njit
def dd_div(ah, al, bh, bl):
    q1 = ah / bh
    ph, pl = dd_mul(q1, 0.0, bh, bl)
    rh, rl = dd_add(ah, al, -ph, -pl)
    q2 = (rh + rl) / bh
    return _two_sum(q1, q2)


@_njit
def dd_sqrt(ah, al):
    if ah <= 0.0:
        return 0.0, 0.0
    x = np.sqrt(ah)
    px, pl = _two_prod(x, x)
    eh, el = dd_add(ah, al, -px, -pl)
    dx = (eh + el) / (2.0 * x)
    return _two_sum(x, dx)


@_njit
def zdd_add(arh, arl, aih, ail, brh, brl, bih, bil):
    rrh, rrl = dd_add(arh, arl, brh, brl)
    rih, ril = dd_add(aih, ail, bih, bil)
    return rrh, rrl, rih, ril


@_njit
def zdd_mul(arh, arl, aih, ail, brh, brl, bih, bil):
    t1h, t1l = dd_mul(arh, arl, brh, brl)
    t2h, t2l = dd_mul(aih, ail, bih, bil)
    rrh, rrl = dd_add(t1h, t1l, -t2h, -t2l)
    t3h, t3l = dd_mul(arh, arl, bih, bil)
    t4h, t4l = dd_mul(aih, ail, brh, brl)
    rih, ril = dd_add(t3h, t3l, t4h, t4l)
    return rrh, rrl, rih, ril


@_njit
def dd_matmul(arh, arl, aih, ail, brh, brl, bih, bil):
    m, k_dim = arh.shape
    n = brh.shape[1]
    crh = np.zeros((m, n), dtype=np.float64)
    crl = np.zeros((m, n), dtype=np.float64)
    cih = np.zeros((m, n), dtype=np.float64)
    cil = np.zeros((m, n), dtype=np.float64)
    for i in range(m):
        for k in range(k_dim):
            a_rh = arh[i, k]; a_rl = arl[i, k]
            a_ih = aih[i, k]; a_il = ail[i, k]
            if a_rh == 0.0 and a_ih == 0.0 and a_rl == 0.0 and a_il == 0.0:
                continue
            for j in range(n):
                prh, prl, pih, pil = zdd_mul(
                    a_rh, a_rl, a_ih, a_il,
                    brh[k, j], brl[k, j], bih[k, j], bil[k, j],
                )
                crh[i, j], crl[i, j], cih[i, j], cil[i, j] = zdd_add(
                    crh[i, j], crl[i, j], cih[i, j], cil[i, j], prh, prl, pih, pil
                )
    return crh, crl, cih, cil


@_njit
def dd_qr_step(mat_rh, mat_rl, mat_ih, mat_il):
    """2-pass DGKS reorthogonalized QR in 106-bit complex DD with R_{jj} > 0."""
    m, n = mat_rh.shape
    q_rh = mat_rh.copy(); q_rl = mat_rl.copy()
    q_ih = mat_ih.copy(); q_il = mat_il.copy()
    r_rh = np.zeros((n, n), dtype=np.float64); r_rl = np.zeros((n, n), dtype=np.float64)
    r_ih = np.zeros((n, n), dtype=np.float64); r_il = np.zeros((n, n), dtype=np.float64)
    log_det = 0.0
    for j in range(n):
        for _pass in range(2):
            for i in range(j):
                drh, drl, dih, dil = 0.0, 0.0, 0.0, 0.0
                for k in range(m):
                    prh, prl, pih, pil = zdd_mul(
                        q_rh[k, i], q_rl[k, i], -q_ih[k, i], -q_il[k, i],
                        q_rh[k, j], q_rl[k, j], q_ih[k, j], q_il[k, j],
                    )
                    drh, drl, dih, dil = zdd_add(drh, drl, dih, dil, prh, prl, pih, pil)
                r_rh[i, j], r_rl[i, j], r_ih[i, j], r_il[i, j] = zdd_add(
                    r_rh[i, j], r_rl[i, j], r_ih[i, j], r_il[i, j], drh, drl, dih, dil
                )
                for k in range(m):
                    prh, prl, pih, pil = zdd_mul(
                        q_rh[k, i], q_rl[k, i], q_ih[k, i], q_il[k, j] * 0.0 + q_il[k, i],
                        drh, drl, dih, dil,
                    )
                    q_rh[k, j], q_rl[k, j], q_ih[k, j], q_il[k, j] = zdd_add(
                        q_rh[k, j], q_rl[k, j], q_ih[k, j], q_il[k, j],
                        -prh, -prl, -pih, -pil,
                    )
        nrm_h, nrm_l = 0.0, 0.0
        for k in range(m):
            t1h, t1l = dd_mul(q_rh[k, j], q_rl[k, j], q_rh[k, j], q_rl[k, j])
            t2h, t2l = dd_mul(q_ih[k, j], q_il[k, j], q_ih[k, j], q_il[k, j])
            sh, sl = dd_add(t1h, t1l, t2h, t2l)
            nrm_h, nrm_l = dd_add(nrm_h, nrm_l, sh, sl)
        nh, nl = dd_sqrt(nrm_h, nrm_l)
        r_rh[j, j], r_rl[j, j] = nh, nl
        log_det += np.log(nh) + (nl / nh)
        inv_h, inv_l = dd_div(1.0, 0.0, nh, nl)
        for k in range(m):
            q_rh[k, j], q_rl[k, j] = dd_mul(q_rh[k, j], q_rl[k, j], inv_h, inv_l)
            q_ih[k, j], q_il[k, j] = dd_mul(q_ih[k, j], q_il[k, j], inv_h, inv_l)
    return q_rh, q_rl, q_ih, q_il, r_rh, r_rl, r_ih, r_il, log_det


@_njit
def dd_solve_gauss_with_logabs(arh, arl, aih, ail, brh, brl, bih, bil):
    """Partial-pivoting Gaussian elimination in 106-bit complex DD; also returns log|det A|."""
    n = arh.shape[0]
    m = brh.shape[1]
    ar_h = arh.copy(); ar_l = arl.copy(); ai_h = aih.copy(); ai_l = ail.copy()
    xr_h = brh.copy(); xr_l = brl.copy(); xi_h = bih.copy(); xi_l = bil.copy()
    logabs = 0.0
    for k in range(n):
        piv = k
        best = ar_h[k, k] ** 2 + ai_h[k, k] ** 2
        for i in range(k + 1, n):
            val = ar_h[i, k] ** 2 + ai_h[i, k] ** 2
            if val > best:
                best = val; piv = i
        if piv != k:
            for j in range(n):
                ar_h[k, j], ar_h[piv, j] = ar_h[piv, j], ar_h[k, j]
                ar_l[k, j], ar_l[piv, j] = ar_l[piv, j], ar_l[k, j]
                ai_h[k, j], ai_h[piv, j] = ai_h[piv, j], ai_h[k, j]
                ai_l[k, j], ai_l[piv, j] = ai_l[piv, j], ai_l[k, j]
            for j in range(m):
                xr_h[k, j], xr_h[piv, j] = xr_h[piv, j], xr_h[k, j]
                xr_l[k, j], xr_l[piv, j] = xr_l[piv, j], xr_l[k, j]
                xi_h[k, j], xi_h[piv, j] = xi_h[piv, j], xi_h[k, j]
                xi_l[k, j], xi_l[piv, j] = xi_l[piv, j], xi_l[k, j]
        t1h, t1l = dd_mul(ar_h[k, k], ar_l[k, k], ar_h[k, k], ar_l[k, k])
        t2h, t2l = dd_mul(ai_h[k, k], ai_l[k, k], ai_h[k, k], ai_l[k, k])
        den_h, den_l = dd_add(t1h, t1l, t2h, t2l)
        logabs += 0.5 * (np.log(den_h) + (den_l / den_h))
        ir_h, ir_l = dd_div(ar_h[k, k], ar_l[k, k], den_h, den_l)
        ii_h, ii_l = dd_div(-ai_h[k, k], -ai_l[k, k], den_h, den_l)
        for j in range(k, n):
            ar_h[k, j], ar_l[k, j], ai_h[k, j], ai_l[k, j] = zdd_mul(
                ar_h[k, j], ar_l[k, j], ai_h[k, j], ai_l[k, j], ir_h, ir_l, ii_h, ii_l
            )
        for j in range(m):
            xr_h[k, j], xr_l[k, j], xi_h[k, j], xi_l[k, j] = zdd_mul(
                xr_h[k, j], xr_l[k, j], xi_h[k, j], xi_l[k, j], ir_h, ir_l, ii_h, ii_l
            )
        for i in range(n):
            if i == k:
                continue
            frh, frl, fih, fil = ar_h[i, k], ar_l[i, k], ai_h[i, k], ai_l[i, k]
            if frh == 0.0 and fih == 0.0 and frl == 0.0 and fil == 0.0:
                continue
            for j in range(k, n):
                prh, prl, pih, pil = zdd_mul(frh, frl, fih, fil, ar_h[k, j], ar_l[k, j], ai_h[k, j], ai_l[k, j])
                ar_h[i, j], ar_l[i, j], ai_h[i, j], ai_l[i, j] = zdd_add(
                    ar_h[i, j], ar_l[i, j], ai_h[i, j], ai_l[i, j], -prh, -prl, -pih, -pil
                )
            for j in range(m):
                prh, prl, pih, pil = zdd_mul(frh, frl, fih, fil, xr_h[k, j], xr_l[k, j], xi_h[k, j], xi_l[k, j])
                xr_h[i, j], xr_l[i, j], xi_h[i, j], xi_l[i, j] = zdd_add(
                    xr_h[i, j], xr_l[i, j], xi_h[i, j], xi_l[i, j], -prh, -prl, -pih, -pil
                )
    return xr_h, xr_l, xi_h, xi_l, logabs


@_njit
def _dd_qr_history(b_rh, b_rl, b_ih, b_il, f_rh, f_rl, f_ih, f_il):
    steps, dim, _ = b_rh.shape
    n_occ = f_rh.shape[1]
    q_rh = np.empty((steps + 1, dim, n_occ), dtype=np.float64)
    q_rl = np.empty((steps + 1, dim, n_occ), dtype=np.float64)
    q_ih = np.empty((steps + 1, dim, n_occ), dtype=np.float64)
    q_il = np.empty((steps + 1, dim, n_occ), dtype=np.float64)
    vols = np.zeros(steps + 1, dtype=np.float64)
    q_rh[0] = f_rh; q_rl[0] = f_rl; q_ih[0] = f_ih; q_il[0] = f_il
    crh, crl, cih, cil = f_rh.copy(), f_rl.copy(), f_ih.copy(), f_il.copy()
    acc = 0.0
    for s in range(steps):
        mrh, mrl, mih, mil = dd_matmul(b_rh[s], b_rl[s], b_ih[s], b_il[s], crh, crl, cih, cil)
        crh, crl, cih, cil, _, _, _, _, ld = dd_qr_step(mrh, mrl, mih, mil)
        acc += ld
        q_rh[s + 1] = crh; q_rl[s + 1] = crl; q_ih[s + 1] = cih; q_il[s + 1] = cil
        vols[s + 1] = acc
    return q_rh, q_rl, q_ih, q_il, vols


@_njit
def _dd_cut_greens_kernel(b_rh, b_rl, b_ih, b_il, f_rh, f_rl, f_ih, f_il):
    steps, dim, _ = b_rh.shape
    rev_rh = np.empty_like(b_rh); rev_rl = np.empty_like(b_rl)
    rev_ih = np.empty_like(b_ih); rev_il = np.empty_like(b_il)
    for s in range(steps):
        rev_rh[s] = b_rh[steps - 1 - s].T; rev_rl[s] = b_rl[steps - 1 - s].T
        rev_ih[s] = -b_ih[steps - 1 - s].T; rev_il[s] = -b_il[steps - 1 - s].T

    rrh, rrl, rih, ril, rvol = _dd_qr_history(b_rh, b_rl, b_ih, b_il, f_rh, f_rl, f_ih, f_il)
    lrh, lrl, lih, lil, lvol = _dd_qr_history(rev_rh, rev_rl, rev_ih, rev_il, f_rh, f_rl, f_ih, f_il)

    dens = np.empty((steps + 1, dim, dim), dtype=np.complex128)
    logs = np.empty(steps + 1, dtype=np.float64)
    for i in range(steps + 1):
        qlH_rh = lrh[steps - i].T.copy(); qlH_rl = lrl[steps - i].T.copy()
        qlH_ih = -lih[steps - i].T.copy(); qlH_il = -lil[steps - i].T.copy()
        ov_rh, ov_rl, ov_ih, ov_il = dd_matmul(
            qlH_rh, qlH_rl, qlH_ih, qlH_il, rrh[i], rrl[i], rih[i], ril[i]
        )
        x_rh, x_rl, x_ih, x_il, logabs = dd_solve_gauss_with_logabs(
            ov_rh, ov_rl, ov_ih, ov_il, qlH_rh, qlH_rl, qlH_ih, qlH_il
        )
        drh, drl, dih, dil = dd_matmul(
            rrh[i], rrl[i], rih[i], ril[i], x_rh, x_rl, x_ih, x_il
        )
        dens[i] = (drh + drl) + 1j * (dih + dil)
        logs[i] = rvol[i] + lvol[steps - i] + logabs
    return dens, logs, rrh, rrl, rih, ril, lrh, lrl, lih, lil


@_njit
def _dd_interval_holes_kernel(
    b_rh, b_rl, b_ih, b_il, rrh, rrl, rih, ril, lrh, lrl, lih, lil, pairs_arr
):
    """Evaluate H(t1, t2) for all pairs sharing sorted starts via incremental 106-bit interval QR."""
    steps, dim, _ = b_rh.shape
    n_occ = rrh.shape[2]
    n_pairs = pairs_arr.shape[0]
    out = np.empty((n_pairs, dim, dim), dtype=np.complex128)

    # Process unique starts
    done = np.zeros(n_pairs, dtype=np.bool_)
    for p_outer in range(n_pairs):
        if done[p_outer]:
            continue
        start = pairs_arr[p_outer, 0]
        # Gather all indices with this start and find max end
        max_end = start
        for p_i in range(p_outer, n_pairs):
            if pairs_arr[p_i, 0] == start:
                if pairs_arr[p_i, 1] > max_end:
                    max_end = pairs_arr[p_i, 1]

        max_span = max_end - start
        fac_rh = np.empty((max_span, n_occ, n_occ), dtype=np.float64)
        fac_rl = np.empty((max_span, n_occ, n_occ), dtype=np.float64)
        fac_ih = np.empty((max_span, n_occ, n_occ), dtype=np.float64)
        fac_il = np.empty((max_span, n_occ, n_occ), dtype=np.float64)
        q_at_rh = np.empty((max_span + 1, dim, n_occ), dtype=np.float64)
        q_at_rl = np.empty((max_span + 1, dim, n_occ), dtype=np.float64)
        q_at_ih = np.empty((max_span + 1, dim, n_occ), dtype=np.float64)
        q_at_il = np.empty((max_span + 1, dim, n_occ), dtype=np.float64)

        qrh, qrl = rrh[start].copy(), rrl[start].copy()
        qih, qil = rih[start].copy(), ril[start].copy()
        q_at_rh[0] = qrh; q_at_rl[0] = qrl; q_at_ih[0] = qih; q_at_il[0] = qil
        for k in range(max_span):
            mrh, mrl, mih, mil = dd_matmul(
                b_rh[start + k], b_rl[start + k], b_ih[start + k], b_il[start + k],
                qrh, qrl, qih, qil,
            )
            qrh, qrl, qih, qil, frh, frl, fih, fil, _ld = dd_qr_step(mrh, mrl, mih, mil)
            fac_rh[k] = frh; fac_rl[k] = frl; fac_ih[k] = fih; fac_il[k] = fil
            q_at_rh[k + 1] = qrh; q_at_rl[k + 1] = qrl; q_at_ih[k + 1] = qih; q_at_il[k + 1] = qil

        for p_i in range(p_outer, n_pairs):
            if pairs_arr[p_i, 0] != start:
                continue
            done[p_i] = True
            end = pairs_arr[p_i, 1]
            span = end - start
            qlH_rh = lrh[steps - end].T.copy(); qlH_rl = lrl[steps - end].T.copy()
            qlH_ih = -lih[steps - end].T.copy(); qlH_il = -lil[steps - end].T.copy()
            ov_rh, ov_rl, ov_ih, ov_il = dd_matmul(
                qlH_rh, qlH_rl, qlH_ih, qlH_il,
                q_at_rh[span], q_at_rl[span], q_at_ih[span], q_at_il[span],
            )
            x_rh, x_rl, x_ih, x_il, _la = dd_solve_gauss_with_logabs(
                ov_rh, ov_rl, ov_ih, ov_il, qlH_rh, qlH_rl, qlH_ih, qlH_il
            )
            for k in range(span - 1, -1, -1):
                x_rh, x_rl, x_ih, x_il, _la2 = dd_solve_gauss_with_logabs(
                    fac_rh[k], fac_rl[k], fac_ih[k], fac_il[k], x_rh, x_rl, x_ih, x_il
                )
            hrh, hrl, hih, hil = dd_matmul(
                rrh[start], rrl[start], rih[start], ril[start], x_rh, x_rl, x_ih, x_il
            )
            out[p_i] = (hrh + hrl) + 1j * (hih + hil)
    return out


@_njit
def _dd_inverse_adjoint_layers(b_rh, b_rl, b_ih, b_il):
    """Compute exact 106-bit (B_t^{-1})^dagger for every slice t."""
    steps, dim, _ = b_rh.shape
    eye_r = np.eye(dim, dtype=np.float64)
    z_eye = np.zeros((dim, dim), dtype=np.float64)
    d_rh = np.empty_like(b_rh); d_rl = np.empty_like(b_rl)
    d_ih = np.empty_like(b_ih); d_il = np.empty_like(b_il)
    for s in range(steps):
        bh_rh = b_rh[s].T.copy(); bh_rl = b_rl[s].T.copy()
        bh_ih = -b_ih[s].T.copy(); bh_il = -b_il[s].T.copy()
        d_rh[s], d_rl[s], d_ih[s], d_il[s], _ = dd_solve_gauss_with_logabs(
            bh_rh, bh_rl, bh_ih, bh_il, eye_r, z_eye, z_eye, z_eye
        )
    return d_rh, d_rl, d_ih, d_il


def _orthogonal_complement_dd(trial):
    """Exact 106-bit orthogonal complement Q_perp of orthonormal trial frame (dim, n_occ)."""
    t = np.asarray(trial, dtype=np.complex128)
    dim, n_occ = t.shape
    # Fast exact path for canonical trial frames (columns of identity)
    if np.all((t == 0) | (t == 1)) and np.all(np.sum(np.abs(t), axis=0) == 1) and np.all(np.sum(np.abs(t), axis=1) <= 1):
        occ_rows = set(int(np.argmax(np.abs(t[:, j]))) for j in range(n_occ))
        comp_rows = sorted(set(range(dim)) - occ_rows)
        perp = np.eye(dim, dtype=np.complex128)[:, comp_rows]
        z = np.zeros_like(perp.real)
        return np.ascontiguousarray(perp.real), z, np.ascontiguousarray(perp.imag), z.copy()
    # General orthonormal frame: build full [trial | I] and run 106-bit DGKS QR
    import mpmath as mp
    with mp.workdps(50):
        tm = mp.matrix([[complex(z) for z in row] for row in t])
        # Append standard basis vectors and Gram-Schmidt in 50 digits
        cols = [tm[:, j] for j in range(n_occ)]
        for r in range(dim):
            if len(cols) == dim:
                break
            e = mp.matrix(dim, 1)
            e[r, 0] = 1
            for _ in range(2):
                for c in cols:
                    dot = sum( mp.conj(c[k, 0]) * e[k, 0] for k in range(dim) )
                    e = e - dot * c
            nrm = mp.sqrt(sum(abs(e[k, 0]) ** 2 for k in range(dim)))
            if nrm > mp.mpf("1e-15"):
                cols.append(e / nrm)
        perp_cols = cols[n_occ:]
        prh = np.empty((dim, dim - n_occ), dtype=np.float64)
        prl = np.empty_like(prh)
        pih = np.empty_like(prh)
        pil = np.empty_like(prh)
        for j, c in enumerate(perp_cols):
            for i in range(dim):
                re_v = mp.re(c[i, 0]); im_v = mp.im(c[i, 0])
                rh = float(re_v); rl = float(re_v - mp.mpf(rh))
                ih = float(im_v); il = float(im_v - mp.mpf(ih))
                prh[i, j] = rh; prl[i, j] = rl; pih[i, j] = ih; pil[i, j] = il
        return prh, prl, pih, pil


def refine_cut_greens_dd_single(layers_single, trial_single):
    """Refine all cut densities and log-volumes for one chain in 106-bit Double-Double."""
    b = np.asarray(layers_single, dtype=np.complex128)
    t = np.asarray(trial_single, dtype=np.complex128)
    b_rh = np.ascontiguousarray(b.real); b_rl = np.zeros_like(b_rh)
    b_ih = np.ascontiguousarray(b.imag); b_il = np.zeros_like(b_ih)
    f_rh = np.ascontiguousarray(t.real); f_rl = np.zeros_like(f_rh)
    f_ih = np.ascontiguousarray(t.imag); f_il = np.zeros_like(f_ih)
    dens, logs, *_ = _dd_cut_greens_kernel(b_rh, b_rl, b_ih, b_il, f_rh, f_rl, f_ih, f_il)
    return dens, logs


def refine_unequal_greens_dd_single(layers_single, trial_single, pairs, *, layers_lo=None):
    """Refine all unequal-time Green pairs + cut densities for one chain in 106-bit DD.

    Uses exact 106-bit inverse-adjoint (B_t^{-1})^dagger on the exact orthogonal
    complement Q_T^perp so G(t2, t1) is exact for the supplied layers even when
    binary64 layers only satisfy B^dagger J B = J to 1e-15.
    """
    b = np.asarray(layers_single, dtype=np.complex128)
    t = np.asarray(trial_single, dtype=np.complex128)
    b_rh = np.ascontiguousarray(b.real)
    b_ih = np.ascontiguousarray(b.imag)
    if layers_lo is None:
        b_rl = np.zeros_like(b_rh)
        b_il = np.zeros_like(b_ih)
    else:
        blo = np.asarray(layers_lo, dtype=np.complex128)
        b_rl = np.ascontiguousarray(blo.real)
        b_il = np.ascontiguousarray(blo.imag)

    f_rh = np.ascontiguousarray(t.real); f_rl = np.zeros_like(f_rh)
    f_ih = np.ascontiguousarray(t.imag); f_il = np.zeros_like(f_ih)

    dens, logs, rrh, rrl, rih, ril, lrh, lrl, lih, lil = _dd_cut_greens_kernel(
        b_rh, b_rl, b_ih, b_il, f_rh, f_rl, f_ih, f_il
    )
    pairs_arr = np.asarray(pairs, dtype=np.int64)
    holes = _dd_interval_holes_kernel(
        b_rh, b_rl, b_ih, b_il, rrh, rrl, rih, ril, lrh, lrl, lih, lil, pairs_arr
    )

    d_rh, d_rl, d_ih, d_il = _dd_inverse_adjoint_layers(b_rh, b_rl, b_ih, b_il)
    p_rh, p_rl, p_ih, p_il = _orthogonal_complement_dd(t)
    _, _, drrh, drrl, drih, dril, dlrh, dlrl, dlih, dlil = _dd_cut_greens_kernel(
        d_rh, d_rl, d_ih, d_il, p_rh, p_rl, p_ih, p_il
    )
    dual_holes = _dd_interval_holes_kernel(
        d_rh, d_rl, d_ih, d_il, drrh, drrl, drih, dril, dlrh, dlrl, dlih, dlil, pairs_arr
    )
    particles = dual_holes.conj().swapaxes(-1, -2)
    return {
        "G_t2_t1": particles,
        "H_t1_t2": holes,
        "density": dens,
        "logs": logs,
        "spread": float(np.ptp(logs)),
    }
