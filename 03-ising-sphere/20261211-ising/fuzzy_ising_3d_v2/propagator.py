"""Symmetric LLL single-layer HS propagator and inverse-adjoint dual propagator."""

import numpy as np


_PADE6_C = (
    1.0,
    1.0 / 2.0,
    5.0 / 44.0,
    1.0 / 66.0,
    1.0 / 792.0,
    1.0 / 15840.0,
    1.0 / 665280.0,
)


def batched_expm(mats):
    """Higham [6/6] Pade scaling-and-squaring matrix exponential for (..., N, N)."""
    a = np.asarray(mats, dtype=np.complex128)
    if a.ndim < 2 or a.shape[-1] != a.shape[-2]:
        raise ValueError("batched_expm expects square matrices (..., N, N)")
    if not np.isfinite(a).all():
        raise FloatingPointError("nonfinite input to batched_expm")
    n = a.shape[-1]
    eye = np.broadcast_to(np.eye(n, dtype=np.complex128), a.shape)
    norm1 = float(np.max(np.sum(np.abs(a), axis=-2)))
    s = max(0, int(np.ceil(np.log2(max(norm1 / 0.25, 1.0)))))
    x = a * (0.5 ** s)

    x2 = x @ x
    x4 = x2 @ x2
    x6 = x4 @ x2

    u = x @ (_PADE6_C[1] * eye + _PADE6_C[3] * x2 + _PADE6_C[5] * x4)
    v = _PADE6_C[0] * eye + _PADE6_C[2] * x2 + _PADE6_C[4] * x4 + _PADE6_C[6] * x6
    res = np.linalg.solve(v - u, v + u)
    for _ in range(s):
        res = res @ res
    return res


class FuzzyIsingPropagator:
    """Single-layer 2N x 2N HS propagator B_t = e^{-dt K_h/2} V_int(x_t) e^{-dt K_h/2}.

    Field layout per slice (length 2*N^2 - 1):
      - indices 0 .. N^2 - 2       : n^0_{l,m} for l = 1..2s, m = -l..l
      - indices N^2 - 1 .. 2*N^2-2 : n^z_{l,m} for l = 0..2s, m = -l..l
    The canonical half-filled constant l=0, m=0 mode of n^0 is accounted for
    analytically by model.e_const_00 without introducing a fluctuating global phase.
    """

    def __init__(self, model, dt):
        if not np.isfinite(dt) or dt <= 0.0:
            raise ValueError("dt must be positive and finite")
        self.model = model
        self.n = model.n
        self.dt = float(dt)

        # Build scaled N x N orbital HS generator stacks G_0 and G_z
        # For +U_l (A^0)^2: e^{-dt U_l A^2} = E[e^{c0 x A}], 0.5 * c0^2 = -dt U_l
        # For -U_l (A^z)^2: e^{+dt U_l A^2} = E[e^{cz x A}], 0.5 * cz^2 = +dt U_l
        g0_list = []
        for idx, (ell, _m) in enumerate(model.labels):
            if ell == 0:
                continue
            u_l = model.u_ell[ell]
            c0 = np.sqrt(complex(-2.0 * self.dt * u_l))
            g0_list.append(c0 * model.a_orb[idx])

        gz_list = []
        for idx, (ell, _m) in enumerate(model.labels):
            u_l = model.u_ell[ell]
            cz = np.sqrt(complex(2.0 * self.dt * u_l))
            gz_list.append(cz * model.a_orb[idx])

        self.n_fields_0 = len(g0_list)  # N^2 - 1
        self.n_fields_z = len(gz_list)  # N^2
        self.n_fields = self.n_fields_0 + self.n_fields_z
        self.z00_field_index = self.n_fields_0  # first z channel is (l=0, m=0)

        self.g0_flat = (
            np.asarray(g0_list, dtype=np.complex128).reshape(self.n_fields_0, self.n * self.n)
            if self.n_fields_0 > 0
            else np.zeros((0, self.n * self.n), dtype=np.complex128)
        )
        self.gz_flat = np.asarray(gz_list, dtype=np.complex128).reshape(
            self.n_fields_z, self.n * self.n
        )
        self.g0_flat.setflags(write=False)
        self.gz_flat.setflags(write=False)

        self._ch = float(np.cosh(0.5 * self.dt * model.h))
        self._sh = float(np.sinh(0.5 * self.dt * model.h))

    def _orbital_exponents(self, fields):
        x = np.asarray(fields, dtype=np.float64)
        if x.ndim != 2 or x.shape[1] != self.n_fields or not np.isfinite(x).all():
            raise ValueError("fields must be finite with shape (chains, n_fields)")
        chains = x.shape[0]
        x0 = x[:, : self.n_fields_0]
        xz = x[:, self.n_fields_0 :]
        m0 = (x0 @ self.g0_flat).reshape(chains, self.n, self.n)
        mz = (xz @ self.gz_flat).reshape(chains, self.n, self.n)
        return m0, mz

    @staticmethod
    def _sandwich_transverse(e_up, e_dn, ch, sh):
        """Form [[ch, -sh], [-sh, ch]] @ diag(e_up, e_dn) @ [[ch, -sh], [-sh, ch]]."""
        chains, n, _ = e_up.shape
        out = np.empty((chains, 2 * n, 2 * n), dtype=np.complex128)
        c2 = ch * ch
        s2 = sh * sh
        cs = ch * sh
        off = -cs * (e_up + e_dn)
        out[:, :n, :n] = c2 * e_up + s2 * e_dn
        out[:, :n, n:] = off
        out[:, n:, :n] = off
        out[:, n:, n:] = s2 * e_up + c2 * e_dn
        return out

    def layer(self, fields):
        """Return batched single-layer propagator B_t of shape (chains, 2N, 2N)."""
        m0, mz = self._orbital_exponents(fields)
        e_up = batched_expm(m0 + mz)
        e_dn = batched_expm(m0 - mz)
        return self._sandwich_transverse(e_up, e_dn, self._ch, self._sh)

    def dual_layer(self, fields):
        """Return inverse-adjoint layer (B_t^{-1})^dagger of shape (chains, 2N, 2N)."""
        m0, mz = self._orbital_exponents(fields)
        m_up = m0 + mz
        m_dn = m0 - mz
        e_up_dual = batched_expm(-m_up.conj().swapaxes(-1, -2))
        e_dn_dual = batched_expm(-m_dn.conj().swapaxes(-1, -2))
        # (e^{-dt K_h/2})^{-1 dagger} = e^{+dt K_h/2}, i.e. sh -> -sh
        return self._sandwich_transverse(e_up_dual, e_dn_dual, self._ch, -self._sh)

    def path_layers(self, path_fields, *, include_dual=False):
        """Build all slice matrices (slices, chains, 2N, 2N) from (chains, slices, n_fields)."""
        pf = np.asarray(path_fields, dtype=np.float64)
        if pf.ndim != 3 or pf.shape[2] != self.n_fields:
            raise ValueError("path_fields must have shape (chains, slices, n_fields)")
        chains, slices, _ = pf.shape
        flat = pf.swapaxes(0, 1).reshape(slices * chains, self.n_fields)
        layers = self.layer(flat).reshape(slices, chains, 2 * self.n, 2 * self.n)
        if not include_dual:
            return layers
        duals = self.dual_layer(flat).reshape(slices, chains, 2 * self.n, 2 * self.n)
        return layers, duals

    def flip_z_fields(self, path_fields):
        """Exact Z_2 cluster transformation x^z -> -x^z, preserving det(O_layer)^2."""
        out = np.asarray(path_fields, dtype=np.float64).copy()
        out[..., self.n_fields_0 :] *= -1.0
        return out
