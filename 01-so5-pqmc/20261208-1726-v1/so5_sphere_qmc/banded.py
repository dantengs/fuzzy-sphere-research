"""Apply orbital-band generators without materializing the dense vertex table."""

import numpy as np

from .model import orbital_bands


class BandedChannels:
    """Assemble sum_a x_a G_a and its bilinear trace pairing in O(N^3) per chain.

    A layer's real fields are ordered by transfer, within-band factor row,
    cosine/sine (nonzero transfer only), then active Pauli channel.
    Vectorized across all N transfer bands via a single batched BLAS matmul.
    """

    def __init__(self, n, g, dt):
        if not np.isfinite(g) or not 0 <= g <= 4 or not np.isfinite(dt) or dt <= 0:
            raise ValueError("require 0 <= g <= 4 and finite dt > 0")
        self.bands = orbital_bands(n)
        self.n = n
        couplings = np.array([1 - g / 4, -g / 4, -g / 4, g / 4])
        pauli = np.array([
            np.eye(2),
            [[0, 1], [1, 0]],
            [[0, -1j], [1j, 0]],
            [[1, 0], [0, -1]],
        ])
        active = couplings != 0
        self.pauli_generators = (
            np.sqrt(-2 * dt * couplings[active] + 0j)[:, None, None] * pauli[active]
        )
        self.n_channels = len(self.pauli_generators)
        self.n_fields = n * n * self.n_channels

        # Precompute loop-free padded band contraction tables of size O(n^3).
        f_pad = np.zeros((n, n, n), dtype=float)
        x_idx = np.zeros((n, n, 2), dtype=np.intp)
        x_scale = np.zeros((n, n, 2), dtype=float)
        d_out = []
        r_out = []
        t_out = []
        flat_out = []
        inv_sqrt2 = 1.0 / np.sqrt(2.0)
        offset = 0
        for d, factor in enumerate(self.bands):
            width = len(factor)
            f_pad[d, :width, :width] = factor
            if d == 0:
                rng_w = np.arange(width, dtype=np.intp)
                x_idx[0, :width, 0] = offset + rng_w
                x_scale[0, :width, 0] = 1.0
                d_out.append(np.zeros(width, dtype=np.intp))
                r_out.append(rng_w)
                t_out.append(np.zeros(width, dtype=np.intp))
                flat_out.append(offset + rng_w)
                offset += width
            else:
                span = np.arange(offset, offset + 2 * width, dtype=np.intp).reshape(width, 2)
                x_idx[d, :width, :] = span
                x_scale[d, :width, :] = inv_sqrt2
                rr = np.repeat(np.arange(width, dtype=np.intp), 2)
                tt = np.tile(np.array([0, 1], dtype=np.intp), width)
                d_out.append(np.full(2 * width, d, dtype=np.intp))
                r_out.append(rr)
                t_out.append(tt)
                flat_out.append(span.ravel())
                offset += 2 * width

        self._f_pad = np.ascontiguousarray(f_pad)
        self._f_pad_T = np.ascontiguousarray(f_pad.transpose(0, 2, 1))
        self._x_idx = x_idx
        self._x_scale = x_scale
        self._d_out = np.concatenate(d_out)
        self._r_out = np.concatenate(r_out)
        self._t_out = np.concatenate(t_out)
        self._flat_out = np.concatenate(flat_out)
        self._j0 = np.arange(n, dtype=np.intp)

        d_grid, j_grid = np.meshgrid(
            np.arange(n, dtype=np.intp), np.arange(n, dtype=np.intp), indexing="ij"
        )
        pos_mask = (d_grid > 0) & (j_grid + d_grid < n)
        self._dv = d_grid[pos_mask]
        self._jv = j_grid[pos_mask]
        self._pg_flat = np.ascontiguousarray(self.pauli_generators.reshape(self.n_channels, 4))
        # For traces: einsum("...xy,kyx->...k") == flat(xy) @ pg.swapaxes(1,2).reshape(C, 4).T
        self._pg_trace_T = np.ascontiguousarray(
            self.pauli_generators.swapaxes(1, 2).reshape(self.n_channels, 4).T
        )
        self._inv_sqrt2 = inv_sqrt2

    def assemble_layer(self, fields):
        """The legacy joint exponential, with unchanged field ordering."""
        from .mala import _batched_expm
        return _batched_expm(self.assemble(fields))

    @property
    def generator_norm_bound(self):
        # Each orbital vertex has Frobenius norm equal to its band row's
        # Euclidean norm (the two off-diagonals each carry 1/sqrt(2)).
        orbital = max(np.linalg.norm(band, axis=1).max() for band in self.bands)
        pauli = np.linalg.norm(self.pauli_generators, ord=2, axis=(-2, -1)).max()
        return orbital * pauli

    def assemble(self, fields):
        """Return the single-particle matrices A for a batch of layer fields."""
        fields = np.asarray(fields)
        if fields.ndim != 2 or fields.shape[1] != self.n_fields:
            raise ValueError("fields must have shape (batch, n_fields)")
        batch = len(fields)
        n = self.n
        c = self.n_channels
        f_ch = fields.reshape(batch, n * n, c)
        # Gather -> (batch, d, r, 2, c), transpose to (d, r, batch, 2, c)
        gathered = f_ch[:, self._x_idx, :] * self._x_scale[None, :, :, :, None]
        rhs = gathered.transpose(1, 2, 0, 3, 4).reshape(n, n, batch * 2 * c)
        proj = (self._f_pad_T @ rhs).reshape(n, n, batch, 2, c)

        blocks = np.empty((batch, n, n, 2, 2), dtype=complex)
        # Diagonal transfer d = 0
        diag_c = proj[0, :, :, 0, :]  # (n, batch, c)
        blocks[:, self._j0, self._j0] = (
            (diag_c.reshape(n * batch, c) @ self._pg_flat)
            .reshape(n, batch, 2, 2)
            .transpose(1, 0, 2, 3)
        )
        # Off-diagonal transfers d > 0
        if len(self._dv) > 0:
            dv, jv = self._dv, self._jv
            cos_p = proj[dv, jv, :, 0, :]  # (m, batch, c)
            sin_p = proj[dv, jv, :, 1, :]  # (m, batch, c)
            m = len(dv)
            lower = ((cos_p + 1j * sin_p).reshape(m * batch, c) @ self._pg_flat).reshape(
                m, batch, 2, 2
            ).transpose(1, 0, 2, 3)
            upper = ((cos_p - 1j * sin_p).reshape(m * batch, c) @ self._pg_flat).reshape(
                m, batch, 2, 2
            ).transpose(1, 0, 2, 3)
            blocks[:, jv + dv, jv] = lower
            blocks[:, jv, jv + dv] = upper
        return blocks.transpose(0, 1, 3, 2, 4).reshape(batch, 2 * n, 2 * n)

    def traces(self, kernels):
        """Return tr(K G_a) for every field. The trace pairing has no conjugation."""
        kernels = np.asarray(kernels)
        n = self.n
        if kernels.ndim != 3 or kernels.shape[1:] != (2 * n, 2 * n):
            raise ValueError("kernels must have shape (batch, 2*n, 2*n)")
        batch = len(kernels)
        c = self.n_channels
        blocks = kernels.reshape(batch, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
        paired = (blocks.reshape(batch * n * n, 4) @ self._pg_trace_T).reshape(batch, n, n, c)

        stacked = np.zeros((n, n, 2, batch, c), dtype=complex)
        stacked[0, :, 0] = paired[:, self._j0, self._j0, :].transpose(1, 0, 2)
        if len(self._dv) > 0:
            dv, jv = self._dv, self._jv
            fwd = paired[:, jv, jv + dv, :].transpose(1, 0, 2)  # (m, batch, c)
            bwd = paired[:, jv + dv, jv, :].transpose(1, 0, 2)  # (m, batch, c)
            stacked[dv, jv, 0] = (fwd + bwd) * self._inv_sqrt2
            stacked[dv, jv, 1] = (fwd - bwd) * (1j * self._inv_sqrt2)

        out_pad = (self._f_pad @ stacked.reshape(n, n, 2 * batch * c)).reshape(n, n, 2, batch, c)
        result = np.empty((batch, n * n, c), dtype=complex)
        result[:, self._flat_out, :] = out_pad[self._d_out, self._r_out, self._t_out].transpose(
            1, 0, 2
        )
        return result.reshape(batch, self.n_fields)


class Strang4Channels:
    """Independent-field symmetric Pauli splitting in stage-major field order.

    Each retained stage has N**2 independent standard normal coordinates.
    The two occurrences of channels 0, 1 and 2 NEVER share coordinates.
    ``assemble_layer`` uses only N x N Hermitian eigensystems. The production
    MALA proposal uses the Gaussian-prior drift -x and its full asymmetric MH
    correction (not an approximation to the target distribution). Exact
    determinant derivatives are also available through ``traces(K, fields)``.
    """

    propagator = "strang4"
    proposal_drift = "gaussian_prior"

    def __init__(self, n, g, dt):
        if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 1:
            raise ValueError("n must be a positive integer")
        base = BandedChannels(n, g, dt)  # validates g and dt
        self.n, self.g, self.dt, self.bands = int(n), float(g), float(dt), base.bands
        couplings = np.array([1 - g / 4, -g / 4, -g / 4, g / 4])
        self.stage_channels = tuple(c for c in (0, 1, 2, 3, 2, 1, 0) if couplings[c] != 0)
        self.stage_dt = tuple(dt if c == 3 else dt / 2 for c in self.stage_channels)
        self.n_fields = len(self.stage_channels) * n * n
        self.n_channels = len(self.stage_channels)
        pauli = np.array([np.eye(2), [[0, 1], [1, 0]],
                          [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
        self.stage_scales = tuple(np.sqrt(-2 * h * couplings[c] + 0j)
                                  for c, h in zip(self.stage_channels, self.stage_dt))
        self._stages = []
        for c, h, scale in zip(self.stage_channels, self.stage_dt, self.stage_scales):
            stage = BandedChannels(n, 0.0, h)
            stage.pauli_generators = (scale * pauli[c])[None]
            stage._pg_flat = np.ascontiguousarray(stage.pauli_generators.reshape(1, 4))
            stage._pg_trace_T = np.ascontiguousarray(
                stage.pauli_generators.swapaxes(1, 2).reshape(1, 4).T)
            self._stages.append(stage)

    @property
    def generator_norm_bound(self):
        """Same rigorous per-coordinate generator bound as BandedChannels."""
        return max(stage.generator_norm_bound for stage in self._stages)

    def _fields(self, fields):
        fields = np.asarray(fields, dtype=float)
        if fields.ndim != 2 or fields.shape[1] != self.n_fields or not np.isfinite(fields).all():
            raise ValueError("fields must be finite with shape (batch, n_fields)")
        return fields.reshape(len(fields), len(self.stage_channels), self.n ** 2)

    def _orbital(self, fields):
        batch, n = len(fields), self.n
        matrix = np.zeros((batch, n, n), dtype=complex)
        offset = 0
        for d, band in enumerate(self.bands):
            width = n - d
            j = np.arange(width)
            if d == 0:
                matrix[:, j, j] = fields[:, :width] @ band
                offset += width
            else:
                pair = fields[:, offset:offset + 2 * width].reshape(batch, width, 2)
                lower = ((pair[:, :, 0] + 1j * pair[:, :, 1]) @ band) / np.sqrt(2.0)
                matrix[:, j + d, j] = lower
                matrix[:, j, j + d] = lower.conj()
                offset += 2 * width
        return matrix

    def factors(self, fields):
        """Return seven (or fewer at g=0,4) factors in written product order."""
        flds = self._fields(fields)
        factors = []
        for k, (c, scale) in enumerate(zip(self.stage_channels, self.stage_scales)):
            vals, vecs = np.linalg.eigh(self._orbital(flds[:, k]))
            adj = vecs.conj().swapaxes(-1, -2)
            plus = (vecs * np.exp(scale * vals)[:, None, :]) @ adj
            factor = np.zeros((len(flds), 2 * self.n, 2 * self.n), dtype=complex)
            if c == 0:
                factor[:, ::2, ::2] = factor[:, 1::2, 1::2] = plus
            elif c == 3:
                factor[:, ::2, ::2] = plus
                factor[:, 1::2, 1::2] = plus.conj().swapaxes(-1, -2)
            else:
                minus = (vecs * np.exp(-scale * vals)[:, None, :]) @ adj
                even, odd = (plus + minus) / 2, (plus - minus) / 2
                factor[:, ::2, ::2] = factor[:, 1::2, 1::2] = even
                factor[:, ::2, 1::2] = odd if c == 1 else -1j * odd
                factor[:, 1::2, ::2] = odd if c == 1 else 1j * odd
            factors.append(factor)
        return factors

    def assemble_layer(self, fields):
        factors = self.factors(fields)
        layer = factors[0]
        for factor in factors[1:]:
            layer = layer @ factor
        return layer

    def traces(self, kernels, fields):
        """Exact bilinear tr(K dB/dx_a), including every product-chain derivative.

        Used for diagnostics; no single joint generator exists in this mode.
        The adjoint Frechet map under tr(K dA) is L_exp(A,K), without conjugation.
        """
        from scipy.linalg import expm_frechet
        flds = self._fields(fields)
        kernels = np.asarray(kernels, dtype=complex)
        if kernels.shape != (len(flds), 2 * self.n, 2 * self.n):
            raise ValueError("kernels must have shape (batch, 2*n, 2*n)")
        factors = self.factors(fields)
        eye = np.broadcast_to(np.eye(2 * self.n), kernels.shape)
        prefixes = [eye]
        for factor in factors:
            prefixes.append(prefixes[-1] @ factor)
        suffix = eye
        traces = [None] * len(factors)
        for k in range(len(factors) - 1, -1, -1):
            seed = suffix @ kernels @ prefixes[k]
            args = self._stages[k].assemble(flds[:, k])
            frechet = np.stack([expm_frechet(a, s, compute_expm=False) for a, s in zip(args, seed)])
            traces[k] = self._stages[k].traces(frechet)
            suffix = factors[k] @ suffix
        return np.concatenate(traces, axis=1)


def make_channels(n, g, dt, propagator="joint"):
    if propagator == "joint":
        return BandedChannels(n, g, dt)
    if propagator == "strang4":
        return Strang4Channels(n, g, dt)
    raise ValueError("propagator must be joint or strang4")
