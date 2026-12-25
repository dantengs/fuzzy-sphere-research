"""Apply orbital-band generators without materializing the dense vertex table."""

import numpy as np

from .model import orbital_bands


class BandedChannels:
    """Assemble sum_a x_a G_a and its bilinear trace pairing in O(N³) per chain.

    A layer's real fields are ordered by transfer, within-band factor row,
    cosine/sine (nonzero transfer only), then active Pauli channel.
    """

    def __init__(self, n, g, dt):
        if not np.isfinite(g) or not 0 <= g <= 4 or not np.isfinite(dt) or dt <= 0:
            raise ValueError("require 0 <= g <= 4 and finite dt > 0")
        self.bands = orbital_bands(n)
        self.n = n
        couplings = np.array([1 - g/4, -g/4, -g/4, g/4])
        pauli = np.array([np.eye(2), [[0, 1], [1, 0]],
                          [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
        active = couplings != 0
        self.pauli_generators = np.sqrt(-2*dt*couplings[active] + 0j)[:, None, None] * pauli[active]
        self.n_channels = len(self.pauli_generators)
        self.n_fields = n*n*self.n_channels

    def assemble(self, fields):
        """Return the single-particle matrices A for a batch of layer fields."""
        fields = np.asarray(fields)
        if fields.ndim != 2 or fields.shape[1] != self.n_fields:
            raise ValueError("fields must have shape (batch, n_fields)")
        batch, n = len(fields), self.n
        fields = fields.reshape(batch, n*n, self.n_channels)
        blocks = np.empty((batch, n, n, 2, 2), dtype=complex)
        offset = 0
        for d, factor in enumerate(self.bands):
            width = len(factor)
            j = np.arange(width)
            if d == 0:
                diag = np.einsum("rj,brk->bjk", factor, fields[:, :width])
                blocks[:, j, j] = np.einsum("bjk,kyx->bjyx", diag, self.pauli_generators)
                offset += width
            else:
                span = fields[:, offset:offset + 2*width].reshape(batch, width, 2, self.n_channels)
                components = np.einsum("rj,brtk->bjtk", factor, span) / np.sqrt(2)
                cosine, sine = components[:, :, 0], components[:, :, 1]
                for row, col, sign in ((j+d, j, 1j), (j, j+d, -1j)):
                    blocks[:, row, col] = np.einsum(
                        "bjk,kyx->bjyx", cosine + sign*sine, self.pauli_generators)
                offset += 2*width
        return blocks.transpose(0, 1, 3, 2, 4).reshape(batch, 2*n, 2*n)

    def traces(self, kernels):
        """Return tr(K G_a) for every field. The trace pairing has no conjugation."""
        kernels = np.asarray(kernels)
        n = self.n
        if kernels.ndim != 3 or kernels.shape[1:] != (2*n, 2*n):
            raise ValueError("kernels must have shape (batch, 2*n, 2*n)")
        batch = len(kernels)
        blocks = kernels.reshape(batch, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
        result = np.empty((batch, n*n, self.n_channels), dtype=complex)
        offset = 0
        for d, factor in enumerate(self.bands):
            width = len(factor)
            j = np.arange(width)
            forward = np.einsum("bjxy,kyx->bjk", blocks[:, j, j+d], self.pauli_generators)
            if d == 0:
                result[:, :width] = np.einsum("rj,bjk->brk", factor, forward)
                offset += width
            else:
                backward = np.einsum("bjxy,kyx->bjk", blocks[:, j+d, j], self.pauli_generators)
                span = result[:, offset:offset + 2*width].reshape(batch, width, 2, self.n_channels)
                span[:, :, 0] = np.einsum("rj,bjk->brk", factor, forward + backward) / np.sqrt(2)
                span[:, :, 1] = np.einsum("rj,bjk->brk", factor, forward - backward) * (1j/np.sqrt(2))
                offset += 2*width
        return result.reshape(batch, self.n_fields)
