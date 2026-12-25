"""Two orbital benchmark. Rows are orbital-major, then up/down."""
import numpy as np

GRID = ((4, 0.005), (8, 0.0025), (8, 0.005), (16, 0.0025))
CHAINS, BLOCKS, BATCH = 8, 64, 512
VERSION = 'ising-af-gk-v3-r1'
SEED = 2026122505
WIDTHS = (2, 1, 1)
DIM = sum(WIDTHS)
ENTRIES = 2*DIM**2
LABELS = ("L0+", "L0-", "L1-")
H = 3.16


def interaction():
    # trial.action specialized to two orbitals
    u = np.zeros((2, 2, 2, 2))
    for t in range(3):
        pairs = [(i, t-i) for i in range(2) if 0 <= t-i < 2]
        for a, b in pairs:
            for i, j in pairs:
                u[a, b, i, j] = (9.5 + 2*(a-b)*(i-j))/len(pairs)
    return u


def channels():
    pauli = np.array([[[1, 0], [0, 1]], [[0, 1], [1, 0]],
                      [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    return pauli * np.sqrt([7.625, 1.875, 1.875, 1.875])[:, None, None]


def boundaries():
    x = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    dets = np.zeros((4, 4, 2), complex)
    dets[:, :2, 0] = x[[0, 1, 0, 1]]
    dets[:, 2:, 1] = x[[0, 1, 1, 0]]
    q = np.eye(4)
    q[2:, 2:] = x
    return dets, q
