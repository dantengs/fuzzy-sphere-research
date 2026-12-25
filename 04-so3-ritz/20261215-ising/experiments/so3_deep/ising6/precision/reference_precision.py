"""Independent 50-digit replay of every Ritz root and paired jackknife.

Inputs are sealed binary64 block matrices, masks and the candidate statistics.
No solver, reference spectrum, stored eigenvectors or filesystem access.
"""
from mpmath import mp
import numpy as np


DPS = 50
BLOCKS = 64
TOL = 2e-7


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def compare(report, key, given, rebuilt):
    # Round only the final independently recomputed quantities to binary64.
    actual = np.asarray(given, dtype=np.float64)
    expected = np.asarray(rebuilt, dtype=np.float64)
    name = "precision_" + key
    require(actual.shape == expected.shape and np.isfinite(actual).all()
            and np.isfinite(expected).all(), name)
    difference = np.abs(actual - expected)
    ratio = float(np.max(difference / (TOL * (1. + np.abs(expected)))))
    report["max_abs"][name] = float(difference.max())
    report["max_over_tolerance"][name] = ratio
    require(ratio <= 1., name)


def lift(mc, widths):
    """Keep the exact binary64 mantissas, with no decimal string conversion."""
    sectors = []
    for j in range(7):
        n = widths[1][j]
        mask = np.asarray(mc[f"mask{j}"])
        require(mask.dtype.kind in "iu" and mask.shape == (widths[0][j],)
                and np.array_equal(mask, np.unique(mask))
                and np.all((mask >= 0) & (mask < n)), "precision mask")
        layouts = [[[r*n+c for c in keep] for r in keep]
                   for keep in (mask.tolist(), range(n))]
        pair = []
        for op in "GK":
            a = np.asarray(mc[f"{op}{j}"])
            require(a.shape == (2*BLOCKS, n, n) and a.dtype == np.float64
                    and np.isfinite(a).all() and np.array_equal(a, a.swapaxes(1, 2)),
                    "precision block")
            pair.append([tuple(mp.mpf(float(x)) for x in row)
                         for row in a.reshape(2*BLOCKS, -1)])
        sectors.append((layouts, pair))
    return sectors


def totals(sectors, ids):
    # Every matrix entry is summed independently, without NumPy reduction.
    return [(layouts, [(rows, [mp.fsum(col) for col in zip(*(rows[i] for i in ids))])
                       for rows in pair]) for layouts, pair in sectors]


def forward(lower, rhs):
    """Solve L Y = rhs by forward substitution for each column."""
    answer = []
    for i, row in enumerate(lower):
        answer.append([(b - mp.fdot(row[:i], [x[j] for x in answer])) / row[i]
                       for j, b in enumerate(rhs[i])])
    return answer


def roots(g, k):
    n = len(g)
    diag = [mp.sqrt(g[i][i]) for i in range(n)]
    scale = [[x*y for y in diag] for x in diag]
    g, k = ([[a[i][j] / scale[i][j] for j in range(n)] for i in range(n)]
            for a in (g, k))
    gram = mp.matrix(g)
    metric = mp.eigsy(gram, eigvals_only=True)
    require(metric[0] > mp.mpf("1e-10")*metric[n-1], "precision metric")
    lower = mp.cholesky(gram).tolist()
    first = forward(lower, k)
    # L^-1 (L^-1 K)^T is symmetric for Hermitian real K.
    second = mp.matrix(forward(lower, list(zip(*first))))
    return list(mp.eigsy((second + second.T) / 2, eigvals_only=True))


def solve(groups, size, omit=None):
    levels = [[], []]
    count = size - int(omit is not None)
    for layouts, pair in groups:
        means = []
        for blocks, total in pair:
            if omit is None:
                means.append([x/count for x in total])
            else:
                means.append([(x-y)/count for x,y in zip(total, blocks[omit])])
        for depth, layout in enumerate(layouts):
            g, k = ([[a[idx] for idx in row] for row in layout] for a in means)
            levels[depth].append(roots(g, k))
    vector = []
    for tier in levels:
        spacing = tier[3][0] - tier[1][0]
        require(spacing != 0, "precision spacing")
        energy = [e for sector in tier for e in sector]
        gaps = [e - energy[0] for e in energy]
        vector.extend([spacing, *energy, *gaps, *(g / spacing for g in gaps)])
    return vector


def jackknife(center, deleted):
    """Compute the full cross-sector and cross-depth covariance in mp arithmetic."""
    m = len(deleted)
    bias, centered = [], []
    for full, column in zip(center, zip(*deleted)):
        mean = mp.fsum(column) / m
        bias.append((m-1)*(mean - full))
        centered.append([v - mean for v in column])
    factor = mp.mpf(m-1) / m
    cov = [[None]*len(center) for _ in center]
    se = []
    for i, a in enumerate(centered):
        for j in range(i+1):
            cov[i][j] = cov[j][i] = factor * mp.fdot(a, centered[j])
        se.append(mp.sqrt(cov[i][i]))
    return bias, se, cov


def verify_precision(report, mc):
    """Audit one pooled and two replica estimates, including every deletion."""
    with mp.workdps(DPS):
        sectors = lift(mc, report["widths"])
        ids = range(2*BLOCKS)
        values, biases, errors, covariances = [], [], [], []
        solves = 0
        for j, group in enumerate((ids, ids[:BLOCKS], ids[BLOCKS:])):
            groups = totals(sectors, group)
            full = solve(groups, len(group))
            deleted = [solve(groups, len(group), i) for i in group]
            solves += 1 + len(deleted)
            compare(report, f"all_deleted{j}", mc[f"all_deleted{j}"], deleted)
            bias, se, cov = jackknife(full, deleted)
            values.append(full)
            biases.append(bias)
            errors.append(se)
            covariances.append(cov)
        for field, data in (("all_value", values), ("all_bias", biases),
                            ("all_se", errors), ("all_cov", covariances)):
            compare(report, field, mc[field], data)
        report["precision_solves"] = solves
        report["precision_dps"] = mp.dps
