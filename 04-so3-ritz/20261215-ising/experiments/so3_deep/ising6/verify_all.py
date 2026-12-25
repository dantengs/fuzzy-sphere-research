"""Independent all-level replay after sealing. No solver or reference imports."""
import numpy as np


SECTORS = range(7)
STAT_TOL = 2e-7
RITZ_TOL = 2e-8
BLOCKS = 64


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def compare(report, label, given, expected):
    given, expected = np.asarray(given), np.asarray(expected)
    require(given.shape == expected.shape and np.isfinite(given).all()
            and np.isfinite(expected).all(), label)
    diff = abs(given - expected)
    ratio = float(np.max(diff / (STAT_TOL * (1 + abs(expected)))))
    report["max_abs"][label] = float(diff.max())
    report["max_over_tolerance"][label] = ratio
    require(ratio <= 1, label)


def interlace(report, label, larger, smaller):
    # The ith restricted Ritz root lies between the ith and (i+codimension)th.
    n = len(smaller)
    require(0 < n <= len(larger), label)
    low = max(0., float(np.max(larger[:n] - smaller)))
    high = max(0., float(np.max(smaller - larger[-n:])))
    report["all_interlacing"][label] = dict(lower_violation=low, upper_violation=high)
    require(max(low, high) <= RITZ_TOL, label)


def ritz(g, k, keep):
    ix = np.ix_(keep, keep)
    diag = np.diag(g)[keep]
    require(np.all(diag > 0), "all-level null trial column")
    scale = np.sqrt(np.outer(diag, diag))
    # Symmetric inverse square root, independent of the solver's Cholesky basis.
    vals, vecs = np.linalg.eigh(g[ix] / scale)
    require(vals[0] > 1e-10 * vals[-1], "all-level metric")
    root = (vecs / np.sqrt(vals)) @ vecs.T
    h = root @ (k[ix] / scale) @ root
    return np.linalg.eigvalsh((h + h.T) / 2)


def pack(levels):
    h = levels[3][0] - levels[1][0]
    require(h != 0, "all-level zero spacing")
    energy = np.concatenate(levels)
    gaps = energy - levels[0][0]
    result = np.r_[h, energy, gaps, gaps / h]
    require(np.isfinite(result).all(), "nonfinite all-level spectrum")
    return result


def old_slots(report, label, vector, widths, old):
    # The legacy coordinates are the six energies, second 2+ root and h.
    old = np.asarray(old)
    vector = np.asarray(vector)
    require(old.shape[:-1] == vector.shape[:-1] and old.shape[-1] % 2 == 0, label)
    old = old.reshape(*old.shape[:-1], 2, -1)
    offset = 0
    for d, counts in enumerate(widths):
        starts = np.cumsum([1, *counts[:-1]])
        a, b, t, u, v = starts[:5]
        idx = np.array([a, b, a+1, t, u, v, t+1, 0])
        compare(report, label + str(d), vector[..., offset+idx],
                old[..., d, :][..., [0, 1, 2, 3, 4, 5, 17, 11]])
        offset += 1 + 3*sum(counts)
    require(vector.shape[-1] == offset, label)


def verify_all(report, mc, ed, trial):
    """Called after independent symmetry, draw, matrix and legacy checks."""
    masks = [[trial[f"mask{i}"] for i in SECTORS],
             [np.arange(len(trial[f"G{i}"])) for i in SECTORS]]
    widths = [[len(x) for x in row] for row in masks]
    require(widths == report["widths"], "all-level widths")
    for a, b in zip(*masks):
        require(np.array_equal(a, np.unique(a)) and np.isin(a, b).all(),
                "all-level nesting")
    for w in widths:
        require(min(w) > 0 and min(w[0], w[2]) >= 2, "missing legacy slot")

    def spectra(pairs):
        return [[ritz(g, k, row[i]) for i, (g, k) in enumerate(pairs)]
                for row in masks]

    def flatten(both):
        return np.concatenate([pack(levels) for levels in both])

    exact = [ed[f"E{i}"] for i in SECTORS]
    reference = [[exact[i][:w[i]] for i in SECTORS] for w in widths]
    trial_levels = spectra([(trial[f"G{i}"], trial[f"K{i}"]) for i in SECTORS])
    report["all_interlacing"] = {}
    for i in SECTORS:
        for d in (0, 1):
            key = f"roots{d}_{i}"
            recorded = trial[key]
            require(np.all(np.diff(recorded) >= 0), "unsorted " + key)
            compare(report, "all_" + key, recorded, trial_levels[d][i])
            interlace(report, "ED_" + key, exact[i], trial_levels[d][i])
            interlace(report, "stored_ED_" + key, exact[i], recorded)
        interlace(report, f"B_A_{i}", trial_levels[1][i], trial_levels[0][i])
        interlace(report, f"stored_B_A_{i}", trial[f"roots1_{i}"], trial[f"roots0_{i}"])
    s, ref = flatten(trial_levels), flatten(reference)
    old_slots(report, "all_trial_legacy", s, widths, np.ravel(report["trial"]))
    old_slots(report, "all_ed_legacy", ref, widths, np.tile(report["ref"], 2))
    report["all_trial"], report["all_ref"] = s.tolist(), ref.tolist()
    report["all_missing"] = [[len(e)-count for e, count in zip(exact, row)]
                             for row in widths]

    blocks = [(mc[f"G{i}"], mc[f"K{i}"]) for i in SECTORS]

    def estimate(indices):
        # Directly average the selected blocks. No subtraction from a pooled sum.
        pairs = [(g[indices].mean(axis=0), k[indices].mean(axis=0)) for g, k in blocks]
        return flatten(spectra(pairs))

    groups = np.arange(2*BLOCKS)
    means, errors, biases, covariances = [], [], [], []
    for j, ids in enumerate((groups, groups[:BLOCKS], groups[BLOCKS:])):
        m = len(ids)
        center = estimate(ids)
        deleted = np.stack([estimate(ids[ids != i]) for i in ids])
        compare(report, f"all_deleted{j}", mc[f"all_deleted{j}"], deleted)
        old_slots(report, f"all_delete_legacy{j}_", mc[f"all_deleted{j}"], widths,
                  mc[f"deleted{j}"])
        # Jackknife pseudovalues retain cross-sector and cross-depth correlations.
        pseudo = m*center - (m-1)*deleted
        cov = np.cov(pseudo, rowvar=False, ddof=1) / m
        means.append(center)
        biases.append(center - pseudo.mean(axis=0))
        errors.append(np.sqrt(np.diag(cov)))
        covariances.append(cov)

    for name, rebuilt in (("all_value", means), ("all_se", errors),
                          ("all_bias", biases), ("all_cov", covariances)):
        compare(report, name, mc[name], rebuilt)
    old_slots(report, "all_value_legacy", mc["all_value"], widths, mc["value"])
