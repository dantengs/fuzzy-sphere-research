"""check_draw.py — independent blind verification of paired SO(3) sampling.

Static source review only. No tests, data inspection, or calculations were run.
Branch verification relies on the dispatcher's confirmation.

The occupancy construction assumes balanced S transfers and the two
flavor-conjugate odd-transfer J branches. The included basis implementation
was outside the permitted reading scope. Orbital histograms can verify the
combined branch multiplicities but cannot distinguish a duplicated branch
from its flavor conjugate.

The trial schema retains aggregates rather than individual contractions.
This verifier reconstructs every stored aggregate from reference contractions.
It cannot authenticate unrecorded trial contractions, native implementation
identity, or the independence of the supplied evidence.

Native edge and image counters receive structural checks where their exact
construction is unavailable. No Ritz problem or joint statistics are solved.

Requires NumPy with PCG64DXSM and at least 64 significand bits in longdouble.
All matrix operations below use elementwise reductions or unoptimized einsum.
"""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb, isqrt

import numpy as np


_R = np.longdouble
_F = np.float64
_U = np.uint64
_I = np.uint32

_TOL = _R("2e-8")
_GRID = 1 << 52
_SEEDS = (492017263, 859133679)
_GROUPS = 64
_ROWS = len(_SEEDS) * _GROUPS
_DRAWS = 512
_BATCH = 64
_SECTORS = ("S", "J")

_COMMON = {"keys", "counts", "mass", "norms", "exact", "blocks"}
_TRIAL = _COMMON | {"meta", "drawn", "layers", "core"}
_REFERENCE = _COMMON | {"meta", "total"}
_EXPLICIT = _COMMON


def _require(condition):
    if not condition:
        raise ArithmeticError("paired verification failed")


def _array(data, name, shape, dtype):
    x = data[name]
    _require(isinstance(x, np.ndarray))
    _require(x.dtype == np.dtype(dtype) and x.shape == tuple(shape))
    return np.asarray(x)


def _finite(x):
    _require(np.isfinite(x).all())


def _same(x, y):
    _require(np.array_equal(x, y))


def _near(actual, expected):
    a = np.asarray(actual)
    b = np.asarray(expected)
    _require(a.shape == b.shape)
    _finite(a)
    _finite(b)
    _require(np.all(np.abs(a - b) <= _TOL + _TOL * np.abs(b)))


def _zero(x):
    _finite(x)
    _require(not np.any(x))


def _unpack(data, name, shape):
    z = _array(data, name, (2,) + tuple(shape), _F)
    _finite(z)
    hi = z[0].astype(_R)
    lo = z[1].astype(_R)
    value = hi + lo
    _finite(value)
    _same(value.astype(_F), z[0])
    _same(value - hi, lo)
    return value


def _gram(g):
    """Symmetry and positive semidefiniteness using shifted Schur complements."""
    g = np.asarray(g)
    _require(g.ndim >= 2 and g.shape[-1] == g.shape[-2])
    _near(g, g.swapaxes(-1, -2))

    b = g.shape[-1]
    matrices = g.reshape(-1, b, b)
    diag = np.arange(b)

    for start in range(0, len(matrices), _BATCH):
        x = matrices[start:start + _BATCH].astype(_F, copy=True)
        x = (x + x.swapaxes(1, 2)) * 0.5
        x[:, diag, diag] += float(_TOL)

        for j in range(b):
            pivot = x[:, j, j]
            _require(np.isfinite(pivot).all() and np.all(pivot > 0))
            if j + 1 < b:
                v = x[:, j + 1:, j] / np.sqrt(pivot)[:, None]
                x[:, j + 1:, j + 1:] -= v[:, :, None] * v[:, None, :]


def _catalog(n):
    """Enumerate flavor occupancy masks without constructing a Hamiltonian.

    Each mask chooses distinct orbitals within one flavor. A pair of masks
    describes holes in the initially occupied flavors or particles in the
    initially empty flavors. Equal orbital-index sums impose M = 0.
    """
    powers = tuple(5 ** i for i in range(n))
    core = 2 * sum(powers)
    masks = {}

    for r in range(3):
        entries = []
        for occupied in combinations(range(n), r):
            mask = sum(1 << i for i in occupied)
            code = sum(powers[i] for i in range(n) if mask & (1 << i))
            entries.append((sum(occupied), code))
        _require(len(entries) == comb(n, r))
        masks[r] = entries

    def pairs(a, b):
        grouped = defaultdict(Counter)
        for ia, ca in masks[a]:
            for ib, cb in masks[b]:
                grouped[ia + ib][ca + cb] += 1
        _require(
            sum(sum(row.values()) for row in grouped.values())
            == comb(n, a) * comb(n, b)
        )
        return grouped

    def matched(holes, particles):
        result = Counter()
        expected = 0
        for angular, left in holes.items():
            right = particles.get(angular, {})
            expected += sum(left.values()) * sum(right.values())
            for h, nh in left.items():
                for p, npart in right.items():
                    result[core - h + p] += nh * npart
        _require(sum(result.values()) == expected)
        return result

    scalar = Counter()
    current = Counter()

    for r in range(3):
        balanced = pairs(r, r)
        scalar.update(matched(balanced, balanced))

    for r in range(2):
        plus = pairs(r + 1, r)
        minus = pairs(r, r + 1)

        # The two charge branches have separate multiplicities even when
        # their orbital labels coincide. Flavor exchange leaves the orbital
        # histogram unchanged.
        branch_a = matched(plus, minus)
        branch_b = matched(minus, plus)
        _require(branch_a and branch_a == branch_b)
        current.update(branch_a)
        current.update(branch_b)

    catalog = {"S": scalar, "J": current}
    _require(core in scalar and core in current)

    mirror = {}
    degree = {}
    union = sorted(set(scalar) | set(current))

    for key in union:
        _require(0 <= key < 5 ** n)
        x = key
        number = moment = excess = reversed_key = 0

        for i in range(n):
            x, w = divmod(x, 5)
            number += w
            moment += i * w
            excess += max(w - 2, 0)
            reversed_key = 5 * reversed_key + w

        _require(x == 0)
        _require(number == 2 * n and moment == n * (n - 1))
        _require(excess in (0, 2, 3, 4))
        _require((excess == 0) == (key == core))

        if key in current:
            _require(excess <= 3)

        degree[key] = excess
        mirror[key] = reversed_key

    for counts in catalog.values():
        for key, count in counts.items():
            _require(count > 0 and counts[mirror[key]] == count)

    levels = {}
    for d in (2, 3, 4):
        labels = [key for key in union if degree[key] == d]
        if labels:
            levels[d] = np.asarray(labels, dtype=_U)

    _require(bool(levels))
    return catalog, core, mirror, levels


def _schema(sample, reference, explicit, levels, n):
    _require(isinstance(sample, dict) and isinstance(reference, dict))

    trial_names = {
        sector + "_" + name
        for sector in _SECTORS for name in _TRIAL
    }
    reference_names = {
        sector + "_" + name
        for sector in _SECTORS for name in _REFERENCE
    }

    for d in levels:
        trial_names.update(
            "d{}_{}".format(d, name)
            for name in ("keys", "edge", "samples")
        )

    _require(set(sample) == trial_names)
    _require(set(reference) == reference_names)

    if explicit is not None:
        _require(n <= 6 and isinstance(explicit, dict))
        _require(set(explicit) == set(_SECTORS))
        for sector in _SECTORS:
            _require(isinstance(explicit[sector], dict))
            _require(set(explicit[sector]) == _EXPLICIT)


def _sector_view(data, sector, names):
    return {name: data[sector + "_" + name] for name in names}


def _profile(data, keys, counts, b, reverse, plain=False):
    p = len(keys)
    k = _array(data, "keys", (p,), _U)
    c = _array(data, "counts", (p,), _U)

    if plain:
        order = np.argsort(k, kind="stable")
        _same(k[order], keys)
        _same(c[order], counts)

        mass = _array(data, "mass", (p,), _F)[order].astype(_R)
        norms = _unpack(data, "norms", (b,))
        exact = _array(data, "exact", (b, b), _F).astype(_R)
    else:
        order = None
        _same(k, keys)
        _same(c, counts)

        mass = _unpack(data, "mass", (p,))
        norms = _unpack(data, "norms", (b,))
        exact = _unpack(data, "exact", (b, b))

    _finite(mass)
    _finite(norms)
    _finite(exact)
    _require(np.all(mass >= 0) and np.all(norms >= 0))

    active = norms > _R("1e-9")
    _require(len(norms) % 8 == 0)
    for chain in norms.reshape(8, -1).T:
        _require(chain[0] > _R("1e-9"))
        stopped = np.flatnonzero(chain <= _R("1e-9"))
        if len(stopped):
            _zero(chain[stopped[0] + 1:])
    active_count = int(np.count_nonzero(active))
    _require(active_count > 0)

    total_mass = mass.sum(dtype=_R)
    if plain:
        _near(total_mass, _R(active_count))
    else:
        _require(abs(total_mass - active_count) < _R("1e-10"))

    # A pi orbital rotation reverses occupation labels. At fixed ell and
    # M = 0 its common phase cancels in the mass and Gram contractions.
    _near(mass, mass[reverse])
    _gram(exact)

    dead = ~active
    if np.any(dead):
        _zero(exact[dead, :])
        _zero(exact[:, dead])

    return {
        "mass": mass,
        "norms": norms,
        "exact": exact,
        "active": active,
        "order": order,
    }


def _compare_profiles(a, b):
    _same(a["active"], b["active"])
    for name in ("mass", "norms", "exact"):
        _near(a[name], b[name])


def _reference_terms(n):
    """Independent integer trace identities and reference term count."""
    mu3 = n * (n - 1)
    k = isqrt(mu3 // 3)
    u = 2 * n - 1
    denominator = 3 * (2 * k + 1)

    weights = (
        (n - 1 + k, u * (3 * (k + 1) ** 2 - mu3)),
        (n + k, u * (mu3 - 3 * k ** 2)),
    )

    _require(all(0 <= t < u and w >= 0 for t, w in weights))
    _require(sum(w for _, w in weights) == u * denominator)
    _require(
        3 * sum(w * (t + 1 - n) ** 2 for t, w in weights)
        == u * denominator * mu3
    )

    # Six unordered density pairs and four ordered pairing terms for
    # every allowed ordered pair of orbital indices at a nonzero node.
    return sum(
        (comb(4, 2) + 4) * (u - t) ** 2
        for t, w in weights if w
    )


def _metadata(data, n, words, used, reference):
    meta = tuple(int(v) for v in _array(data, "meta", (6,), _U))
    states, edges, local, selected, bits, image = meta

    _require(states == words)
    _require(selected == used)
    _require(bits == np.finfo(_R).nmant + 1 and bits >= 64)
    _require(states < image <= comb(4 * n, 2 * n))

    # The permitted sources expose the edge count but do not specify
    # the native graph's coalescing convention.
    _require(0 < edges <= states * (1 + (4 * n) ** 4))
    _require(0 < local <= (4 * n) ** 4)

    if reference:
        _require(local == _reference_terms(n))

    return meta


def _check_raw_chunk(x, mass, active):
    _finite(x)
    _gram(x[:, 0])

    missing = mass == 0
    if np.any(missing):
        _zero(x[missing])

    dead = ~active
    if np.any(dead):
        _zero(x[:, :, dead, :])
        _zero(x[:, :, :, dead])


def _full_reference(raw, ref, trial_profile, ref_profile,
                    reverse, explicit_data, explicit_profile):
    p, _, b, _ = raw.shape
    declared = _unpack(ref, "total", (2, b, b))
    total = np.zeros((2, b, b), dtype=_R)

    if explicit_data is not None:
        other = _array(explicit_data, "blocks", (p, 2, b, b), _F)
        other_total = np.zeros_like(total)
        order = explicit_profile["order"]

    for start in range(0, p, _BATCH):
        end = min(start + _BATCH, p)
        sl = slice(start, end)
        x = raw[sl]

        _check_raw_chunk(
            x, ref_profile["mass"][sl], ref_profile["active"]
        )

        # The two-node insertion need not respect orbital reversal on
        # individual patterns. Only G receives this reversal check.
        _near(x[:, 0], raw[reverse[sl], 0])

        total += np.add.reduce(x, axis=0, dtype=_R)

        if explicit_data is not None:
            y = other[order[sl]]
            _check_raw_chunk(
                y, explicit_profile["mass"][sl], explicit_profile["active"]
            )
            _near(x, y)
            other_total += np.add.reduce(y, axis=0, dtype=_R)

    _near(declared, total)
    # Small absolute errors in a metric null direction can alter a weak rank.
    for profile in (trial_profile, ref_profile):
        dead = ~profile["active"]
        for x in (declared, total):
            _zero(x[:, dead, :])
            _zero(x[:, :, dead])
    _near(total[0], ref_profile["exact"])
    _near(total[0], trial_profile["exact"])
    _near(declared[0], ref_profile["exact"])

    _gram(total[0])
    _gram(declared[0])

    # Preserve both orientations during summation and comparison.
    # Hermiticity is required only after summation over every pattern.
    _near(total[1], total[1].T)
    _near(declared[1], declared[1].T)

    if explicit_data is not None:
        _near(other_total, total)
        _near(other_total, declared)
        _near(other_total[0], explicit_profile["exact"])
        _near(other_total[1], other_total[1].T)
        _gram(other_total[0])
    return total


def _load_sector(n, sector, counts, mirror, sample, reference, explicit):
    trial = _sector_view(sample, sector, _TRIAL)
    ref = _sector_view(reference, sector, _REFERENCE)
    extra = None if explicit is None else explicit[sector]

    labels = sorted(counts)
    p = len(labels)
    b = 8 * ((n - 1) // 2 if sector == "S" else 1)

    keys = np.asarray(labels, dtype=_U)
    multiplicity = np.asarray([counts[k] for k in labels], dtype=_U)
    positions = {k: i for i, k in enumerate(labels)}
    reverse = np.asarray(
        [positions[mirror[k]] for k in labels], dtype=np.intp
    )

    _same(reverse[reverse], np.arange(p, dtype=np.intp))

    tp = _profile(trial, keys, multiplicity, b, reverse)
    rp = _profile(ref, keys, multiplicity, b, reverse)
    _compare_profiles(tp, rp)

    ep = None
    if extra is not None:
        ep = _profile(extra, keys, multiplicity, b, reverse, plain=True)
        _compare_profiles(tp, ep)
        _compare_profiles(rp, ep)

    raw = _array(ref, "blocks", (p, 2, b, b), _F)
    words = sum(counts.values())
    rm = _metadata(ref, n, words, p, True)

    summed = _full_reference(raw, ref, tp, rp, reverse, extra, ep)

    return {
        "summed": summed,
        "trial": trial,
        "keys": keys,
        "positions": positions,
        "mass": tp["mass"],
        "active": tp["active"],
        "raw": raw,
        "width": b,
        "words": words,
        "reference_meta": rm,
    }


def _distribution(labels, sectors):
    """Rebuild the actual finite-grid law from the trial's pilot masses.

    Trial masses are independently compared with the reference before use.
    Substituting reference masses here could change rounded grid boundaries.
    """
    size = len(labels)
    mixture = np.zeros(size, dtype=_R)
    contributors = 0
    rows = {}

    for sector in _SECTORS:
        state = sectors[sector]
        lookup = state["positions"]
        row = np.fromiter(
            (lookup.get(int(k), -1) for k in labels),
            dtype=np.intp,
            count=size,
        )
        rows[sector] = row

        supported = row >= 0
        mass = np.zeros(size, dtype=_R)
        mass[supported] = state["mass"][row[supported]]
        z = mass.sum(dtype=_R)

        if z > 0:
            mixture += mass / z
            contributors += 1

    if contributors:
        density = (
            _R(1) / (5 * size)
            + _R(4) * mixture / (5 * contributors)
        )
    else:
        density = np.full(size, _R(1) / size, dtype=_R)

    _finite(density)
    _require(np.all(density > 0))
    _require(abs(density.sum(dtype=_R) - 1) < _R("1e-13"))

    # Scalar ordered accumulation preserves the specified rounding order.
    # Round to nearest with ties to even at the 52-bit grid.
    boundaries = np.empty(size + 1, dtype=_U)
    boundaries[0] = 0
    cumulative = _R(0)

    for i, probability in enumerate(density):
        cumulative += probability
        endpoint = int(np.rint(cumulative * _R(_GRID)))
        _require(0 <= endpoint <= _GRID + 1)
        boundaries[i + 1] = endpoint

    boundaries[-1] = _GRID
    _require(np.all(boundaries[1:] > boundaries[:-1]))

    widths = boundaries[1:] - boundaries[:-1]
    _require(sum(map(int, widths)) == _GRID)

    actual = widths.astype(_R) / _R(_GRID)
    _require(np.all(actual > 0) and actual.sum(dtype=_R) == 1)

    return boundaries, actual, rows


def _replay_ids(n, d, boundaries, recorded):
    """Replay the frozen integer streams independently of Generator.integers.

    For a 2**52 bound, multiply-high bounded uint64 sampling takes the
    upper 52 bits of each raw PCG64DXSM word, with no rejection.
    """
    size = len(boundaries) - 1
    expected = np.empty((_ROWS, _DRAWS), dtype=np.intp)

    for stream, seed in enumerate(_SEEDS):
        for group in range(_GROUPS):
            row = stream * _GROUPS + group
            engine = np.random.PCG64DXSM([seed, n, d, group])
            words = engine.random_raw(_DRAWS)
            integers = np.right_shift(words, _U(12))
            _require(np.all(integers < _GRID))

            # Integer inverse CDF. The first upper endpoint greater than
            # x equals the first endpoint greater than or equal to x + 1.
            ids = np.searchsorted(
                boundaries[1:], integers + _U(1), side="left"
            )
            _require(np.all(ids < size))
            _same(recorded[row], ids.astype(_I))

            _require(np.all(boundaries[ids] <= integers))
            _require(np.all(integers < boundaries[ids + 1]))
            expected[row] = ids

    return expected


def _tables(n, sample, levels, sectors, core):
    tables = {}
    hits = {core}

    for d, labels in levels.items():
        prefix = "d{}_".format(d)
        size = len(labels)

        _same(_array(sample, prefix + "keys", (size,), _U), labels)
        observed_edge = _array(sample, prefix + "edge", (size,), _U)
        observed_ids = _array(
            sample, prefix + "samples", (_ROWS, _DRAWS), _I
        )

        boundaries, probabilities, rows = _distribution(labels, sectors)
        _same(observed_edge, boundaries[1:])

        if d == 4:
            _require(np.all(rows["J"] < 0))

        ids = _replay_ids(n, d, boundaries, observed_ids)
        used = np.bincount(ids.ravel(), minlength=size)
        _require(int(used.sum()) == _ROWS * _DRAWS)
        hits.update(map(int, labels[used > 0]))

        tables[d] = {
            "probabilities": probabilities,
            "ids": ids,
            "rows": rows,
        }

    return tables, hits


def _weighted_group(raw, row, ids, probabilities):
    """Collapse duplicate IDs while retaining every draw in the denominator."""
    size = len(probabilities)
    frequency = np.bincount(ids, minlength=size)
    _require(len(frequency) == size and int(frequency.sum()) == _DRAWS)

    supported = row >= 0
    indices = np.flatnonzero(supported & (frequency > 0))
    unsupported = int(frequency[~supported].sum())

    _require(int(frequency[indices].sum()) + unsupported == _DRAWS)

    value = np.zeros(raw.shape[1:], dtype=_R)

    for start in range(0, len(indices), _BATCH):
        selected = indices[start:start + _BATCH]
        target = row[selected]
        _require(np.all(target >= 0) and np.all(target < len(raw)))

        factors = frequency[selected].astype(_R) / probabilities[selected]

        # Bound advanced indexing by _BATCH patterns. Accumulate both
        # raw G and raw B in their original orientation.
        value += np.einsum(
            "p,pijk->ijk",
            factors,
            raw[target],
            dtype=_R,
            optimize=False,
        )

    value /= _R(_DRAWS)
    _finite(value)
    return value, len(indices) == 0


def _trial_aggregates(n, sector, state, core, tables, hits):
    trial = state["trial"]
    raw = state["raw"]
    b = state["width"]
    keys = state["keys"]
    lookup = state["positions"]

    drawn = np.asarray(
        [int(k) for k in keys if int(k) in hits], dtype=_U
    )
    _same(_array(trial, "drawn", (len(drawn),), _U), drawn)
    _require(core in lookup and core in hits)

    tm = _metadata(trial, n, state["words"], len(drawn), False)
    rm = state["reference_meta"]
    _require(tm[0] == rm[0] and tm[4] == rm[4])

    base = _unpack(trial, "core", (2, b, b))
    _near(base, raw[lookup[core]])
    _gram(base[0])

    layers = _unpack(trial, "layers", (len(tables), _ROWS, 2, b, b))
    blocks = _unpack(trial, "blocks", (_ROWS, 2, b, b))

    reconstructed = np.broadcast_to(
        raw[lookup[core]], (_ROWS, 2, b, b)
    ).astype(_R, copy=True)

    stored_sum = np.broadcast_to(
        base, (_ROWS, 2, b, b)
    ).copy()

    for layer_index, d in enumerate(sorted(tables)):
        table = tables[d]
        row = table["rows"][sector]
        probabilities = table["probabilities"]
        saved = layers[layer_index]

        _gram(saved[:, 0])

        for group in range(_ROWS):
            value, unsupported_only = _weighted_group(
                raw, row, table["ids"][group], probabilities
            )

            if unsupported_only:
                _require(not np.any(saved[group]))

            _near(saved[group], value)
            reconstructed[group] += value

        stored_sum += saved

    _near(blocks, reconstructed)
    _same(blocks, stored_sum)
    _gram(blocks[:, 0])

    dead = ~state["active"]
    if np.any(dead):
        for x in (base, layers, blocks):
            _zero(x[..., dead, :])
            _zero(x[..., :, dead])

    return tm, reconstructed


def _verify(n, sample, reference, explicit):
    _require(type(n) is int and 3 <= n <= 12)
    _require(np.finfo(_R).nmant + 1 >= 64)

    catalog, core, mirror, levels = _catalog(n)
    _schema(sample, reference, explicit, levels, n)

    sectors = {}
    for sector in _SECTORS:
        sectors[sector] = _load_sector(
            n, sector, catalog[sector], mirror,
            sample, reference, explicit,
        )

    tables, hits = _tables(n, sample, levels, sectors, core)

    metadata, rebuilt = {}, {}
    for sector in _SECTORS:
        metadata[sector], rebuilt[sector] = _trial_aggregates(
            n, sector, sectors[sector], core, tables, hits
        )

    # The insertion rule list is independent of the sector.
    _require(metadata["S"][2] == metadata["J"][2])
    _require(
        sectors["S"]["reference_meta"][2]
        == sectors["J"]["reference_meta"][2]
    )

    pattern_count = sum(len(catalog[s]) for s in _SECTORS)

    # Only structural verification counts leave the blind boundary.
    return rebuilt, {k: v["summed"] for k, v in sectors.items()}, {
        "sectors": len(_SECTORS),
        "reference_patterns": pattern_count,
        "explicit_patterns": pattern_count if explicit is not None else 0,
        "strata": len(tables),
        "paired_groups": _ROWS,
        "draw_ids": _ROWS * _DRAWS * len(tables),
        "sector_layers": len(_SECTORS) * _ROWS * len(tables),
        "sector_blocks": len(_SECTORS) * _ROWS,
    }


def check(n, sample, reference, explicit=None):
    """Verify one size. The rebuilt matrices remain in the sealed comparison.

    Any malformed input, numerical failure, or failed invariant raises
    ArithmeticError with a fixed message. No diagnostic values are emitted.
    """
    try:
        with np.errstate(
            divide="raise", over="raise", invalid="raise", under="ignore"
        ):
            return _verify(n, sample, reference, explicit)
    except Exception:
        pass

    raise ArithmeticError("paired draw verification failed")
