"""Independent explicit cap-scan and boundary validator, 3 <= n <= 8.

Stage alongside the unchanged explicit.py, charges.py and neutral.py.
Intended for a dedicated single-core Linux worker.

No rotation kernels, reference spectra, Hamiltonian diagonalization,
measurement inputs, or numerical files are used.
"""

from contextlib import contextmanager
import resource

import numpy as np
from scipy.sparse import csr_matrix

import explicit as ex
import charges
import neutral as neu


__all__ = ["calculate"]

R = np.longdouble
DEPTH = 8
CUTOFF = R("1e-9")
BLOCK = 4
ROWS = 8192
ATOL = R("3e-10")
RTOL = R("3e-10")


def _require(condition, label):
    if not condition:
        raise ArithmeticError(label)


@contextmanager
def _memory_guard():
    """Fail closed before exceeding the worker address-space budget."""
    old = resource.getrlimit(resource.RLIMIT_AS)
    limit = 88 * (1 << 30)
    if old[0] != resource.RLIM_INFINITY:
        limit = min(limit, old[0])
    if old[1] != resource.RLIM_INFINITY:
        limit = min(limit, old[1])

    changed = old[0] != limit
    if changed:
        resource.setrlimit(resource.RLIMIT_AS, (limit, old[1]))
    try:
        yield
    finally:
        if changed:
            resource.setrlimit(resource.RLIMIT_AS, old)


def _blocks(width):
    for j in range(0, width, BLOCK):
        yield slice(j, min(width, j + BLOCK))


def _finite(x, label):
    x = np.asarray(x)
    for i in range(0, len(x), 262144):
        _require(
            np.isfinite(x[i:i + 262144]).all(),
            label + " nonfinite",
        )


def _close(x, y, label):
    x = np.atleast_1d(x)
    y = np.atleast_1d(y)
    _require(x.shape == y.shape, label + " shape")

    for i in range(0, len(x), ROWS):
        a = x[i:i + ROWS]
        b = y[i:i + ROWS]
        _require(
            np.isfinite(a).all() and np.isfinite(b).all(),
            label + " nonfinite",
        )
        _require(
            np.all(np.abs(a - b) <= ATOL + RTOL * np.abs(b)),
            label,
        )


def _cross(x, y):
    """Long-double row-blocked contraction, including off-diagonals."""
    _require(
        x.ndim == y.ndim == 2 and x.shape[0] == y.shape[0],
        "contraction dimensions",
    )
    _require(x.dtype == R and y.dtype == R, "contraction precision")

    result = np.zeros((x.shape[1], y.shape[1]), dtype=R)
    correction = np.zeros_like(result)

    for i in range(0, len(x), ROWS):
        a = np.ascontiguousarray(x[i:i + ROWS].T)
        b = a if x is y else np.ascontiguousarray(y[i:i + ROWS].T)

        part = a @ b.T
        increment = part - correction
        updated = result + increment
        correction = (updated - result) - increment
        result = updated

    _finite(result, "contraction")
    return result


def _casimir_factors(n, target):
    """Construct a polynomial equal to the spectral indicator of target.

    For each root r above target t, use

        T_k(1 - alpha * (C - t)),
        alpha = (1 - cos(pi / (2*k))) / (r - t).

    The factor is one at t and zero at r. Choose the least k that
    keeps its argument in [-1, 1] throughout [t, maximum Casimir].

    The positive-charge space excludes the singlet. Its sole possible
    Casimir below the adjoint is removed by the final linear factor.
    """
    values = {
        (a * (a + 3) + b * (b + 1)) // 2
        for a in range(n + 1)
        for b in range(min(a, n - a) + 1)
    }

    _require(target in (0, 3) and target in values, "Casimir target")

    if target == 3:
        values.discard(0)

    top = max(values)
    pi = np.arccos(R(-1))
    factors = []

    for root in sorted((r for r in values if r > target), reverse=True):
        degree = 1
        alpha = R(1) / R(root - target)

        while alpha * R(top - target) > R(2):
            degree += 1
            alpha = (
                R(1) - np.cos(pi / R(2 * degree))
            ) / R(root - target)

        factors.append((degree, alpha))

    for root in sorted(r for r in values if r < target):
        factors.append((1, R(1) / R(root - target)))

    _require(len(factors) == len(values) - 1, "Casimir factor count")
    return tuple(factors)


def _project_block(c, target, factors, x):
    """Evaluate the Casimir polynomial by Chebyshev recurrence."""
    y = np.ascontiguousarray(x, dtype=R)
    t = R(target)

    for degree, alpha in factors:
        previous = y
        current = y - alpha * (c @ y - t * y)

        for _ in range(1, degree):
            successor = (
                R(2) * (current - alpha * (c @ current - t * current))
                - previous
            )
            previous, current = current, successor

        y = current

    _finite(y, "Casimir projection")
    error=c @ y - t * y
    _close(error, np.zeros_like(error), "Casimir eigenvalue")
    err2=np.sum(error*error,axis=0,dtype=R)
    norm2=np.sum(x*x,axis=0,dtype=R)
    _require(np.all(err2<=R("1e-18")*np.maximum(1,norm2)),
             "normwise Casimir defect")
    return y


def _project(n, c, target, x):
    """Full-space projection with a global orthogonality check."""
    _require(c.dtype == R and x.dtype == R, "projection precision")
    _require(c.shape == (len(x), len(x)), "Casimir dimensions")

    factors = _casimir_factors(n, target)
    y = np.empty(x.shape, dtype=R, order="F")

    for s in _blocks(x.shape[1]):
        y[:, s] = _project_block(c, target, factors, x[:, s])

    gram = _cross(y, y)
    _close(_cross(x, y), gram, "orthogonal Casimir projection")

    return y, gram


def _neutral_anchor(n, basis, filled, current):
    """Independent QF from neutral raising operators.

    Internal generators preserve each orbital's total occupancy.
    The subspace with exactly two particles per orbital therefore
    contains the entire Casimir orbit of F.
    """
    keep = np.ones(len(basis), dtype=bool)
    for i in range(n):
        local = (basis >> (4 * i)) & 15
        keep &= np.isin(local, (3, 5, 6, 9, 10, 12))

    reduced = basis[keep]
    pos = int(np.searchsorted(reduced, filled))
    _require(
        pos < len(reduced) and int(reduced[pos]) == filled,
        "neutral anchor determinant",
    )

    c = csr_matrix((len(reduced), len(reduced)), dtype=R)

    # Recover integer root signs before applying the exact dyadic
    # generator weights. No binary64 root magnitude enters C.
    count = 0
    for j, op in enumerate(neu.spin(n, reduced)):
        root = op.astype(R)
        root.data[:] = np.sign(root.data)
        weight = R(1) if j < 2 else R(1) / R(2)
        c = c + weight * (root.T @ root)
        count += 1

    _require(count == 4, "neutral positive roots")
    c = c.tocsr()
    c.eliminate_zeros()

    f = np.zeros((len(reduced), 1), dtype=R)
    f[pos, 0] = R(1)

    projected, _ = _project(n, c, 0, f)
    a = projected[:, 0].copy()

    _close(a @ a, a[pos], "neutral singlet normalization")
    _require(a[pos] > 0, "nonzero neutral singlet")

    if current:
        twice_jz = np.zeros(len(reduced), dtype=np.int64)
        for i in range(n):
            x = (reduced >> (4 * i)) & 15
            charge = (
                (x & 1) + ((x >> 1) & 1)
                - ((x >> 2) & 1) - ((x >> 3) & 1)
            )
            twice_jz += (2 * i - n + 1) * charge

        a *= twice_jz.astype(R) / R(2)

    answer = np.zeros(len(basis), dtype=R)
    answer[keep] = a
    return answer


def _angular(n, basis):
    """Explicit neutral L+ with long-double orbital coefficients."""
    prefix = np.empty((4 * n, len(basis)), dtype=np.int8)
    prefix[0] = 1

    for k in range(1, 4 * n):
        occupied = ((basis >> (k - 1)) & 1).astype(np.int8)
        prefix[k] = prefix[k - 1] * (1 - 2 * occupied)

    terms = [
        (
            4 * i + f,
            4 * (i + 1) + f,
            np.sqrt(R((i + 1) * (n - 1 - i))),
        )
        for i in range(n - 1)
        for f in range(4)
    ]

    op = charges.incidence(basis, prefix, terms, False)
    op = op.astype(R, copy=False).tocsr()
    _finite(op.data, "angular generator")
    return op


def _initial(n, sector, basis, filled, f):
    """Construct orbital-major raw seeds with fixed branch ordering."""
    if sector == "J":
        orbital, rp, jp = ex._current_sector(n, basis)
        seed = np.asarray(jp @ f, dtype=R)
        del jp

        direct = np.zeros(len(orbital), dtype=R)

        for i in range(n):
            word, sign = ex._toggle(
                filled, (4 * i + 3, 4 * i + 1)
            )
            pos = int(np.searchsorted(orbital, word))
            _require(
                pos < len(orbital) and int(orbital[pos]) == word,
                "positive-charge determinant",
            )
            direct[pos] += R(sign) * R(2 * i - n + 1) / R(2)

        _close(seed, direct, "absolute current seed")
        _close(
            direct @ direct,
            sum(
                (R(2 * i - n + 1) / R(2)) ** 2
                for i in range(n)
            ),
            "current seed norm",
        )

        return (
            orbital,
            seed[:, None],
            rp.astype(R, copy=False),
            None,
        )

    rs, transfers, stress = ex._transfers(n, basis, filled)
    contact = transfers[:, 0].copy()

    if sector == "T":
        return basis, stress[:, None], None, contact

    d = n * (n + 1) // 2
    u = 2 * n - 1
    columns = [f]

    for j, r in enumerate(rs[1:-1], start=1):
        dr = 2 * (n - 1 - r) + 1
        columns.append(
            transfers[:, j] + R(dr) / R(d - u) * contact
        )

    return basis, np.column_stack(columns), None, contact


def _check_raw(n, sector, orbital, bridge, d, c, h, seed):
    size = len(orbital)

    _require(
        d.shape == c.shape == bridge.shape == (size, size),
        "raw operator dimensions",
    )
    _require(d.dtype == R and c.dtype == R, "raw operator precision")
    _require(len(h) == size, "excitation dimensions")

    for op in (d,c,bridge):
        _require(op.nnz < np.iinfo(op.indptr.dtype).max and
                 size < np.iinfo(op.indices.dtype).max and
                 int(op.indptr[-1])==len(op.data), "CSR index capacity")
    _finite(d.data, "full shifted Hamiltonian")
    _finite(c.data, "full Casimir")
    _finite(seed, "raw seeds")

    holes = 2 * n - sum(
        (orbital >> (4 * i + f)) & 1
        for i in range(n)
        for f in (0, 3)
    )

    mapped = np.asarray(abs(bridge) @ h).ravel()
    _require(np.array_equal(mapped, holes), "excitation bridge")

    parity = 1 if sector == "J" else 0
    _require(
        np.all((h >= 0) & (h <= 2 * n - parity)),
        "excitation range",
    )
    _require(np.all(h % 2 == parity), "excitation parity")

    for j in range(seed.shape[1]):
        expected = (
            1 if sector == "J"
            else 0 if sector == "S" and j == 0
            else 2
        )
        _require(
            not np.any(seed[h != expected, j]),
            "initial excitation shell",
        )

    # Check the support of every stored D transition in bounded chunks.
    for i in range(0, size, ROWS):
        stop = min(size, i + ROWS)
        ptr = d.indptr[i:stop + 1]
        col = d.indices[ptr[0]:ptr[-1]]
        row_h = np.repeat(h[i:stop], np.diff(ptr))
        change = h[col] - row_h

        _require(
            np.all((change == 0) | (np.abs(change) == 2)),
            "Hamiltonian excitation transition",
        )


def _chains(seed, d, h, cap, metric, augment):
    """Same branchwise two-pass recurrence as explicit._chains.

    Apply D first and then mask its image. This avoids constructing
    a second large CSR matrix when the cap covers the whole basis.

    The augmented frame retains the literal inside and outside images
    of every accepted normalized pole, with no boundary compression.
    """
    keep = h <= cap
    outside = ~keep
    beyond = h > cap + 2

    size, count = seed.shape
    b = DEPTH * count
    width = 3 * b if augment else b

    frame = np.zeros((size, width), dtype=R, order="F")
    lengths = np.zeros(b, dtype=R)

    _require(not np.any(seed[outside]), "initial cap support")

    for branch in range(count):
        accepted = []
        v = seed[keep, branch].copy()

        for depth in range(DEPTH):
            j = depth * count + branch
            original = v.copy()

            if depth:
                for _ in range(2):
                    for old in accepted:
                        v -= (metric * (old @ v)) * old

                # Independent simultaneous-projection residual check.
                residual = original.copy()
                for old in accepted:
                    residual -= (metric * (old @ original)) * old

                _close(v, residual, "branch recurrence residual")
                del residual

            length = np.sqrt(metric * (v @ v))
            _require(np.isfinite(length), "pole length")
            lengths[j] = length

            # Preserve the rejected norm. Later entries remain zero.
            if length <= CUTOFF:
                break

            v = v / length
            accepted.append(v)
            frame[keep, j] = v

            image = d @ frame[:, j]
            _finite(image, "unrestricted raw image")

            _require(
                not np.any(image[beyond]),
                "raw boundary support",
            )

            if depth == 0:
                _require(
                    not np.any(image[outside]),
                    "first insertion support",
                )

            if augment:
                frame[keep, b + j] = image[keep]
                frame[outside, 2 * b + j] = image[outside]

            if depth + 1 < DEPTH:
                v = image[keep].copy()

            del image, original

        if accepted:
            old_frame = np.column_stack(accepted)
            _close(
                metric * _cross(old_frame, old_frame),
                np.eye(len(accepted), dtype=R),
                "branch pole orthonormality",
            )
            del old_frame

    _require(np.all(lengths[:count] > CUTOFF), "initial branch rank")

    for branch in range(count):
        stopped = False

        for j in range(branch, b, count):
            if stopped:
                _require(lengths[j] == 0, "post-deflation norm")

            if lengths[j] <= CUTOFF:
                stopped = True
                for offset in range(0, width, b):
                    _require(
                        not np.any(frame[:, offset + j]),
                        "deflated raw column",
                    )

    return frame, lengths


def _physical_checks(x, bridge, rp, parity, angular, ell, ph_sign):
    """Check restored physical quantum numbers in neutral coordinates."""
    orbital = bridge @ x

    if rp is not None:
        lowered = rp.T @ orbital
        _close(
            rp @ lowered,
            R(2) * orbital,
            "adjoint ladder normalization",
        )
        physical = (-R(2) / R(5)) * lowered
    else:
        physical = orbital

    _close(
        physical[parity],
        R(ph_sign) * physical,
        "restored particle-hole parity",
    )

    _close(
        angular.T @ (angular @ physical),
        R(ell * (ell + 1)) * physical,
        "orbital angular momentum",
    )

    return physical


def _archive(**arrays):
    """Encode binary64 high parts and binary64 long-double residuals."""
    main = {}
    tail = {}

    for name, x in arrays.items():
        x = np.asarray(x)
        _require(x.dtype == R, "archive input precision")
        _finite(x, "archive input")

        hi = x.astype(np.float64)
        lo = (x - hi.astype(R)).astype(np.float64)

        _finite(hi, "archive high")
        _finite(lo, "archive low")

        reconstructed = hi.astype(R) + lo.astype(R)

        _require(
            np.array_equal(reconstructed.astype(np.float64), hi),
            "archive high reconstruction",
        )
        _require(
            np.array_equal(reconstructed - hi.astype(R), lo.astype(R)),
            "archive low reconstruction",
        )

        if np.finfo(R).nmant + 1 == 64:
            _require(
                np.array_equal(reconstructed, x),
                "long-double archive round trip",
            )

        main[name] = hi.tolist()
        tail[name] = lo.tolist()

    main["tail"] = tail
    return main


def _one_cap(
    n, sector, cap, augment, seed, d, c, h,
    bridge, rp, parity, angular, anchor,
):
    current = sector == "J"
    target = 3 if current else 0
    metric = R(2) if current else R(1)
    factor = R(8) / R(25) if current else R(1)
    ell = {"S": 0, "J": 1, "T": 2}[sector]
    ph_sign = -1 if current else 1

    b = DEPTH * seed.shape[1]
    width = 3 * b if augment else b

    raw, lengths = _chains(seed, d, h, cap, metric, augment)

    _require(raw.shape == (len(h), width), "raw frame dimensions")

    # Q acts after the raw support split. Each of the three groups
    # receives exactly the same unrestricted Casimir projector.
    q, g_raw = _project(n, c, target, raw)
    del raw

    dq = np.empty_like(q, order="F")

    for s in _blocks(width):
        block = np.ascontiguousarray(q[:, s])
        image = d @ block

        _finite(image, "projected Hamiltonian image")
        _close(
            c @ image,
            R(target) * image,
            "Hamiltonian preserves Casimir",
        )

        physical = _physical_checks(
            block, bridge, rp, parity, angular, ell, ph_sign
        )

        if s.start == 0 and anchor is not None:
            _close(
                lengths[0] * physical[:, 0],
                anchor,
                "absolute projected seed",
            )

        del physical

        _physical_checks(
            image, bridge, rp, parity, angular, ell, ph_sign
        )

        dq[:, s] = image
        del block, image

    if augment:
        # The sum identity is checked, never used to manufacture either
        # independently projected boundary group.
        for s in _blocks(b):
            inside = slice(b + s.start, b + s.stop)
            outside = slice(
                2 * b + s.start,
                2 * b + s.stop,
            )

            _close(
                q[:, inside] + q[:, outside],
                dq[:, s],
                "projected inside plus outside",
            )

    b_raw = _cross(q, dq)
    dq0 = dq[:, :b]
    k_raw = _cross(dq0, dq0)

    g = factor * g_raw
    insertion = factor * b_raw
    k = factor * k_raw

    _require(g[0,0] > R("1e-15"), "nonvanishing symmetry anchor")
    if sector == "T":
        # Each contact t is normalized and distinct transfers are orthogonal.
        total=sum((R(3*(t+1-n)**2)/R(n*(n-1))-1)**2 for t in range(2*n-1))
        _close(lengths[0]**2,total,"stress seed absolute normalization")

    _close(g, g.T, "G Hermiticity")
    _close(insertion, insertion.T, "B Hermiticity")
    _close(k, k.T, "K Hermiticity")

    _require(
        g.shape == insertion.shape == (width, width),
        "moment dimensions",
    )
    _require(k.shape == (b, b), "second moment dimensions")

    for j in range(b):
        if lengths[j] <= CUTOFF:
            _require(
                not np.any(k[j, :]) and not np.any(k[:, j]),
                "deflated second moments",
            )
            for offset in range(0, width, b):
                i = offset + j
                for matrix in (g, insertion):
                    _require(
                        not np.any(matrix[i, :])
                        and not np.any(matrix[:, i]),
                        "deflated moment column",
                    )

    augmented = None

    if augment:
        base = slice(0, b)
        inside = slice(b, 2 * b)
        outside = slice(2 * b, 3 * b)

        # These checks exercise all cross-block elements, including
        # directions that a compressed boundary implementation can lose.
        _close(
            g[:, inside] + g[:, outside],
            insertion[:, base],
            "augmented first-moment closure",
        )

        _close(
            insertion[base, inside] + insertion[base, outside],
            k,
            "augmented second-moment closure",
        )

        _close(
            g[inside, inside] + g[inside, outside]
            + g[outside, inside] + g[outside, outside],
            k,
            "boundary Gram closure",
        )

        augmented = _archive(G=g, B=insertion)

    record = dict(
        cap=int(cap),
        **_archive(
            lengths=lengths,
            G=g[:b, :b],
            B=insertion[:b, :b],
            K=k,
        ),
    )

    return record, augmented


def calculate(n, sector):
    """Return the three-cap scan and first-cap uncompressed boundary."""
    if type(n) is not int or not 3 <= n <= 8:
        raise ValueError("n must be an integer from 3 through 8")
    if sector not in ("S", "J", "T"):
        raise ValueError("sector must be S, J, or T")

    _require(np.finfo(R).nmant + 1 >= 64, "long-double precision")
    _require(ex._DEPTH == DEPTH, "original recurrence depth")
    _require(ex._CUTOFF == CUTOFF, "original deflation threshold")

    with _memory_guard(), np.errstate(
        over="raise", invalid="raise", divide="raise"
    ):
        basis = charges.states(n)

        _require(
            np.array_equal(basis, neu.neutral_basis(n)),
            "independent neutral enumeration",
        )

        filled = sum(9 << (4 * i) for i in range(n))
        pos = int(np.searchsorted(basis, filled))

        _require(
            pos < len(basis) and int(basis[pos]) == filled,
            "filled determinant",
        )

        f = np.zeros(len(basis), dtype=R)
        f[pos] = R(1)

        orbital, initial, rp, contact = _initial(
            n, sector, basis, filled, f
        )

        expected_count = (
            max(1, (n + 1) // 2 - 1) if sector == "S" else 1
        )
        _require(
            initial.shape == (len(orbital), expected_count),
            "seed branch dimensions",
        )

        # Build these expensive operators only once per sector.
        bridge, d, c, h = ex._raw_operators(n, orbital)

        bridge = bridge.astype(R, copy=False).tocsr()
        d = d.tocsr()
        c = c.astype(R, copy=False).tocsr()

        seed = np.asarray(bridge.T @ initial, dtype=R)
        _close(bridge @ seed, initial, "CAR coordinate bridge")
        del initial

        _check_raw(n, sector, orbital, bridge, d, c, h, seed)

        if contact is not None:
            raw_f = bridge.T @ f
            _close(
                d @ raw_f,
                -(bridge.T @ contact),
                "absolute DF contact identity",
            )
            del raw_f, contact

        del f

        # No full neutral Shell is instantiated. Only its independent
        # enumeration, positive roots and PH helper are needed.
        parity = neu.particle_hole(n, basis)
        angular = _angular(n, basis)

        anchor = None
        if sector in ("S", "J"):
            anchor = _neutral_anchor(
                n, basis, filled, current=(sector == "J")
            )

        first = 3 if sector == "J" else 4
        full = 2 * n - int(sector == "J")
        caps = (first, first + 2, full)

        _require(np.all(h <= full), "full excitation support")

        scan = []
        aug = None

        # Preserve three entries even when the last two caps coincide.
        for index, cap in enumerate(caps):
            record, extra = _one_cap(
                n, sector, cap, index == 0,
                seed, d, c, h, bridge, rp,
                parity, angular, anchor,
            )
            scan.append(record)

            if index == 0:
                aug = extra
            else:
                _require(extra is None, "unexpected augmentation")

        _require(len(scan) == 3 and aug is not None, "output structure")

        return dict(n=n, sector=sector, scan=scan, aug=aug)
