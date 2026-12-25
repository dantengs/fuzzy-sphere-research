"""sector_independent.py

Independent sealed auditor for cs3, cs4, cs5 and cs12.

No project imports, Hamiltonian, eigensolver, sampling, or physical targets.
The dispatcher supplies isolated inputs and sets single-thread execution
before importing this module.
"""

import io
import json
import math
import zipfile
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

import numpy as np


SIZES = {"cs3": 3, "cs4": 4, "cs5": 5, "cs12": 12}
T = 1.e-10
S = 2.e-12
MINIMUM = 1.e-9
ANGLES = ((.41, .73), (-.56, 1.93))
ELL = np.array([0, 1, 0, 2])
CAS = np.array([0, 3, 2, 0])
PAR = np.array([1, 1, -1, 1])
RAW_PAR = PAR * (-1)**ELL
OMEGA = np.array([
    [0., 0., 0., 1.],
    [0., 0., 1., 0.],
    [0., -1., 0., 0.],
    [-1., 0., 0., 0.],
])


def require(condition):
    if not condition:
        raise ValueError("invalid sector audit evidence")


class Plan:
    """Build the complete expected inventory without reading the archive."""

    def __init__(self):
        self.fields = {}
        self.tests = {}

    def put(self, name, value, kind="d", tol=T):
        require(name not in self.fields)
        a = np.asarray(value)
        require(a.size > 0 and np.isfinite(a).all())
        self.fields[name] = (a, np.dtype(kind), tol)

    def eq(self, name, left, right=None, kinds="dd", tol=T):
        if right is None:
            right = left
        require(name not in self.tests)
        require(np.shape(left) == np.shape(right))
        self.tests[name] = tol
        self.put(name+"_lhs", left, kinds[0], tol)
        self.put(name+"_rhs", right, kinds[1], tol)

    def exact(self, name, value, kinds="qq", right=None):
        self.eq(name, value, right, kinds, 0.)


def orbital_rotation(d, alpha, beta):
    """Symmetric power of the ascending-m spin-half representation."""
    c, s = math.cos(beta/2), math.sin(beta/2)
    spin = np.array([[c, s], [-s, c]], complex)
    spin *= np.exp(1j*alpha*np.array([.5, -.5]))[:, None]
    u = np.ones((1, 1), complex)
    for degree in range(1, d):
        t = np.arange(degree)
        embedding = (
            np.sqrt((degree-t)/degree),
            np.sqrt((t+1)/degree),
        )
        result = np.zeros((degree+1, degree+1), complex)
        for a, b in product(range(2), repeat=2):
            result[a:a+degree, b:b+degree] += (
                spin[a, b]*u*np.outer(embedding[a], embedding[b])
            )
        u = result
    return u


def coupled_coefficients(n):
    """Normalized coefficients of the maximal-spin product polynomial."""
    result = np.zeros((n, n, 2*n-1))
    for a, b in product(range(n), repeat=2):
        result[a, b, a+b] = math.sqrt(
            math.comb(n-1, a)*math.comb(n-1, b)
            / math.comb(2*n-2, a+b)
        )
    return result


def internal_data():
    """Clifford bivectors in the declared generator order."""
    x = np.array([[0., 1.], [1., 0.]])
    y = np.array([[0., -1j], [1j, 0.]])
    z = np.diag([1., -1.])
    eye = np.eye(2)
    gamma = np.stack([
        np.kron(z, z), np.kron(x, z), np.kron(y, z),
        np.kron(eye, x), np.kron(eye, y),
    ])
    gens = [-1j*gamma[3]@gamma[4]]
    for i, a, b in ((1, 2, 0), (2, 0, 1), (0, 1, 2)):
        gens.extend([
            -1j*gamma[a]@gamma[b],
            1j*gamma[i]@gamma[4],
            -1j*gamma[i]@gamma[3],
        ])
    g = np.stack(gens)
    h = sum((j+1)*v for j, v in enumerate(g))*(1j/136)
    # Taylor polynomial at one eighth of the generator, then square.
    u = np.eye(4, dtype=complex)
    for k in range(20, 0, -1):
        u = np.eye(4)+h@u/k
    for _ in range(3):
        u = u@u
    return g, gamma, u


def diagonal_casimir(values):
    """Double commutator on a diagonal spin tensor by edge differences."""
    d = len(values)
    k = np.arange(1, d)
    delta = k*(d-k)*np.diff(values)
    return np.diag(np.r_[0., delta]-np.r_[delta, 0.])


def ph_image(a, signs):
    """Conjugation by the signed reversal, with no complex conjugation."""
    return (a*signs*signs[:, None])[..., ::-1, ::-1]


def representations(p, n, cg):
    d = 2*n-1
    g, gamma, u = internal_data()
    p.put("generators", g, "D")
    p.put("internal_rotation", u, "D")
    p.eq("traces", g.reshape(10, 16)@g.reshape(10, 16).conj().T,
         4*np.eye(10), "Dd")
    p.eq("symplectic", g@OMEGA, -OMEGA@g.swapaxes(1, 2), "DD")

    spin = np.diag([1., 1., -1., -1.])
    phi = np.diag([1., -1., -1., 1.])
    # Sp(4) completeness for generators of trace square four.
    # sum g h g = 2 Tr(h) I + 2 Omega h^T Omega^T.
    for name, h, eigenvalue in (
        ("adjoint", spin, 3), ("vector", phi, 2)
    ):
        contraction = 2*np.trace(h)*np.eye(4)+2*OMEGA@h.T@OMEGA.T
        p.eq(name, (20*h-2*contraction)/8, eigenvalue*h, "Dd")

    transformed = u@gamma@u.conj().T
    rot = (
        transformed.reshape(5, 16)@gamma.reshape(5, 16).conj().T
    ).real/4
    p.eq("omega", u@OMEGA@u.T, OMEGA, "Dd")
    p.eq("closed", transformed,
         (rot@gamma.reshape(5, 16)).reshape(5, 4, 4), "DD")
    p.eq("so5", rot@rot.T, np.eye(5))
    p.eq("proper", np.linalg.det(rot), 1.)

    v = np.arange(1., 6.)/math.sqrt(55)
    wedge = np.zeros((4, 4), complex)
    coords = np.array([
        1+v[0], 1-v[0], -v[1]+1j*v[2],
        v[1]+1j*v[2], v[3]-1j*v[4], v[3]+1j*v[4],
    ])/2
    slots = ((0, 3), (1, 2), (0, 1), (2, 3), (0, 2), (1, 3))
    for (i, j), value in zip(slots, coords):
        wedge[i, j], wedge[j, i] = value, -value
    projector = (np.eye(4)+sum(a*b for a, b in zip(v, gamma)))/2
    w = projector@OMEGA
    p.eq("wedge", np.array([w[i, j] for i, j in slots]), coords, "DD")
    p.eq("wedge_antisymmetric", wedge, -wedge.T, "DD")

    m = np.arange(n)-(n-1)/2
    mu = np.arange(d)-(n-1)
    z = np.diag(m)
    qv = 3*mu**2-n*(n-1)
    q = np.diag(qv)
    c = cg.reshape(n*n, d)
    p.eq("cg_gram", c.T@c, np.eye(d))
    p.eq("rank1", diagonal_casimir(m), 2*z, "Dd")
    p.eq("rank2", diagonal_casimir(qv), 6*q, "Dd")
    p.eq("pair_M", (m[:, None]+m[None, :]).reshape(-1, 1)*c,
         c*mu)

    signs = (
        np.repeat((-1.)**np.arange(n-1, -1, -1), 4)
        * np.tile([1., 1., -1., -1.], n)
    )
    ph = np.eye(4*n)[::-1]*signs
    p.put("particle_hole_matrix", ph, tol=0.)
    for tag, h in (("J", np.kron(z, spin)),
                   ("phi", np.kron(np.eye(n), phi))):
        p.eq("ph_"+tag, -ph_image(h.T, signs), -h)

    pair = np.stack([np.kron(x, OMEGA) for x in cg.transpose(2, 0, 1)])
    ps = (-1.)**np.arange(d)
    p.eq("ph_pair", -ph_image(pair, signs), -ps[:, None, None]*pair[::-1])
    p.eq("ph_quad", q[::-1, ::-1], q)

    for k, (alpha, beta) in enumerate(ANGLES):
        tag = "finite%d_" % k
        r = orbital_rotation(n, alpha, beta)
        rr = orbital_rotation(d, alpha, beta)
        p.put(tag+"orbital", r, "D")
        p.put(tag+"pair", rr, "D")
        p.eq(tag+"shell", np.linalg.det(r)**2, 1., "Dd")

        j = np.arange(1, n)
        edge = .5*math.sin(beta)*np.exp(-1j*alpha)*np.sqrt(j*(n-j))
        lower = np.diag(edge, -1)
        axis = math.cos(beta)*z+lower+lower.conj().T
        dipole = r@z@r.conj().T
        p.eq(tag+"J", dipole, axis, "DD")
        rotated_c = np.einsum("ia,jb,abt->ijt", r, r, cg).reshape(n*n, d)
        p.eq(tag+"intertwiner", rotated_c, c@rr, "DD")

        # Obtain the coupled axis by restriction of the two-spin sum.
        lifted_axis = np.kron(axis, np.eye(n))+np.kron(np.eye(n), axis)
        h = c.T@lifted_axis@c
        quad = rr@q@rr.conj().T
        p.eq(tag+"T", quad, 3*h@h-n*(n-1)*np.eye(d), "DD")
        current = np.kron(dipole, spin)
        p.eq(tag+"ph_J", -ph_image(current.T, signs), -current, "DD")
        p.eq(tag+"ph_T", ph_image(quad.T, ps), quad, "DD")


def charges(b, n):
    modes = [j for j in range(4*n) if b & (1 << j)]
    return (
        len(modes), sum(j % 4 < 2 for j in modes),
        sum(j % 2 == 0 for j in modes), sum(j//4 for j in modes),
    )


def conjugate(b, n):
    """State image and raw phase in the specified neutral convention."""
    remaining = (1 << (4*n))-1
    phase = 1
    for j in range(4*n):
        if b & (1 << j):
            target = 4*n-1-j
            phase *= (-1)**(
                target+n-1-j//4+int(j % 4 >= 2)
            )
            remaining -= 1 << target
    return remaining, phase


def probes():
    # Strings run from lowest to highest orbital, in hexadecimal.
    rows = ["6"*j+"9"*(12-j) for j in range(6)]
    rows.extend(s.ljust(12, "9") for s in (
        "3c", "5a", "35ac", "cc33", "55aa", "63c96", "39999999999c",
    ))
    primary = [int(s[::-1], 16) for s in rows]
    north = int("9"*12, 16)
    for a, b, c, d in (
        (0, 3, 1, 2), (2, 7, 3, 6),
        (5, 10, 7, 8), (8, 11, 9, 10),
    ):
        primary.append(
            north ^ (1 << (4*a)) ^ (1 << (4*b+3))
            ^ (1 << (4*c+1)) ^ (1 << (4*d+2))
        )
    return primary


def neutral_space(n):
    """Enumerate flavor-fixed tensor products and their Fock-order signs."""
    groups = []
    magnetic = {}
    for k in range(n+1):
        axes = [list(combinations(range(n), j)) for j in (k, n-k, n-k, k)]
        words, signs = [], []
        for occupied in product(*axes):
            modes = [
                4*a+f for f, block in enumerate(occupied) for a in block
            ]
            bits = sum(1 << i for i in modes)
            inversions = sum(a > b for a, b in combinations(modes, 2))
            require(bits not in magnetic)
            magnetic[bits] = sum(i//4 for i in modes)-n*(n-1)
            words.append(bits)
            signs.append((-1)**inversions)
        groups.append((axes, words, np.array(signs)))
    full = sorted(magnetic, key=lambda b: (magnetic[b] != 0, magnetic[b], b))
    m = np.array([magnetic[b] for b in full])
    return full, m, groups


def exterior_action(r, full, groups, v):
    """Four exterior powers, including both Fock reordering signs."""
    pos = {b: j for j, b in enumerate(full)}
    start = np.zeros((len(full), 4), complex)
    start[:len(v)] = v
    result = np.empty_like(start)
    minors = {}
    for axes, words, signs in groups:
        ids = np.array([pos[b] for b in words])
        shape = tuple(len(a) for a in axes)+(4,)
        tensor = (start[ids]*signs[:, None]).reshape(shape)
        for axis, subsets in enumerate(axes):
            degree = len(subsets[0])
            if degree not in minors:
                if degree == 0:
                    minors[degree] = np.ones((1, 1), complex)
                else:
                    minors[degree] = np.array([
                        [np.linalg.det(r[np.ix_(a, b)]) for b in subsets]
                        for a in subsets
                    ])
            tensor = np.moveaxis(
                np.tensordot(minors[degree], tensor, axes=(1, axis)),
                0, axis,
            )
        result[ids] = tensor.reshape(-1, 4)*signs[:, None]
    return result


def seed_rows(n, basis, cg):
    """Analytic S4 moments and independently signed singlet contractions."""
    @lru_cache(None)
    def shell(bits):
        masks = [(bits >> (4*i)) & 15 for i in range(n)]
        a, b, r, u = (masks.count(j) for j in (9, 6, 3, 5))
        k = r+u
        if (a+b+2*k != n or masks.count(12) != r
                or masks.count(10) != u):
            return 0., 0.
        # Exact beta integrals written as reciprocal binomial factors.
        average = (
            (-1)**r*6
            / ((n+3)*math.comb(n+2, a+k+1)*(k+1)*math.comb(k, r))
        )
        return average, 2*(a-b)*average

    terms = [[] for _ in range(2*n-1)]
    for i, j in combinations(range(4*n), 2):
        omega = OMEGA[i % 4, j % 4]
        if omega:
            t = i//4+j//4
            terms[t].append((
                (1 << i) | (1 << j),
                (1 << j)-(2 << i),
                omega*cg[i//4, j//4, t],
            ))

    def sign(b, interval):
        return (-1)**bin(b & interval).count("1")

    @lru_cache(None)
    def source_contraction(t, residual):
        total = 0.
        for mask, between, amplitude in terms[t]:
            if not residual & mask:
                total += (
                    amplitude*sign(residual, between)
                    * shell(residual | mask)[0]
                )
        return total

    result = []
    for bits in basis:
        a, phi = shell(bits)
        current = sum(
            (j//4-(n-1)/2)*(1 if j % 4 < 2 else -1)
            for j in range(4*n) if bits & (1 << j)
        )
        stress = 0.
        # On a two-per-orbital source the pair commutator vanishes.
        # The anticommutator consequently gives twice P^dagger P.
        for t, modes in enumerate(terms):
            q = 3*(t-n+1)**2-n*(n-1)
            for mask, between, amplitude in modes:
                if bits & mask == mask:
                    stress += (
                        q*amplitude*sign(bits, between)
                        * source_contraction(t, bits ^ mask)
                    )
        result.append([a, a*current, phi, stress/(n*(n-1))])
    return np.array(result)


def casimir_actions(n, basis, v):
    """First-quantized pair actions on antisymmetric orbital-major states.

    L2 uses its diagonal and both opposite orbital shifts.
    C2 uses the Sp(4) completeness tensor, without intermediate projection.
    """
    index = {b: j for j, b in enumerate(basis)}
    s = (n-1)/2
    l2 = np.zeros_like(v)
    c2 = 2*n*1.25*v.copy()
    singlets = [
        (i, j, OMEGA[i, j])
        for i, j in product(range(4), repeat=2) if OMEGA[i, j]
    ]
    for col, bits in enumerate(basis):
        w = v[col]
        if not np.any(w):
            continue
        occ = [j for j in range(4*n) if bits & (1 << j)]
        l2[col] += sum(
            s*(s+1)-(j//4-s)**2 for j in occ
        )*w
        for p, r in combinations(range(2*n), 2):
            i, j = occ[p], occ[r]
            a, f = divmod(i, 4)
            b, h = divmod(j, 4)
            rem = bits ^ (1 << i) ^ (1 << j)

            def add(target, x, y, coefficient):
                if x == y or rem & ((1 << x) | (1 << y)):
                    return
                lo, hi = sorted((x, y))
                inside = bin(rem & ((1 << hi)-(2 << lo))).count("1")
                phase = (-1)**(r-p-1+inside+int(x > y))
                row = index[rem | (1 << x) | (1 << y)]
                target[row] += coefficient*phase*w

            if a+1 < n and b:
                add(l2, i+4, j-4, math.sqrt(
                    (a+1)*(n-a-1)*b*(n-b)
                ))
            if a and b+1 < n:
                add(l2, i-4, j+4, math.sqrt(
                    a*(n-a)*(b+1)*(n-b-1)
                ))
            add(c2, 4*a+h, 4*b+f, .5)
            if OMEGA[f, h]:
                for x, y, omega in singlets:
                    add(c2, 4*a+x, 4*b+y, -.5*omega*OMEGA[f, h])
    return l2, c2


def small(p, n, basis, full, m, groups, seeds, indices, phases):
    count = sum(math.comb(n, k)**4 for k in range(n+1))
    p.exact("neutral_dimension", len(full), right=count)
    p.exact("neutral_unique", len(set(full)), right=count)
    p.put("rotation_basis", full, "q", 0.)
    p.put("rotation_m", m, "q", 0.)
    p.exact("M0", m[:len(basis)], "qd", np.zeros(len(basis)))
    p.exact("ph_columns", np.arange(len(basis)+1), "iq")
    p.exact("ph_indices", indices, "iq")
    p.exact("ph_signs", phases, "qd", np.ones(len(basis)))

    norm = np.sqrt(np.sum(seeds**2, axis=0))
    p.put("seed_norms", norm)
    vacuum = 6/((n+2)*(n+3))
    current = n*(n*n-1)/12
    p.eq("norms", norm[:3]**2, [
        vacuum, current*24*n/(5*(n+1)*(n+2)*(n+3)),
        4*n*(n+4)*vacuum/5,
    ])
    p.exact("nonzero", int(np.all(norm > MINIMUM)), right=1)
    v = seeds/np.where(norm > 0, norm, 1.)
    p.put("normalized", v)
    p.eq("orthogonal", v.T@v, np.eye(4))
    l2, c2 = casimir_actions(n, basis, v)
    image = np.empty_like(v)
    image[indices] = v*np.asarray(phases)[:, None]

    def columns(name, left, right, kinds):
        p.eq(name, left, right, kinds)
        p.eq(name+"_norm", np.linalg.norm(left-right, axis=0), np.zeros(4))

    columns("L2", l2, v*(ELL*(ELL+1)), "Dd")
    columns("C2", c2, v*CAS, "Dd")
    columns("particle_hole", image, v*RAW_PAR, "dd")
    mix = (v[:, 0]+v[:, 1])/math.sqrt(2)
    applied = (l2[:, 0]+l2[:, 1])/math.sqrt(2)
    p.eq("mixed", np.linalg.norm(applied-mix)**2, 1.)

    for k, angles in enumerate(ANGLES):
        rotated = exterior_action(orbital_rotation(n, *angles), full, groups, v)
        columns("rotation%d" % k, rotated, rotated, "DD")


def inventory(n):
    p = Plan()
    p.put("n", n, "q", 0.)
    p.put("seed", 4132120100+n, "q", 0.)
    p.put("sector_labels", np.stack((ELL, CAS, PAR)), "q", 0.)
    p.exact("channel_order", np.frombuffer(b"vac|J|phi|T", np.uint8), "BB")
    p.exact("pair_labels", [[0, 3], [1, 2]])
    p.exact("table_length", 2*n-1)
    cg = coupled_coefficients(n)
    p.put("cg", cg, tol=S)
    layout, coeff = [], []
    for t in range(2*n-1):
        for f, h in ((0, 3), (1, 2)):
            for a in range(n):
                b = t-a
                if 0 <= b < n:
                    layout.append([t, f, h, 1 << (4*a+f), 1 << (4*b+h)])
                    coeff.append(cg[a, b, t])
    p.exact("mode_layout", layout)
    p.eq("mode_cg", coeff, tol=S)
    representations(p, n, cg)

    if n == 12:
        primary = probes()
        partners = [conjugate(b, n)[0] for b in primary]
        basis = primary+partners
        p.exact("primary_count", len(primary), right=17)
        p.exact("distinct_probes", len(set(basis)), right=34)
        p.exact("parity_involution",
                [conjugate(b, n)[0] for b in partners], right=primary)
        defects = [
            sum(bin((b >> (4*i)) & 15).count("1") != 2 for i in range(n))
            for b in primary
        ]
        p.exact("shell_defects", defects, right=[0]*13+[4]*4)
    else:
        full, m, groups = neutral_space(n)
        basis = full[:int(np.count_nonzero(m == 0))]

    p.put("basis", basis, "q", 0.)
    p.exact("charges", [charges(b, n) for b in basis],
            right=np.tile([2*n, n, n, n*(n-1)], (len(basis), 1)))
    index = {b: i for i, b in enumerate(basis)}
    maps = [conjugate(b, n) for b in basis]
    indices = np.array([index[b] for b, phase in maps])
    phases = np.array([phase for b, phase in maps])
    require(np.array_equal(indices[indices], np.arange(len(basis))))
    require(np.all(phases == 1))
    seeds = seed_rows(n, basis, cg)
    p.eq("seeds", seeds, tol=S)

    if n == 12:
        maxima = np.max(np.abs(seeds[:17]), axis=0)
        displaced = np.max(np.abs(seeds[13:17, 3]))
        p.put("probe_maxima", maxima, tol=S)
        p.put("displaced_T_maximum", displaced, tol=S)
        p.exact("probes_nonzero", (maxima > MINIMUM).astype(int),
                right=np.ones(4, int))
        p.exact("displaced_nonzero", int(displaced > MINIMUM), right=1)
        for name in ("probe_parity", "independent_parity"):
            p.eq(name, seeds[17:], seeds[:17]*RAW_PAR, tol=S)
    else:
        small(p, n, basis, full, m, groups, seeds, indices, phases)

    expected = (45, 104) if n == 12 else (57, 130)
    require((len(p.tests), len(p.fields)) == expected)
    return p, basis, indices


def read_raw(path, plan):
    """Reject unexpected, duplicate, oversized or malformed NPY members."""
    data = {}
    with zipfile.ZipFile(path, "r") as archive:
        members = archive.infolist()
        require(len(members) == len(plan.fields))
        require({m.filename for m in members} == {
            key+".npy" for key in plan.fields
        })
        for member in members:
            name = member.filename[:-4]
            reference, dtype, _ = plan.fields[name]
            size = reference.size*dtype.itemsize
            require(size < member.file_size <= size+4096)
            require(not member.flag_bits & 1)
            with archive.open(member) as f:
                payload = f.read(size+4097)
                require(len(payload) == member.file_size and not f.read(1))
            stream = io.BytesIO(payload)
            require(np.lib.format.read_magic(stream) == (1, 0))
            shape, fortran, actual = np.lib.format.read_array_header_1_0(stream)
            require(shape == reference.shape and actual == dtype)
            require(not fortran and not actual.hasobject)
            require(len(payload)-stream.tell() == size)
            a = np.frombuffer(payload, dtype=dtype, offset=stream.tell()).reshape(shape)
            require(a.size and np.isfinite(a).all())
            data[name] = a
    return data


def unique_object(items):
    result = {}
    for key, value in items:
        require(key not in result)
        result[key] = value
    return result


def read_report(path, label, plan):
    require(path.stat().st_size <= 1024*1024)
    report = json.loads(path.read_bytes(), object_pairs_hook=unique_object)
    require(set(report) == {"schema", "job", "complete", "checks", "passed"})
    require(report["schema"] == "control/1" and report["job"] == label)
    require(type(report["complete"]) is bool and type(report["passed"]) is bool)
    require(type(report["checks"]) is dict)
    require(set(report["checks"]) == set(plan.tests))
    for item in report["checks"].values():
        require(set(item) == {"error", "tol", "passed"})
        require(type(item["passed"]) is bool)
        require(type(item["tol"]) is float and math.isfinite(item["tol"]))
        error = item["error"]
        require(error is None or (
            type(error) is float and math.isfinite(error) and error >= 0
        ))
    return report


def discrepancy(a, b):
    a, b = np.asarray(a), np.asarray(b)
    require(a.shape == b.shape and a.size)
    with np.errstate(all="ignore"):
        z = np.max(
            np.abs(a.astype(complex)-b)/(1+np.abs(b.astype(complex)))
        )
    return float(z) if np.isfinite(z) else None


def compare(a, b, tol):
    error = discrepancy(a, b)
    ok = error is not None and error <= tol
    if tol == 0:
        ok = ok and np.array_equal(a, b)
    return {"error": error, "tol": float(tol), "passed": bool(ok)}


def raw_guards(n, basis, indices, a):
    guards = {}

    def check(name, value, target, tol=T):
        require(name not in guards)
        guards[name] = compare(value, target, tol)

    v = a["seeds_lhs"]
    w = a["seeds_rhs"]
    check("seed_parity_left", v[indices], v*RAW_PAR, S)
    check("seed_parity_right", w[indices], w*RAW_PAR, S)
    g = a["generators"]
    u = a["internal_rotation"]
    check("unitary_internal", u.conj().T@u, np.eye(4))
    check("generator_hermiticity", g, g.conj().swapaxes(1, 2))
    check("stored_generator_gram", a["traces_lhs"],
          g.reshape(10, 16)@g.reshape(10, 16).conj().T)
    check("stored_omega", a["omega_lhs"], u@OMEGA@u.T)
    cg = a["cg"].reshape(n*n, 2*n-1)
    check("stored_cg_gram", a["cg_gram_lhs"], cg.T@cg)

    for k in range(2):
        prefix = "finite%d_" % k
        r, rr = a[prefix+"orbital"], a[prefix+"pair"]
        check(prefix+"unitary", r.conj().T@r, np.eye(n))
        check(prefix+"pair_unitary", rr.conj().T@rr, np.eye(2*n-1))
        check(prefix+"left_embedding", a[prefix+"intertwiner_lhs"],
              np.kron(r, r)@cg)
        check(prefix+"right_embedding", a[prefix+"intertwiner_rhs"], cg@rr)
        ph = a["particle_hole_matrix"]
        current = np.kron(a[prefix+"J_lhs"], np.diag([1., 1., -1., -1.]))
        quad = a[prefix+"T_lhs"]
        check(prefix+"current_image", a[prefix+"ph_J_lhs"],
              -ph@current.T@ph.T)
        check(prefix+"quad_image", a[prefix+"ph_T_lhs"],
              ph_image(quad.T, (-1.)**np.arange(2*n-1)))

    if n == 12:
        maxima = np.max(np.abs(v[:17]), axis=0)
        displaced = np.max(np.abs(v[13:17, 3]))
        check("raw_maxima", a["probe_maxima"], maxima, 0.)
        check("raw_displaced", a["displaced_T_maximum"], displaced, 0.)
        check("raw_nonzero", (maxima > MINIMUM).astype(int), np.ones(4), 0.)
        check("raw_displaced_nonzero", int(displaced > MINIMUM), 1, 0.)
        for name, seed in (("probe_parity", v), ("independent_parity", w)):
            check(name+"_left_link", a[name+"_lhs"], seed[17:], 0.)
            check(name+"_right_link", a[name+"_rhs"], seed[:17]*RAW_PAR, 0.)
        return guards

    norms = np.linalg.norm(v, axis=0)
    check("raw_seed_norms", a["seed_norms"], norms)
    check("raw_nonzero", int(np.all(norms > MINIMUM)), 1, 0.)
    check("raw_normalization", a["normalized"], v/np.where(norms > 0, norms, 1.))
    check("raw_norm_squares", a["norms_lhs"], a["seed_norms"][:3]**2, 0.)
    x = a["normalized"]
    check("raw_gram", a["orthogonal_lhs"], x.T@x)
    l2, c2 = casimir_actions(n, basis, x)
    check("raw_l2", a["L2_lhs"], l2)
    check("raw_c2", a["C2_lhs"], c2)
    check("raw_ph", a["particle_hole_lhs"], x[indices])

    for name in ("L2", "C2", "particle_hole", "rotation0", "rotation1"):
        residual = np.linalg.norm(a[name+"_lhs"]-a[name+"_rhs"], axis=0)
        check(name+"_residual_link", a[name+"_norm_lhs"], residual)
        check(name+"_column_bound", residual, np.zeros(4))

    mix = (x[:, 0]+x[:, 1])/math.sqrt(2)
    applied = (l2[:, 0]+l2[:, 1])/math.sqrt(2)
    check("mixed_fixed_center_link", a["mixed_lhs"],
          np.linalg.norm(applied-mix)**2)
    length = np.linalg.norm(mix)
    check("mixed_unit_length", length, 1.)
    if length > 0:
        mix = mix/length
        applied = applied/length
        mean = np.vdot(mix, applied)
        centered = np.linalg.norm(applied-mean*mix)
        check("mixed_mean", mean, 1.)
        check("mixed_centered_norm", centered, 1.)
    else:
        check("mixed_centered_norm", 0., 1.)
    for j in (0, 1):
        length = np.linalg.norm(x[:, j])
        if length > 0:
            y, z = x[:, j]/length, l2[:, j]/length
            residual = np.linalg.norm(z-np.vdot(y, z)*y)
            check("pure_centered_%d" % j, residual, 0.)
        else:
            check("pure_centered_%d" % j, 1., 0.)
    return guards


def run(label, source, out):
    """Write a sealed audit and raise after recording any failure."""
    out = Path(out)
    source = Path(source)
    if not out.is_dir() or any(out.iterdir()) or out.resolve() == source.resolve():
        raise ValueError("invalid independent audit destination")

    audit = {
        "schema": "sector-independent/1",
        "job": label if label in SIZES else None,
        "complete": False,
        "passed": False,
        "stage": "request",
        "checks": {},
        "operands": {},
        "guards": {},
        "limitations": [
            "mixed_vector_not_archived",
            "no_execution_provenance_from_operands_alone",
            "no_hamiltonian_or_spectrum_verification",
            "cs12_fixed_probes_and_representation_identities_only",
        ],
    }
    try:
        require(label in SIZES)
        n = SIZES[label]
        audit["stage"] = "independent_construction"
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            plan, basis, indices = inventory(n)
        audit["expected_checks"] = len(plan.tests)
        audit["expected_fields"] = len(plan.fields)

        audit["stage"] = "archive_structure"
        raw = read_raw(source/"raw.npz", plan)
        audit["stage"] = "operand_reconstruction"
        for key, (expected, dtype, tol) in plan.fields.items():
            audit["operands"][key] = compare(raw[key], expected, tol)

        audit["stage"] = "raw_comparisons"
        for name, tol in plan.tests.items():
            audit["checks"][name] = compare(
                raw[name+"_lhs"], raw[name+"_rhs"], tol
            )
        audit["stage"] = "independent_guards"
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            audit["guards"] = raw_guards(n, basis, indices, raw)

        audit["stage"] = "report_integrity"
        report = read_report(source/"audit.json", label, plan)
        raw_passed = all(item["passed"] for item in audit["checks"].values())
        for name, item in audit["checks"].items():
            claimed = report["checks"][name]
            # JSON round trips binary64 exactly in the pinned environment.
            item["reported_error_matches"] = claimed["error"] == item["error"]
            item["reported_tolerance_matches"] = claimed["tol"] == item["tol"]
            item["reported_pass_matches"] = claimed["passed"] is item["passed"]
        audit["reported_complete"] = report["complete"]
        audit["reported_passed"] = report["passed"]
        audit["raw_passed"] = raw_passed
        audit["summary_matches"] = report["passed"] is (
            report["complete"] and raw_passed
        )
        audit["report_consistent"] = all(
            item["reported_error_matches"]
            and item["reported_tolerance_matches"]
            and item["reported_pass_matches"]
            for item in audit["checks"].values()
        ) and audit["summary_matches"]
        audit["operands_passed"] = all(
            item["passed"] for item in audit["operands"].values()
        )
        audit["guards_passed"] = all(
            item["passed"] for item in audit["guards"].values()
        )
        audit["passed"] = bool(
            report["complete"] and report["passed"] and raw_passed
            and audit["report_consistent"]
            and audit["operands_passed"] and audit["guards_passed"]
        )
        audit["complete"] = True
        audit["stage"] = "finished"
    except Exception as exc:
        audit["exception_type"] = type(exc).__name__
        audit["passed"] = False
    finally:
        with (out/"audit.json").open("x", encoding="utf-8") as f:
            json.dump(audit, f, allow_nan=False, sort_keys=True)

    if not audit["passed"]:
        raise ArithmeticError("independent sector audit failed") from None
