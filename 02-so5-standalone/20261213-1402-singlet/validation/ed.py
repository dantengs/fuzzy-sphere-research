"""Deterministic projection and analytically Gaussian-averaged time steps at g=1."""
import numpy as np
from scipy.linalg import expm

from .fock import Z, bilinear, contact, generators, longitudinal, trial


def observables(n, T, H, phi, Q, evolve, a, b, length):
    # evolve(sector, duration, vector), with sector 1 after a spin-raising insertion.
    mid = evolve(0, length/2, T)
    norm = mid.conj() @ mid
    left = evolve(0, length-b, T)
    right = evolve(0, a, T)
    result = dict(energy=mid.conj() @ (H @ mid),
                  m2=np.linalg.norm(phi @ mid)**2/n**2)
    for i, (name, op) in enumerate((("phi_para", phi), ("phi_perp", Q))):
        result[name] = (op @ left).conj() @ evolve(i, b-a, op @ right)
    if max(abs((v/norm).imag) for v in result.values()) > 1e-11:
        raise ArithmeticError("unexpected imaginary part")
    return {k: float((v/norm).real) for k, v in result.items()}


def half_steps(n, counts, H):
    """Independent check of the centered density identity in each sector."""
    eye = np.eye(len(H))
    terms = []
    for c, k, A in generators(n, 1):
        B = sum(bilinear(n, counts, A, s, s) for s in (0, 1)).toarray()
        if c == 0:
            B -= 2*eye
        terms.append(k*(B @ B))
    error = float(np.max(abs(sum(terms)+2*(2*n-1)*eye-H)))
    return terms, error


def symmetric_step(terms, dt):
    product = np.eye(len(terms[0]))
    for term in terms:
        product = product @ expm(-dt/2*term)
    return product @ product.conj().T


def check(n):
    T = trial(n)
    phi = longitudinal(n, np.eye(n))
    Q = bilinear(n, (n, n), np.kron(np.eye(n), Z), 0, 1)
    sectors = [(n, n), (n+1, n-1)]
    H = [contact(n, counts, 1)[0].toarray() for counts in sectors]
    eigensystems = [np.linalg.eigh(h) for h in H]
    E0 = eigensystems[0][0][0]
    residuals = [float(np.max(abs(h @ v-v*w))) for h, (w, v) in zip(H, eigensystems)]

    def exact(i, duration, vector):
        w, v = eigensystems[i]
        return v @ (np.exp(-duration*(w-E0))*(v.T @ vector))

    def sample(f, a=.12, b=.20, length=.32):
        return observables(n, T, H[0], phi, Q, f, a, b, length)

    reference = sample(exact)
    report = dict(n=n, g=1, theta=.32, a=.12, b=.20, finite=reference,
                  ground_energy=float(E0), eigen_residuals=residuals)
    passed = max(residuals) < 1e-11
    if n == 3:
        # All four tiny cuts, then a separate fixed-distance, symmetric projection scan.
        report["pairs"] = [dict(a=a, b=b, **sample(exact, a, b))
                           for a, b in ((.08, .08), (.24, .24), (.08, .16), (.16, .24))]
        w, v = eigensystems[0]
        basis = v[:, abs(w-E0) < 1e-11]
        ground = basis @ (basis.T @ T)
        report["ground_overlap_sq"] = float(ground @ ground)
        limit = observables(n, ground, H[0], phi, Q, exact, 0, .08, .08)
        report["limit"] = limit
        rows = []
        for side in (.12, .5, 1., 2., 4., 8., 16.):
            actual = sample(exact, side, side+.08, 2*side+.08)
            rows.append(dict(side=side, values=actual,
                             errors={k: abs(x-limit[k]) for k, x in actual.items()}))
        report["projection"] = rows
        passed &= (report["ground_overlap_sq"] > 1e-10 and
                   max(rows[-1]["errors"].values()) < 1e-7 and
                   abs(report["pairs"][2]["phi_perp"]-report["pairs"][3]["phi_perp"]) < 1e-11)
    else:
        terms, errors = zip(*(half_steps(n, s, h) for s, h in zip(sectors, H)))
        report["centered_identity_errors"] = errors
        passed &= max(errors) < 1e-11
        rows = []
        for dt in (.04, .02, .01, .005):
            steps = [symmetric_step(t, dt) for t in terms]

            def discrete(i, duration, vector):
                count = round(duration/dt)
                if abs(count*dt-duration) > 1e-14:
                    raise ValueError("off-grid time")
                return np.linalg.matrix_power(steps[i], count) @ vector

            values = sample(discrete)
            error = {k: abs(x-reference[k]) for k, x in values.items()}
            row = dict(dt=dt, values=values, errors=error)
            if rows:
                orders = {k: float(np.log2(rows[-1]["errors"][k]/e)) for k, e in error.items()}
                row["orders"] = orders
                if len(rows) >= 2:
                    passed &= all(1.9 < p < 2.1 for p in orders.values())
            rows.append(row)
        report["time_step"] = rows
    return dict(report, passed=bool(passed))
