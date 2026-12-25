"""Recompute the tiny trajectory with dense exponentials, determinants and Fock insertions."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from math import exp, log, sqrt

import numpy as np
from scipy.linalg import block_diag, expm

from .fock import I, X, Y, Z, bilinear, contact, generators, longitudinal, occ, projected, remove, trial


def layers(n, g, dt, fields):
    factors = list(generators(n, g))
    if fields.shape[1] != 2*len(factors):
        raise ValueError("field width")
    result = np.broadcast_to(np.eye(2*n), (len(fields), 2*n, 2*n))
    for x, (_, k, A) in zip(fields.T, factors + factors[::-1]):
        eig, v = np.linalg.eigh(A)
        power = np.exp(np.outer(x, eig)*(1j if k > 0 else 1)*sqrt(abs(k)*dt))
        result = result @ ((v*power[:, None, :]) @ v.conj().T)
    return result


def segment(path, a, b):
    U = np.eye(path.shape[-1])
    for layer in path[a:b]:
        U = layer @ U
    return U


def bridges(n, theta):
    axes = [[], []]
    for j in range(n):
        psi = (2*j+1)*np.pi/n
        c, s = np.cos(psi), np.sin(psi)
        axes[0].append(c*X+s*Y)
        axes[1].append((-s*X+c*Y+Z)/sqrt(2))
    return [np.eye(2*n)] + [expm(1j*theta/sqrt(n)*block_diag(*a)) for a in axes]


def trajectory(cfg):
    """No recorded fields, weights, decisions or step sizes enter this calculation."""
    n, L = cfg["n"], cfg["slices"]
    width = 8*n*(2*n-1)
    key = "dqcp-v2-pcn-v1\0{root_seed}\0{task_id}\0{chain_id}".format(**cfg)
    seed = np.frombuffer(sha256(key.encode()).digest(), "<u4")
    rng = np.random.Generator(np.random.PCG64(seed))
    u = bridges(n, cfg["bridge_theta0"])

    def propagate(x):
        return layers(n, cfg["g"], cfg["dt"], x)

    def weight(path):
        left = segment(path, L//2, L)[::2]
        right = segment(path, 0, L//2)[:, ::2]
        w = abs(np.linalg.det(left @ np.stack(u) @ right))**2
        total = w[0]+cfg["bridge_weight"]*(w[1]+w[2])/2
        return log(total), w[0]/total

    x = rng.standard_normal((L, width))
    path = propagate(x)
    out = defaultdict(list, initial_fields=x.copy(), initial_layers=path.copy())
    current, fraction = weight(path)
    h, c = cfg["step"], cfg["collective_step"]
    for i in range(cfg["warmup"]+3*cfg["block_length"]*cfg["measure_every"]):
        eta, logs = [], []
        for _ in range(L):
            eta.append(rng.standard_normal(width))
            logs.append(log(rng.random()))
        y = sqrt(1-h*h)*x+h*np.array(eta)
        proposed = propagate(y)
        mask = []
        for j, logu in enumerate(logs):
            old = path[j].copy()
            path[j] = proposed[j]
            value, r = weight(path)
            mask.append(logu < value-current)
            if mask[-1]:
                x[j], current, fraction = y[j], value, r
            else:
                path[j] = old
        z = x.sum(axis=0)/sqrt(L)
        y = x+(sqrt(1-c*c)*z+c*rng.standard_normal(width)-z)/sqrt(L)
        proposed = propagate(y)
        value, r = weight(proposed)
        jumped = log(rng.random()) < value-current
        if jumped:
            x, path, current, fraction = y, proposed, value, r
        if i < cfg["warmup"]:
            def adapt(step, deviation):
                return 1/(1+exp(-log(step/(1-step))-(i+10)**(-.6)*deviation))
            h = adapt(h, np.mean(mask)-cfg["target"])
            c = min(.92, max(.03, adapt(c, jumped-.40)))
        for name, val in dict(accepted=mask, collective_accept=jumped, target=current,
                              reweight=fraction, slice_steps=h, collective_step=c).items():
            out[name].append(val)
        count = i+1-cfg["warmup"]
        if count > 0 and count % cfg["measure_every"] == 0:
            out["layers"].append(path.copy())
            out["weight"].append(fraction)
    out["fields"] = x
    return {k: np.asarray(v) for k, v in out.items()}


def exterior(B, k):
    indices = np.array(occ(len(B), k))
    return np.linalg.det(B[indices[:, None, :, None], indices[None, :, None, :]])


@lru_cache(None)
def probes(n, g):
    H, singlets = contact(n, (n, n), g)
    upward, current, phi = [], [], []
    for ell, m, y in projected(n):
        y = np.where(abs(y.real) > 1e-13, y.real, 0)
        upward.append(bilinear(n, (n, n), np.kron(y, Z), 0, 1))
        if ell:
            current.append(bilinear(n, (n, n), np.kron(y, I), 0, 1))
        phi.append(longitudinal(n, y))
    twice = bilinear(n, (n+1, n-1), np.kron(np.eye(n), Z), 0, 1)
    groups = [(1, upward+current), (0, [phi[0]]), (2, [twice @ a for a in upward[:4]])]
    return H, singlets, phi, groups


def measure(cfg, path):
    """Six-particle transition amplitudes using exterior powers of the segment maps."""
    n, L = cfg["n"], len(path)
    H, singlets, phi, groups = probes(n, cfg["g"])
    T = trial(n)

    @lru_cache(None)
    def evolution(a, b, up=0, down=0):
        B = segment(path, a, b)
        return np.kron(exterior(B, n+up), exterior(B, n+down))

    cuts = sorted({t for pair in cfg["pairs"] for t in pair})
    left = {t: T @ evolution(t, L) for t in cuts}
    right = {t: evolution(0, t) @ T for t in cuts}
    den = T @ evolution(0, L) @ T
    m = L//2
    energy = left[m] @ (H @ right[m])/den
    structure = [sum((p @ left[m].conj()).conj() @ (p @ right[m])
                     for p in phi[l*l:(l+1)**2]) / (den*(2*l+1)*n*n) for l in range(3)]
    one = np.zeros((len(cuts), 8), complex)
    one[:, 5] = [left[t] @ (phi[0] @ right[t])/den for t in cuts]
    singlet_one = [[left[t] @ (op @ right[t])/den for op in singlets] for t in cuts]
    annih = [remove(n, (n, n), 0, i)[1] for i in range(2*n)]
    create = [remove(n, (n+1, n), 0, i)[1].T for i in range(2*n)]

    def insert(a, b, ops, up=0, down=0):
        late = np.stack([(op @ left[b].conj()).conj() for op in ops])
        early = np.stack([op @ right[a] for op in ops])
        return late @ evolution(a, b, up, down) @ early.T / den

    greens, two, components, spin = [], [], [], []
    for a, b in cfg["pairs"]:
        greens.append([insert(b, b, annih, -1).T, insert(a, a, annih, -1).T,
                       insert(a, b, create, 1), insert(a, b, annih, -1).T])
        two.append(insert(a, b, singlets))
        row = np.concatenate([insert(a, b, ops, k, -k).diagonal() for k, ops in groups])
        components.append(row)
        spin.append([np.mean(v) for v in np.split(row, [1, 4, 9, 12, 17, 18, 19])])
    evolution.cache_clear()
    return dict(energy=energy, m2=structure[0], structure=structure, greens=greens,
                spin_one=one, spin=spin, components=components,
                singlet_one=singlet_one, singlet_two=two)
