"""Parity-projected one-gap PQMC. Sealed compute-node execution only."""
import argparse
import json
from pathlib import Path

import numpy as np
import scipy

import ground
import onegap as base
from physics import measure, projectors

F = np.kron(np.eye(5), [[0., 1.], [1., 0.]])
FIELD = -base.H*F
PAIRS = projectors(5, 9.5, 2.)
GLOBAL_STEP = .5


def trial(d, odd):
    if odd:
        return base.odd_trial(d)
    return d[None], np.ones(1), np.zeros(1)


def project(frame, parity):
    """Apply (1 + parity*F)/2 to the many-body exterior sum."""
    q, phase, logs = frame
    return (np.concatenate((q, F@q)),
            np.concatenate((phase, parity*phase)),
            np.tile(logs, 2)-np.log(2.))


def cut(left, right, matrix):
    """Coherent determinant sum, with common exterior scales restored."""
    return base.weight(left, right, matrix)


def midpoint(layers, start):
    mid = len(layers)//2
    left = right = start
    for m in layers[:mid]:
        right = base.advance(right, m)
    for m in layers[mid:][::-1]:
        left = base.advance(left, m.conj().T)
    return left, right


def path_weight(layers, start, parity):
    left, right = midpoint(layers, start)
    return cut(base.scaled(left), base.scaled(project(right, parity)),
               np.eye(10))


def insertion(left, right, parity):
    """One projected observable using two coherent SVD contractions."""
    l, r = base.scaled(left), base.scaled(right)
    phase, logw = cut(l, base.scaled(project(right, parity)), np.eye(10))
    q = np.ones((len(r[0]), 1))
    # Keep both contractions on the same exterior scale.
    a = np.stack((l[0], l[0]))
    b = np.stack((r[0], F@r[0]))
    raw = measure(a, b, FIELD, PAIRS, q).reshape(2, 2)
    den, num = (raw[0]+parity*raw[1])/2
    norm = np.exp(logw-l[1]-r[1])
    if not (np.isfinite(norm) and norm > 0):
        raise ArithmeticError('unresolved projected normalization')
    if not abs(den/norm-phase) < 1e-8:
        raise ArithmeticError('inconsistent projected midpoint')
    if not np.isfinite(num):
        raise ArithmeticError('nonfinite projected insertion')
    return phase, num/norm, logw


def local_sweep(rng, path, layers, layer, start, parity):
    """Random-direction cached sweep with one parity cut per weight."""
    reverse = rng.random() < .5
    order = range(len(path))
    if reverse:
        order = order[::-1]

    def orient(m):
        return m.conj().T if reverse else m

    mid = len(path)//2
    stack = [start]
    for j in range(len(path)-1, -1, -1):
        back = base.advance(stack[-1], orient(layers[order[j]]).conj().T)
        if j == mid:
            back = project(back, parity)
        stack.append(back)

    front = start
    accepted = 0
    for j, i in enumerate(order):
        stack.pop()
        x = (np.sqrt(1-base.STEP**2)*path[i]
             +base.STEP*rng.standard_normal(path[i].shape))
        new = layer(x)
        l, r = base.scaled(stack[-1]), base.scaled(front)
        oldlog = cut(l, r, orient(layers[i]))[1]
        newlog = cut(l, r, orient(new))[1]
        if not (np.isfinite(oldlog) and np.isfinite(newlog)):
            raise ArithmeticError('nonfinite local weight')
        if np.log(rng.random()) < newlog-oldlog:
            path[i], layers[i] = x, new
            accepted += 1
        front = base.advance(front, orient(layers[i]))
        if j+1 == mid:
            front = project(front, parity)
    return accepted/len(path)


def modes(length):
    t = np.arange(length)+.5
    return np.column_stack((np.ones(length)/np.sqrt(length),
                            np.sqrt(2./length)*np.cos(np.pi*t/length)))


def low_proposal(path, basis, noise):
    """pCN on two orthonormal time modes of every active real coordinate."""
    x = path.reshape(len(path), -1)
    coeff = basis.T@x
    delta = (np.sqrt(1-GLOBAL_STEP**2)-1)*coeff + GLOBAL_STEP*noise
    # ground.model integrates the imaginary identity channel analytically.
    delta[:, 25] = 0.
    return (x+basis@delta).reshape(path.shape)


def global_move(rng, path, layers, layer, start, parity, basis):
    noise = rng.standard_normal((2, 50))
    proposal = low_proposal(path, basis, noise)
    candidate = list(map(layer, proposal))
    oldlog = path_weight(layers, start, parity)[1]
    newlog = path_weight(candidate, start, parity)[1]
    if not (np.isfinite(oldlog) and np.isfinite(newlog)):
        raise ArithmeticError('nonfinite global weight')
    accepted = bool(np.log(rng.random()) < newlog-oldlog)
    if accepted:
        path[:] = proposal
        layers[:] = candidate
    return accepted


def sweep(rng, path, layers, layer, start, parity, basis, record):
    """Symmetric mixture of the two scan compositions."""
    global_first = bool(rng.random() < .5)
    if global_first:
        moved = global_move(rng, path, layers, layer, start, parity, basis)
    rate = local_sweep(rng, path, layers, layer, start, parity)
    if not global_first:
        moved = global_move(rng, path, layers, layer, start, parity, basis)
    obs = None
    if record:
        left, right = midpoint(layers, start)
        obs = insertion(left, right, parity)
    return rate, moved, global_first, obs


def run(stage, out):
    sid, beta, dt, warm = base.STAGES[stage]
    d, layer, _, _ = ground.model(2., base.H, dt)
    length = round(beta/dt)
    if length % 2 or not np.isclose(length*dt, beta):
        raise ValueError('invalid projection length')
    basis = modes(length)
    result = dict(stage=stage, beta=beta, dt=dt, warm=warm, keep=base.KEEP,
                  numpy=np.__version__, scipy=scipy.__version__)
    for odd, label in enumerate(('even', 'odd')):
        rng = np.random.Generator(np.random.PCG64([20261221, 100+sid, odd]))
        path = rng.standard_normal((length, 2, 25))
        layers = list(map(layer, path))
        start = trial(d, odd)
        parity = 1-2*odd
        rows = []
        with (out/(label+'.jsonl')).open('x') as f, \
             (out/(label+'_updates.jsonl')).open('x') as diag:
            for t in range(-warm, base.KEEP):
                rate, moved, first, obs = sweep(
                    rng, path, layers, layer, start, parity, basis, t >= 0)
                row = [t, rate]
                if obs is not None:
                    z, n, logw = obs
                    row.extend([z.real, z.imag, n.real, n.imag, logw])
                    rows.append(obs)
                print(json.dumps(row, allow_nan=False), file=f, flush=True)
                print(json.dumps([t, moved, first], allow_nan=False),
                      file=diag, flush=True)
        half = base.KEEP//2
        result[label] = dict(main=base.stats(rows, 32),
                             short=base.stats(rows, 16),
                             first=base.stats(rows[:half], 32),
                             last=base.stats(rows[half:], 32))
    e, o = (result[k]['main'] for k in ('even', 'odd'))
    result.update(gap=o['energy']-e['energy'],
                  gap_se=np.hypot(o['se'], e['se']))
    with (out/'summary.json').open('x') as f:
        print(json.dumps(result, allow_nan=False), file=f)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=base.STAGES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.mkdir()
    run(args.stage, args.output)
