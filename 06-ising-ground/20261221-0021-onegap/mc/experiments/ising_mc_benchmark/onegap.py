"""One coupling. Invoke only inside a sealed attempt on a compute node."""
import argparse
import json
from pathlib import Path

import numpy as np
import scipy

import ground
from physics import measure, projectors

H = 3.160
STEP = .8
KEEP = 512
# stream id, total beta, dt, discarded sweeps
STAGES = dict(pilot=(1, .5, .025, 64), warm=(2, .5, .025, 128),
              middle=(3, 1., .025, 128), long=(4, 2., .025, 128),
              fine=(5, 2., .0125, 128))


def odd_trial(d):
    q = np.repeat(d[None], 5, axis=0)
    for i in range(5):
        q[i, 2*i+1, i] *= -1
    return q, np.ones(5), np.full(5, -.5*np.log(5.))


def advance(frame, matrix):
    q, phase, logvol = frame
    q, r = np.linalg.qr(matrix@q)
    sign, logabs = np.linalg.slogdet(r)
    if not np.all(np.linalg.cond(r) <= 1e10):
        raise ArithmeticError('odd QR')
    return q, phase*sign, logvol+logabs


def scaled(frame):
    # Put each complex exterior coefficient into one occupied column.
    q, phase, logs = frame
    shift = logs.max()
    out = q.astype(complex)
    out[:, :, 0] *= (phase*np.exp(logs-shift))[:, None]
    return out, shift


def weight(left, right, matrix):
    a, b = left[0], right[0]
    cuts = a.conj().transpose(0, 2, 1)[:, None]@(matrix@b)[None]
    terms = np.linalg.det(cuts)
    z = terms.sum()
    if not abs(z) > 1e-11*np.abs(terms).sum():
        raise ArithmeticError('unresolved coherent sum')
    return z/abs(z), left[1]+right[1]+np.log(abs(z))


def insertion(left, right):
    l, r = scaled(left), scaled(right)
    phase, logw = weight(l, r, np.eye(10))
    field = -H*np.kron(np.eye(5), [[0., 1.], [1., 0.]])
    den, num = measure(l[0][None], r[0][None], field, projectors(5, 9.5, 2.),
                       np.ones((5, 1))).reshape(2)
    norm = np.exp(logw-l[1]-r[1])
    if not abs(den/norm-phase) < 1e-8:
        raise ArithmeticError('inconsistent midpoint')
    return phase, num/norm, logw


def odd_sweep(rng, path, layers, layer, start, record):
    reverse = rng.random() < .5
    order = range(len(path))
    if reverse:
        order = order[::-1]

    def orient(m):
        return m.conj().T if reverse else m

    stack = [start]
    for i in order[::-1]:
        stack.append(advance(stack[-1], orient(layers[i]).conj().T))
    front = start
    mid = len(path)//2
    accepted = 0
    for j, i in enumerate(order):
        stack.pop()
        x = np.sqrt(1-STEP**2)*path[i]+STEP*rng.standard_normal(path[i].shape)
        new = layer(x)
        l, r = scaled(stack[-1]), scaled(front)
        delta = weight(l, r, orient(new))[1]-weight(l, r, orient(layers[i]))[1]
        if np.log(rng.random()) < delta:
            path[i], layers[i] = x, new
            accepted += 1
        front = advance(front, orient(layers[i]))
        if j+1 == mid:
            half = front
    if record:
        tail = start
        for i in order[mid:][::-1]:
            tail = advance(tail, orient(layers[i]).conj().T)
        return accepted/len(path), insertion(half, tail) if reverse else insertion(tail, half)
    return accepted/len(path), None


def sweep(odd, rng, path, layers, model, record):
    d, layer, u, _ = model
    if odd:
        return odd_sweep(rng, path, layers, layer, odd_trial(d), record)
    rate, obs = ground.sweep(rng, path, layers, layer, d, STEP, record)
    if record:
        phase, logw, rho, _ = obs
        return rate, (phase, phase*ground.local(rho, u, H)[0], logw)
    return rate, None


def stats(rows, block):
    # ground.summary expects two ratios. Duplicate energy, retain just one.
    a = np.asarray(rows)
    s = ground.summary(a[:, [0, 1, 1, 2]], block)
    return dict(phase=s['value'][0], phase_se=s['se'][0],
                energy=s['value'][1], se=s['se'][1], bias=s['bias'][1],
                max_delete=s['max_delete'][1], ess=s['ess'][:3].tolist())


def run(stage, out):
    sid, beta, dt, warm = STAGES[stage]
    model = ground.model(2., H, dt)
    result = dict(stage=stage, beta=beta, dt=dt, warm=warm, keep=KEEP,
                  numpy=np.__version__, scipy=scipy.__version__)
    for odd, label in enumerate(('even', 'odd')):
        rng = np.random.Generator(np.random.PCG64([20261221, sid, odd]))
        path = rng.standard_normal((round(beta/dt), 2, 25))
        layers = list(map(model[1], path))
        rows = []
        with (out/(label+'.jsonl')).open('x') as f:
            for t in range(-warm, KEEP):
                rate, obs = sweep(odd, rng, path, layers, model, t >= 0)
                row = [t, rate]
                if obs is not None:
                    z, n, logw = obs
                    row.extend([z.real, z.imag, n.real, n.imag, logw])
                    rows.append(obs)
                print(json.dumps(row, allow_nan=False), file=f, flush=True)
        result[label] = dict(main=stats(rows, 32), short=stats(rows, 16),
                             first=stats(rows[:KEEP//2], 32),
                             last=stats(rows[KEEP//2:], 32))
    e, o = (result[k]['main'] for k in ('even', 'odd'))
    result.update(gap=o['energy']-e['energy'], gap_se=np.hypot(o['se'], e['se']))
    with (out/'summary.json').open('x') as f:
        print(json.dumps(result, allow_nan=False), file=f)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=STAGES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.mkdir()
    run(args.stage, args.output)
