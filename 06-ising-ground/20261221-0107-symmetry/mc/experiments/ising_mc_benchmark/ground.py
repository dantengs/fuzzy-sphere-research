"""Single-determinant layer PQMC. All paths ordered from ket to bra."""
import argparse
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm
from physics import channels, projectors
from estimates import jackknife

N = 5
BETAS = (.5, 1., 2., 4.)
DTS = (.025, .0125)
KEEP = 131072
WARM = (512, 2048)


def model(v1, h, dt):
    pairs = projectors(N, 9.5, v1)
    u = np.einsum('rab,rij->abij', pairs, pairs)
    a, b, scalar = channels(pairs)
    trial = np.repeat(np.eye(N), 2, axis=0)/np.sqrt(2.)
    t = h*dt/2
    f = np.kron(np.eye(N), [[np.cosh(t), np.sinh(t)], [np.sinh(t), np.cosh(t)]])

    def layer(x):
        z = np.sqrt(dt/2)*(x[0]+1j*x[1])
        z[0] = z[0].real  # integrate commuting imaginary identity exactly
        v = np.zeros((2*N, 2*N), complex)
        v[::2, ::2] = np.einsum('r,rij->ij', z, a)
        v[1::2, 1::2] = -np.einsum('r,rij->ij', z.conj(), b)
        return f@expm(v)@f
    return trial, layer, u, scalar


def advance(frame, matrix):
    q, phase, logvol = frame
    q, r = np.linalg.qr(matrix@q)
    sign, logabs = np.linalg.slogdet(r)
    if not np.linalg.cond(r) <= 1e10:
        raise ArithmeticError('unstable QR')
    return q, phase*sign, logvol+logabs


def overlap(left, right):
    s = left[0].conj().T@right[0]
    phase, logabs = np.linalg.slogdet(s)
    if not np.linalg.cond(s) <= 1e10:
        raise ArithmeticError('unresolved overlap')
    return left[1].conjugate()*right[1]*phase, left[2]+right[2]+logabs, s


def local(rho, u, h):
    # rho[i,a] = <c†_a c_i>
    uu, ud = rho[::2, ::2], rho[::2, 1::2]
    du, dd = rho[1::2, ::2], rho[1::2, 1::2]
    x = np.trace(ud+du)
    energy = (np.einsum('abij,ia,jb', u, uu, dd)
              -np.einsum('abij,ib,ja', u, ud, du)-h*x)
    return energy, x/len(uu)


def sweep(rng, path, layers, layer, trial, step, measure):
    # Randomize direction. Reversal conjugates D, preserving its modulus.
    reverse = rng.random() < .5
    order = range(len(path))
    if reverse:
        order = order[::-1]
    def oriented(m):
        return m.conj().T if reverse else m

    start = (trial, 1., 0.)
    back = [start]
    for i in order[::-1]:
        back.append(advance(back[-1], oriented(layers[i]).conj().T))
    right = start
    accepted = 0
    mid = len(path)//2
    for j, i in enumerate(order):
        back.pop()
        proposal = np.sqrt(1-step**2)*path[i]+step*rng.standard_normal(path[i].shape)
        new = layer(proposal)
        # Exterior QR factors cancel at this common cut.
        l = back[-1][0].conj().T
        r = right[0]
        oldcut, newcut = l@oriented(layers[i])@r, l@oriented(new)@r
        if not (np.linalg.cond(oldcut) <= 1e10 and np.linalg.cond(newcut) <= 1e10):
            raise ArithmeticError('unstable slice determinant')
        oldlog = np.linalg.slogdet(oldcut)[1]
        newlog = np.linalg.slogdet(newcut)[1]
        if not np.isfinite(oldlog) or not np.isfinite(newlog):
            raise ArithmeticError('unresolved slice determinant')
        if np.log(rng.random()) < newlog-oldlog:
            path[i], layers[i] = proposal, new
            accepted += 1
        right = advance(right, oriented(layers[i]))
        if j+1 == mid:
            half = right
    rate = accepted/len(path)
    if not measure:
        return rate, None
    left = start
    for i in order[mid:][::-1]:
        left = advance(left, oriented(layers[i]).conj().T)
    left, right = (half, left) if reverse else (left, half)
    phase, logabs, s = overlap(left, right)
    rho = right[0]@np.linalg.solve(s, left[0].conj().T)
    return rate, (phase, logabs, rho, np.linalg.cond(s))


def ratios(m):
    den = m[..., :1].real
    with np.errstate(divide='ignore', invalid='ignore'):
        return np.concatenate((den, m[..., 1:].real/np.where(den>0, den, np.nan)), axis=-1)


def summary(samples, block):
    z = samples[:, :3]
    blocks = z.reshape(-1, block, 3).mean(1)
    n = len(blocks)
    m = blocks.mean(0)
    v = ratios(m)
    deleted = ratios((n*m-blocks)/(n-1))
    result = jackknife(v, deleted)
    result['max_delete'] = abs(deleted-v).max(0)
    # Initial positive pairs for a random-direction reversible sweep.
    x = np.column_stack((samples[:, 3].real, z.real))
    x[:, 2:] -= x[:, 1:2]*v[1:]
    x -= x.mean(0)
    fft = np.fft.rfft(x, n=2*len(x), axis=0)
    ac = np.fft.irfft(abs(fft)**2, axis=0)[:len(x)//4]
    with np.errstate(invalid='ignore'):
        ac /= ac[0].copy()
    pairs = ac[::2]+ac[1::2]
    use = np.logical_and.accumulate(pairs>0, axis=0)
    g = np.maximum(1., 2*np.where(use, pairs, 0).sum(0)-1)
    g[use[-1] | ~np.isfinite(ac[0])] = np.inf
    result.update(g=g, ess=len(x)/g)
    return result


def run(task, out, source):
    group, c = divmod(task, 4)
    group, d = divmod(group, 2)
    p, b = divmod(group, 4)
    v1, h = (1.8, 2., 2.2)[p%3], (2.844, 3.160, 3.476)[p//3]
    beta, dt = BETAS[b], DTS[d]
    seed = [2026123001, N, p, b, d, c]
    warm, hot = WARM[c//2], bool(c%2)
    meta = dict(version="ground-statistics-r2", source=source, task=task, p=p, N=N, V0=9.5, V1=v1, h=h,
                beta=beta, theta=beta/2, dt=dt, warm=warm, hot=hot, seed=seed,
                keep=KEEP, numpy=np.__version__, scipy=scipy.__version__,
                columns=['phase','phase_E','phase_x','logmod','condition','acceptance'])
    out.mkdir(parents=True, exist_ok=True)
    rows, arrays = [], {}
    try:
        trial, layer, u, scalar = model(v1, h, dt)
        rng = np.random.Generator(np.random.PCG64(seed))
        shape = (round(beta/dt), 2, N*N)
        path = rng.standard_normal(shape) if hot else np.zeros(shape)
        layers = [layer(x) for x in path]
        for i in range(warm+KEEP):
            meta['sweep'] = i
            rate, obs = sweep(rng, path, layers, layer, trial, .8, i>=warm)
            if obs is not None:
                phase, logmod, rho, cond = obs
                e, x = local(rho, u, h)
                row = (phase, phase*e, phase*x, logmod-beta*scalar*N/4, cond, rate)
                if not np.isfinite(row).all():
                    raise ArithmeticError('nonfinite measurement')
                rows.append(row)
        z = np.asarray(rows)
        for name, part in [('first', z[:KEEP//2]), ('second', z[KEEP//2:]), ('full', z)]:
            for block in (128, 256):
                for key, value in summary(part, block).items():
                    arrays[f'{name}_{block}_{key}'] = value
    except Exception as exc:
        meta['failure'] = type(exc).__name__+': '+str(exc)[:160]
    with (out/f't{task:03}.npz').open('xb') as f:
        np.savez(f, samples=np.asarray(rows).reshape(-1, 6), **arrays)
    with (out/f't{task:03}.json').open('x') as f:
        json.dump(meta, f, indent=2)
    if 'failure' in meta:
        raise SystemExit(1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('task', type=int, choices=range(288), metavar='TASK')
    parser.add_argument('out', type=Path)
    parser.add_argument('--source', required=True)
    args = parser.parse_args()
    run(args.task, args.out, args.source)
