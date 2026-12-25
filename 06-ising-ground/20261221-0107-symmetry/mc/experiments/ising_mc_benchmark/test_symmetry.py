"""Independent small signed-basis checks. Compute-node validation only."""
import unittest

import numpy as np

import symmetry as mc
from physics import channels, projectors
from test_onegap import BASIS, assembled, close, direct_trial, ket


def product(seq):
    m = np.eye(10)
    for a in seq:
        m = a@m
    return m


def exchange_matrix():
    """Fock exchange including the sign of reordering occupied modes."""
    dest = {tuple(b): i for i, b in enumerate(BASIS)}
    f = np.zeros((len(BASIS), len(BASIS)))
    for j, b in enumerate(BASIS):
        swapped = [int(i)^1 for i in b]
        inversions = sum(a > b for k, a in enumerate(swapped)
                         for b in swapped[k+1:])
        f[dest[tuple(sorted(swapped))], j] = (-1)**inversions
    return f


def channel_signs():
    a, b, _ = channels(projectors(5, 9.5, 2.))
    signs = np.ones(len(a))
    for i, (u, v) in enumerate(zip(a, b)):
        if np.vdot(u, v).real < 0:
            signs[i] = -1.
        close(v, signs[i]*u)
    return signs


def exchange_fields(path, signs):
    out = path.copy()
    out[..., 0, :] *= -signs
    out[..., 1, :] *= signs
    return out


def direct_halves(layers, terms):
    mid = len(layers)//2

    def state(m):
        return sum(ket(m@a) for a in terms)/np.sqrt(len(terms))

    return (state(product(layers[mid:]).conj().T),
            state(product(layers[:mid])))


def direct_values(layers, terms, f, h, parity):
    l, r = direct_halves(layers, terms)
    projected = (r+parity*(f@r))/2
    return np.vdot(l, projected), np.vdot(l, h@projected)


def direct_logweight(layers, terms, f, parity):
    l, r = direct_halves(layers, terms)
    return np.log(abs(np.vdot(l, (r+parity*(f@r))/2)))


def independent_proposal(path, noise):
    """Construct the two-mode proposal directly in time coordinates."""
    length = len(path)
    t = np.arange(length)
    u = np.ones(length)/np.sqrt(length)
    v = np.cos(np.pi*(t+.5)/length)*np.sqrt(2./length)
    projector = np.outer(u, u)+np.outer(v, v)
    x = path.reshape(length, 50)
    perturb = np.outer(u, noise[0])+np.outer(v, noise[1])
    proposal = x+(np.sqrt(.75)-1)*(projector@x)+.5*perturb
    proposal[:, 25] = x[:, 25]
    return proposal.reshape(path.shape)


class Symmetry(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h = assembled()
        cls.f = exchange_matrix()
        cls.signs = channel_signs()

    def test_exchange_and_modes(self):
        close(self.f.T@self.f, np.eye(len(self.f)))
        close(self.f@self.h, self.h@self.f)
        rng = np.random.default_rng(9401)
        for dt in (.025, .0125):
            layer = mc.ground.model(2., mc.base.H, dt)[1]
            x = rng.standard_normal((20, 2, 25))
            reflected = exchange_fields(x, self.signs)
            close(exchange_fields(reflected, self.signs), x)
            close(np.sum(reflected**2), np.sum(x**2))
            for a, b in zip(x, reflected):
                close(layer(b), mc.F@layer(a)@mc.F)
            changed = x[0].copy()
            changed[1, 0] += 1.
            close(layer(changed), layer(x[0]))
            basis = mc.modes(len(x))
            close(basis.T@basis, np.eye(2))
            noise = rng.standard_normal((2, 50))
            proposed = mc.low_proposal(x, basis, noise)
            close(proposed, independent_proposal(x, noise))
            close(proposed[:, 1, 0], x[:, 1, 0])
            delta = (proposed-x).reshape(len(x), -1)
            close(delta, basis@(basis.T@delta))

            # Check the pCN Gaussian detailed-balance exponent.
            active = np.arange(50) != 25
            a = (basis.T@x.reshape(len(x), -1))[:, active]
            b = (basis.T@proposed.reshape(len(x), -1))[:, active]
            c = np.sqrt(.75)
            forward = np.sum(a*a)+np.sum((b-c*a)**2)/.25
            backward = np.sum(b*b)+np.sum((a-c*b)**2)/.25
            close(forward, backward)

    def test_projected_path(self):
        d, layer = mc.ground.model(2., mc.base.H, .025)[:2]
        x = np.random.default_rng(9402).standard_normal((20, 2, 25))
        layers = list(map(layer, x))
        changed = x.copy()
        changed[:10] = exchange_fields(x[:10], self.signs)
        reflected = list(map(layer, changed))
        for odd in (0, 1):
            p = 1-2*odd
            start = mc.trial(d, odd)
            terms = direct_trial(d, odd)
            t = sum(ket(a) for a in terms)/np.sqrt(len(terms))
            close(self.f@t, p*t)
            l, r = direct_halves(layers, terms)
            w0, k0 = np.vdot(l, r), np.vdot(l, self.h@r)
            wf = np.vdot(l, self.f@r)
            kf = np.vdot(l, self.h@(self.f@r))
            lr, rr = direct_halves(reflected, terms)
            close(np.vdot(lr, rr), p*wf)
            close(np.vdot(lr, self.h@rr), p*kf)
            w, k = direct_values(layers, terms, self.f, self.h, p)
            close(w, (w0+p*wf)/2)
            close(k, (k0+p*kf)/2)
            wr, kr = direct_values(reflected, terms, self.f, self.h, p)
            close(wr, w)
            close(kr, k)

            left, right = mc.midpoint(layers, start)
            ls, rs = mc.base.scaled(left), mc.base.scaled(right)
            for matrix, exact in ((np.eye(10), w0), (mc.F, wf)):
                phase, logw = mc.cut(ls, rs, matrix)
                close(phase*np.exp(logw), exact)
            phase, logw = mc.path_weight(layers, start, p)
            close(phase*np.exp(logw), w)
            close(mc.insertion(left, right, p),
                  [w/abs(w), k/abs(w), np.log(abs(w))])

            # At identity, crossed determinants can be singular.
            close(mc.insertion(start, start, p),
                  [1., np.vdot(t, self.h@t), 0.])
            with self.assertRaises(ArithmeticError):
                mc.path_weight([np.eye(10)]*20, start, -p)

    def test_replay(self):
        d, layer = mc.ground.model(2., mc.base.H, .025)[:2]
        initial = np.random.default_rng(9403).standard_normal((20, 2, 25))
        for odd in (0, 1):
            p = 1-2*odd
            terms = direct_trial(d, odd)
            start = mc.trial(d, odd)
            for first in (False, True):
                for reverse in (False, True):
                    # Synthetic RNG-prefix selection covers control flow only.
                    seed = 9404
                    while True:
                        probe = np.random.default_rng(seed)
                        order = probe.random() < .5
                        if order:
                            probe.standard_normal((2, 50))
                            probe.random()
                        direction = probe.random() < .5
                        if order == first and direction == reverse:
                            break
                        seed += 1

                    rng = np.random.default_rng(seed)
                    self.assertEqual(rng.random() < .5, first)
                    expected = initial.copy()
                    replay = list(map(layer, expected))

                    def logw(seq):
                        return direct_logweight(seq, terms, self.f, p)

                    def global_replay():
                        proposal = independent_proposal(
                            expected, rng.standard_normal((2, 50)))
                        candidate = list(map(layer, proposal))
                        delta = logw(candidate)-logw(replay)
                        take = bool(np.log(rng.random()) < delta)
                        if take:
                            expected[:] = proposal
                            replay[:] = candidate
                        return take

                    if first:
                        moved = global_replay()
                    self.assertEqual(rng.random() < .5, reverse)
                    accepted = 0
                    for i in (range(19, -1, -1) if reverse else range(20)):
                        old = logw(replay)
                        x = .6*expected[i]+.8*rng.standard_normal((2, 25))
                        candidate = replay.copy()
                        candidate[i] = layer(x)
                        if np.log(rng.random()) < logw(candidate)-old:
                            expected[i] = x
                            replay[i] = candidate[i]
                            accepted += 1
                    if not first:
                        moved = global_replay()

                    path = initial.copy()
                    layers = list(map(layer, path))
                    rate, actual_move, actual_first, obs = mc.sweep(
                        np.random.default_rng(seed), path, layers, layer,
                        start, p, mc.modes(len(path)), True)
                    close(path, expected)
                    close(np.asarray(layers), np.asarray(replay))
                    close(rate, accepted/20)
                    self.assertEqual(actual_first, first)
                    self.assertEqual(actual_move, moved)
                    w, k = direct_values(replay, terms, self.f, self.h, p)
                    close(obs, [w/abs(w), k/abs(w), np.log(abs(w))])


if __name__ == '__main__':
    unittest.main()
