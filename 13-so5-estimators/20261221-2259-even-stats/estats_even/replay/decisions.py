"""General-N diagnostic of recorded transitions. No sampler or new seed.
Replays the two sweeps ending at one existing record using the dense
evenfield/v1 propagation and three separate orbitally rotated branches.
"""
from math import sqrt
import numpy as np
from scipy.linalg import block_diag, expm
import audit as fixed
from frontend.rng import words


def rotations(n):
    # Direct exponentials independent of the saved trigonometric bridge table.
    x = np.array([[0,1],[1,0]])
    y = np.array([[0,-1j],[1j,0]])
    z = np.diag([1.,-1.])
    axes = [[], []]
    for j in range(n):
        psi = (2*j+1)*np.pi/n
        a, b = np.cos(psi), np.sin(psi)
        axes[0].append(a*x+b*y)
        axes[1].append((a*y-b*x+z)/sqrt(2))
    return np.stack([np.eye(2*n)] + [expm(.9j/sqrt(n)*block_diag(*g)) for g in axes])


def rotated(steps, u):
    b = np.broadcast_to(steps[:,None], (200,3)+steps.shape[1:]).copy()
    b[99] = u @ steps[99]
    return b


def initial(n):
    return np.broadcast_to(np.eye(2*n)[:,::2],(3,2*n,n)), np.zeros(3)


def advance(b, frame, scale):
    q,r = np.linalg.qr(b @ frame)
    return q, scale + 2*np.linalg.slogdet(r)[1]


def mixture(logs):
    return np.logaddexp.reduce(logs + np.log([1.,.125,.125]))


def log_prob(path):
    state = initial(path.shape[-1]//2)
    for step in path:
        state = advance(step,*state)
    logs = state[1] + 2*np.linalg.slogdet(state[0][:,::2,:])[1]
    target = mixture(logs)
    return target, np.exp(logs[0]-target)


def sweep(n, u, data, x, i):
    # Restore the exact recorded state, before consuming any random words.
    a,b,c,d = map(int,data["rng_words"][i-1])
    pcg = np.random.PCG64(0)
    pcg.state = dict(pcg.state, state=dict(state=a+(b<<64), inc=c+(d<<64)))
    rng = np.random.Generator(pcg)
    h, g = data["slice_steps"][i-1], data["collective_step"][i-1]
    y = np.empty_like(x)
    uniforms = np.empty(len(x))
    for t in range(len(x)):
        y[t] = sqrt(1-h*h)*x[t] + h*rng.standard_normal(x.shape[1])
        uniforms[t] = np.log(rng.random())
    old, proposal = [rotated(fixed.layers(n,v),u) for v in (x,y)]
    past = initial(n)
    future = [initial(n)]
    for layer in old[::-1]:
        future.append(advance(layer.conj().swapaxes(-1,-2),*future[-1]))
    margin = []
    for t in range(len(x)):
        left, scale = future[-2-t]
        def score(layer):
            q,r = advance(layer,*past)
            m = left.conj().swapaxes(-1,-2) @ q
            return mixture(scale+r+2*np.linalg.slogdet(m)[1]), (q,r)
        l0, keep = score(old[t])
        l1, move = score(proposal[t])
        take = uniforms[t] < l1-l0
        fixed.require(take == data["accepted"][i,t], "recorded local decision")
        margin.append(abs(l1-l0-uniforms[t]))
        if take:
            x[t],old[t],past = y[t],proposal[t],move
        else:
            past = keep
    inv = 1/sqrt(len(x))
    z = sum(x)*inv
    shift = (sqrt(1-g*g)*z+g*rng.standard_normal(x.shape[1])-z)*inv
    jumped = x+shift
    before = log_prob(old)[0]
    after = log_prob(rotated(fixed.layers(n,jumped),u))[0]
    draw = np.log(rng.random())
    take = draw < after-before
    margin.append(abs(after-before-draw))
    fixed.require(np.isfinite(margin).all() and take==data["collective_accept"][i] and
                  np.array_equal(words(pcg.state),data["rng_words"][i]), "recorded collective or RNG")
    return (jumped if take else x), min(margin), abs((after if take else before)-data["target"][i])


def verify(n, u, data, x, t, expected):
    margins, errors = [], []
    for i in (1024+2*t,1025+2*t):
        x, margin, err = sweep(n,u,data,x,i)
        margins.append(margin)
        errors.append(err)
    fixed.require(x.tobytes() == expected.tobytes(),"two-sweep field")
    return dict(local_decisions=400, collective=2, min_margin=min(margins), target_err=max(errors))
