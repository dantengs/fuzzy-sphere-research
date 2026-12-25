"""Independent two-body and fixed-field checks for the N=5 campaign."""
import ctypes as ct
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import expm

from frontend.archive import read
from frontend.config import encode, tensors


def require(test, name):
    if not test:
        raise RuntimeError(name)


def kernel(lib, name, x, n, u, rho, g, dt):
    fn = getattr(lib, name)
    fn.argtypes = [ct.c_int, ct.c_int, ct.c_void_p, ct.c_size_t, ct.c_void_p,
                   ct.c_void_p, ct.c_double, ct.c_double, ct.c_void_p]
    fn.restype = ct.c_int
    out = np.empty((len(x), 2*n, 2*n), np.complex128)
    rc = fn(n, len(x), x.ctypes.data, x.shape[1], u.ctypes.data, rho.ctypes.data, g, dt,
            out.ctypes.data)
    require(rc == 0 and np.isfinite(out).all(), f"{name} status {rc}")
    return out


def two_body(n, u, rho, g, sigma):
    # SO(3): project onto the maximum pair spin 2s = N-1, with m sectors t=i+j.
    pair = u[:, :, None]*u[:, None, :]
    actual = np.einsum("q,qij,qkl->ijkl", rho**2, pair, pair.conj())
    expected = np.zeros_like(actual)
    for i,j,k,l in np.ndindex(expected.shape):
        if i+j == k+l:
            a = math.prod(math.comb(n-1, r) for r in (i,j,k,l))
            expected[i,j,k,l] = math.sqrt(a)/math.comb(2*n-2, i+j)
    # Spin(5) spinor wedge^2 = 1 + 5, singlet P is not divided by sqrt(2).
    basis = list(itertools.combinations(range(4), 2))
    p = np.array([ij in ((0,3),(1,2)) for ij in basis], float)
    h = np.zeros((6,6), complex)
    for lam, s in zip((1-g/4,-g/4,-g/4,g/4), sigma):
        a = np.kron(np.eye(2), s)
        for x,(i,j) in enumerate(basis):
            for y,(k,l) in enumerate(basis):
                h[x,y] += 2*lam*(a[i,k]*a[j,l]-a[i,l]*a[j,k])
    return float(np.max(abs(actual-expected))), float(np.max(abs(h-(2*np.eye(6)-g*np.outer(p,p)))))


def dense(n, u, rho, g, dt, sigma, x):
    # Independent 2N-dimensional expm for each ordered HS field.
    b = np.eye(2*n, dtype=complex)
    factors = list(itertools.product(range(len(u)), range(4)))
    lam = np.array([1-g/4,-g/4,-g/4,g/4])
    for (q,c), field in zip(factors+factors[::-1], x):
        if field:
            a = np.kron(np.outer(u[q], u[q].conj()), sigma[c])
            z = rho[q]*field*np.sqrt(complex(-dt*lam[c]))
            b = b @ expm(z*a)
    return b


def main():
    plan, inp = map(Path, sys.argv[1:3])
    cfg = json.loads(plan.read_bytes())["mc"]
    cfg["trace"] = 2  # chain 0, as prepared by mc/tasks.py
    require(encode(cfg,tensors(cfg))[0] == inp.read_bytes(), "input differs from plan")
    n,g,dt = (cfg[k] for k in ("n","g","dt"))
    require((n,g,dt,cfg["slices"],len(cfg["pairs"])) == (5,1,.04,200,12), "wrong case")
    data = read(inp)
    u, rho = data["u_hat"], data["rho"]
    sigma = [np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
    err_l, err_f = two_body(n,u,rho,g,sigma)
    require(max(err_l,err_f) <= 1e-12, "two-body identity")
    lib, portable = (ct.CDLL(str(Path(p).resolve())) for p in sys.argv[3:5])
    require(lib.pqham_simd_enabled() == 1 and portable.pqham_simd_enabled() == 0, "dispatch")
    a,b,c,d = map(int, data["rng_state"])
    pcg = np.random.PCG64(0)
    pcg.state = dict(bit_generator="PCG64", state=dict(state=a+(b<<64), inc=c+(d<<64)),
                     has_uint32=0, uinteger=0)
    fields = np.random.Generator(pcg).standard_normal((200, 8*len(u)))
    # One full vector plus a three-slice tail. Test isolated forward and reverse fields.
    x = np.zeros_like(fields[:11])
    for c in range(4):
        x[c+1,4*(2+c)+c] = (-1)**c * .73
        x[c+5,-1-4*(3+c)-c] = (-1)**(c+1) * 1.21
    x[-2:] = fields[:2]
    worst_j = worst_dense = 0.
    for sample in (x,fields):
        args = sample,n,u,rho,g,dt
        ref = kernel(lib,"pqham_reference_layer",*args)
        fast = kernel(lib,"dqcp_v2_layer",*args)
        fallback = kernel(portable,"dqcp_v2_layer",*args)
        require(fast.tobytes()==ref.tobytes()==fallback.tobytes(), "layer bits")
        J = np.diag(np.tile([1.,-1.],n))
        residual = fast.conj().transpose(0,2,1) @ J @ fast - J
        norms = np.linalg.norm(residual,axis=(1,2))/np.maximum(1,np.sum(abs(fast)**2,axis=(1,2)))
        require(np.max(norms) <= 1e-11, "J residual")
        worst_j = max(worst_j,float(np.max(norms)))
        if sample is x:
            for k, z in enumerate(x):
                target = dense(n,u,rho,g,dt,sigma,z)
                err = abs(fast[k]-target)/np.maximum(1,np.maximum(abs(target),abs(fast[k])))
                require(np.max(err) <= 1e-12, "independent dense layer")
                worst_dense = max(worst_dense,float(np.max(err)))
    print(json.dumps(dict(orbital_error=err_l, flavor_error=err_f, dense_error=worst_dense,
                          j_residual=worst_j, bitwise_layers=211, portable=True,
                          field_hash=hashlib.sha256(fields.tobytes()).hexdigest())))


if __name__=="__main__":
    main()
