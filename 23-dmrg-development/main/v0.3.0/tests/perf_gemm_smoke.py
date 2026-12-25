"""Private bridge checks: band, xsmm, reuse or pack. All BLAS threads set to one."""
import ctypes as ct
import json
import sys
from itertools import product

import numpy as np
import psutil

from perf_kernel import providers, registry, selected


def product_into(bridge,a,b,out,ta,tb,m,n,k,alpha,beta):
    integer = lambda i: ct.byref(ct.c_int(i))
    scalar = lambda x: ct.byref(ct.c_double(x))
    bridge.dgemm(ta.encode(), tb.encode(), integer(m), integer(n), integer(k),
                 scalar(alpha), ct.c_void_p(a.ctypes.data), integer(len(a)),
                 ct.c_void_p(b.ctypes.data), integer(len(b)), scalar(beta),
                 ct.c_void_p(out.ctypes.data), integer(len(out)))


def check_pairs(mode):
    """Replay a pair twice with the same X address but new values, including padding."""
    from perf_reuse import backend, prepare
    bridge,base = backend(compact=mode=="reuse")
    bridge.dgemm.restype = None
    rng = np.random.default_rng(22)
    worst = 0.
    cases = swaps = 0
    for s,ta,tb,alpha,kind in product((16,17,32,64,65),"nt","nt",(1.,-.625),range(4)):
        m,n,k,l = [(s,s,s+1,s+2),(71,s,s,s),(71,48,8,s),(71,48,s,8)][kind]
        def matrix(i,j,t="n"):
            if t=="t":
                i,j = j,i
            return np.asfortranarray(rng.standard_normal((i+3,j)))
        x,r,w,b,v = matrix(k,n),matrix(m,k,ta),matrix(m,n),matrix(n,l,tb),matrix(m,l)
        plan = np.zeros((32,8,11),np.uint64)
        stats = np.zeros((32,8),np.uint64)

        def run(step):
            out = v.copy(order="F")
            bridge.reuse_begin(x.ctypes.data,x.size,plan.ctypes.data,8,step)
            bridge.perf_provider(bridge.perf_order if step==-3 else bridge.perf_reuse,0)
            try:
                product_into(bridge,r,x,w,ta,"n",m,n,k,1.,0.)
                product_into(bridge,w,b,out,"n",tb,m,l,n,alpha,1.)
            finally:
                bridge.perf_provider(base,0)
                bridge.reuse_end(stats.ctypes.data)
            if (stats[:,1].any() or stats[0,2]!=int(step>=0 or step==-3)
                    or not np.array_equal(out[m:],v[m:])):
                raise ValueError((step,stats[0]))
            return out

        run(1)
        layout = stats[:,0].copy()
        arena,_,hits = prepare(bridge,plan,layout,12<<20)
        left,right = (17<=min(m,n,d)<=64 for d in (k,l))
        should_swap = (left or right) and k*l<=m*n and k*l*(m+n)<m*n*(k+l)
        expected = int(left and (mode=="pack" or ta=="t"))+int(
            right and (mode=="pack" or tb=="t" or alpha!=1))
        for _ in range(2):
            # The recorded plan already contains transformed operands. Compute a
            # fresh reference via the untouched provider even when X reuses its address.
            ref = v.copy(order="F")
            product_into(bridge,r,x,w,ta,"n",m,n,k,1.,0.)
            product_into(bridge,w,b,ref,"n",tb,m,l,n,alpha,1.)
            if not np.array_equal(run(-2),ref):
                raise ValueError("lookup changed the product")
            for step in (-1,-3):
                got = run(step)
                rel = np.linalg.norm(got-ref)/max(1.,np.linalg.norm(ref[:m]))
                if (not rel<1e-12 or (step==-3 and stats[0,5]!=should_swap)
                        or (step==-1 and not stats[0,3]==hits[0]==expected)):
                    raise ValueError((m,n,k,l,ta,tb,alpha,step,rel,stats[0]))
                worst = max(worst,rel)
            x[:k] = rng.standard_normal((k,n))
        del arena
        cases += 1
        swaps += int(should_swap)
    return dict(mode=mode,cases=cases,swaps=swaps,max_relative_error=worst)


def check(mode):
    if mode in ("reuse","pack"):
        return check_pairs(mode)
    if mode not in ("band", "xsmm"):
        raise ValueError("choose band or xsmm")
    jit = mode == "xsmm"
    bridge, base, test = providers(band=not jit, xsmm=jit)
    bridge.dgemm.restype = None
    rng = np.random.default_rng(20261222)
    hits, reasons = [0, 0], [0]*6
    cases, worst = 0, 0.

    def matrix(rows, cols, trans="n"):
        if trans.lower() == "t":
            rows, cols = cols, rows
        return np.asfortranarray(rng.standard_normal((rows+3, cols)))

    for s, axis, ta, tb, beta, alpha, square in product(
            (16,17,32,64,65),range(3),"nt","nt",(0.,1.,-.32),(1.,-.625),(False,True)):
        dims = [s,71,83]
        m,n,k = dims[axis:] + dims[:axis]
        if square:
            m = n = k = s
            if axis == 1:
                ta = ta.upper()
            if axis == 2:
                tb = tb.upper()
        a,b,src = matrix(m,k,ta),matrix(k,n,tb),matrix(m,n)

        def run(fn):
            out = src.copy(order="F")
            if beta == 0.:
                out[:m] = np.nan
            bridge.perf_provider(fn, int(fn is test))
            product_into(bridge,a,b,out,ta,tb,m,n,k,alpha,beta)
            if not np.isfinite(out).all() or not np.array_equal(out[m:],src[m:]):
                raise ValueError("nonfinite output or modified padding")
            return out

        x, y = run(base), run(test)
        rel = np.linalg.norm(x-y)/max(1., np.linalg.norm(x[:m]))
        inside = 17 <= min(m,n,k) <= 64
        allowed = alpha == 1 and beta in (0,1) and ta.lower() == "n" and m*n*k <= 64**3
        if inside and (not jit or allowed):
            hits[0] += 1
            hits[1] += 2*m*n*k
        else:
            if not np.array_equal(x,y):
                raise ValueError("MKL fallback changed")
            if inside:
                reason = 0 if alpha!=1 else 1 if beta not in (0,1) else 2 if ta.lower()=="t" else 4
                reasons[reason] += 2*m*n*k
        if selected(bridge,reasons=True) != hits+reasons or not rel < 1e-12:
            raise ValueError((m,n,k,ta,tb,alpha,beta,rel))
        worst = max(worst,rel)
        cases += 1
    return dict(mode=mode, cases=cases, max_relative_error=worst, selected=hits,
                fallback_flops=reasons, threads=psutil.Process().num_threads(),
                **(registry(bridge) if jit else {}))


if __name__ == "__main__":
    print(json.dumps(check(sys.argv[1]), allow_nan=False))
