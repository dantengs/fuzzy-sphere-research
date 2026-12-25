"""Bounded, single-queue MKL packing probe for released Tasked doublets."""
import ctypes as ct
from time import perf_counter

import numpy as np

from perf_kernel import providers


def backend(compact=True):
    bridge, mkl, _ = providers()
    lib = ct.CDLL("libmkl_intel_lp64.so.2")
    for name, args in (("reuse_mkl", [ct.c_void_p]*4),
                       ("reuse_compact", [ct.c_void_p]),
                       ("reuse_pack", [ct.c_void_p]*2),
                       ("reuse_begin", [ct.c_void_p,ct.c_size_t,ct.c_void_p,ct.c_size_t,ct.c_int]),
                       ("reuse_end", [ct.c_void_p])):
        fn = getattr(bridge,name)
        fn.argtypes, fn.restype = args, None
    bridge.reuse_mkl(mkl, lib.cblas_dgemm_pack_get_size, lib.cblas_dgemm_pack,
                     lib.cblas_dgemm_compute)
    # mkl_trans_names.h maps mkl_domatcopy to this case-sensitive C export.
    bridge.reuse_compact(lib.MKL_Domatcopy if compact else None)
    bridge.compact = compact
    return bridge,mkl


def prepare(bridge, plan, sizes, budget):
    cold = perf_counter()
    # Rows are in static OpenMP order. Never serialize addresses or tensor data.
    rows = np.arange(plan.shape[1])[None,:] < sizes[:,None]
    r = plan[rows]
    first = r[:,1] == 161  # CblasAMatrix, after the Fortran swap
    w = r[first]
    unique = np.unique(w[:,:9],axis=0,return_index=True)[1]
    # Input coordinates include element offset, stride, rows and columns.
    # A thread may return to the same X even when all right operators differ.
    xi = w[:,[8,6,5]]
    xw = np.column_stack([xi,np.nonzero(rows)[0][first].astype(np.uint64)])
    def reads(keys):
        return int((keys[:,1]*keys[:,2]).sum())*8
    ux = np.unique(xi,axis=0)
    uw = np.unique(xw,axis=0)
    locality = dict(x_blocks=len(ux), x_worker_blocks=len(uw),
                    x_adjacent=int(np.all(xw[1:]==xw[:-1],axis=1).sum()),
                    x_logical_bytes=reads(xi), x_distinct_bytes=reads(ux),
                    x_worker_bytes=reads(uw))
    def work(a):
        return int((2*a[:,4]*a[:,5]*a[:,6]).sum())
    _, src, ids, counts = np.unique(r[:,:8],axis=0,return_index=True,
                                    return_inverse=True,return_counts=True)
    ids = ids.ravel()
    keys = r[src]
    mkl = ((keys[:,9]+63)//64)*64
    cost = mkl
    if bridge.compact:
        # Copy only transformed blocks. The other operand stays in its native layout.
        changed = (keys[:,2] == 112) | (keys[:,7].view(np.float64) != 1.)
        words = keys[:,6]*np.where(keys[:,1]==161,keys[:,4],keys[:,5])
        cost = np.where(changed,((words+7)//8)*64,0)
    value = counts*keys[:,4]*keys[:,5]*keys[:,6]
    # Order ties by first occurrence, not by allocator address.
    order = np.lexsort((src, -value.astype(float)/np.maximum(1,cost)))
    used, chosen = 0, []
    for j in order:
        size = int(cost[j])
        if size and used+size <= budget:
            chosen.append((j,used))
            used += size
    buf = np.empty(used+63,dtype=np.uint8)
    base = (buf.ctypes.data+63) & ~63
    ptr = np.zeros(len(keys),np.uint64)
    start = perf_counter()
    for j,off in chosen:
        bridge.reuse_pack(keys[j].ctypes.data,base+off)
        ptr[j] = base+off
    packed = perf_counter()-start
    r[:,10] = ptr[ids]
    plan[rows] = r
    mask = r[:,10] != 0
    info = dict(**locality,first=len(w), unique_first=len(unique), first_flops=work(w),
                repeated_flops=work(w)-work(w[unique]), blocks=len(np.unique(r[:,0])),
                formats=len(keys), chosen=len(chosen), all_bytes=int(cost.sum()),
                mkl_bytes=int(mkl.sum()), transformable=int(np.count_nonzero(cost)),
                bytes=used, plan_bytes=plan.nbytes, budget=budget,
                pack_s=packed, prepare_s=perf_counter()-cold)
    return buf,info,[int(mask.sum()), work(r[mask])]


def compare(h,step,offset,n,backend):
    from local_eigs import action, validate
    v = np.column_stack([w.data for w in h.ket])
    x,y = [np.ascontiguousarray(col) for col in v.T]
    bridge,mkl = backend
    seq = h.tf.opf.seq
    with action(h) as mv:
        q = validate(mv,v)
        if not (max(q["residual"]) <= 1e-9 and q["gram"] <= 1e-7):
            raise ValueError("local root failure")
        out = dict(residual=q["residual"],gram=q["gram"])
        if step not in (0,7,8,12,17):
            return out
        ref = np.column_stack([mv(x),mv(y)])
        t = perf_counter()
        plan = np.zeros((32,1024 if n==7 else 4096,11),np.uint64)
        stats = np.empty((32,8),np.uint64)
        if x.size >= 2**32:
            raise ValueError("X offset requires 32 bits")

        def apply(z,record=-1):
            z = np.require(z,dtype=np.float64,requirements=["C","W"])
            bridge.reuse_begin(z.ctypes.data,z.size,plan.ctypes.data,plan.shape[1],record)
            bridge.perf_provider(bridge.perf_order if record==-3 else bridge.perf_reuse,
                                 int(record>0))
            try:
                value = mv(z)
            finally:
                bridge.perf_provider(mkl,0)
                bridge.reuse_end(stats.ctypes.data)
            if stats[:,1].any() or (record>=0 and not stats[:,2].all()):
                raise ValueError(("unexpected Tasked queue",stats[:,:3].tolist()))
            if record == 0 and not np.array_equal(stats[:,[0,2]],layout):
                raise ValueError("queue changed")
            if record==-3 and (not np.array_equal(stats[:,2], layout[:,1]) or
                               stats[:,5:7].sum(axis=0).tolist()!=sums[5:7]):
                raise ValueError("reordered work mismatch")
            if record in (-1,-2) and not np.array_equal(stats[:,0],layout[:,0]):
                raise ValueError("routing count changed")
            return value

        a = apply(x,True)
        layout = stats[:,[0,2]].copy()
        workers = np.ctypeslib.as_array(bridge.perf_counts(),shape=(128,8))[:32].copy()
        if not np.array_equal(workers[:,2],layout[:,0]) or not np.array_equal(
                workers[:,:4].sum(axis=1),2*layout[:,1]):
            raise ValueError("call coverage")
        out["by_worker"] = workers.tolist()
        sums = stats.sum(axis=0).tolist()
        b = apply(y,0)
        if not np.allclose(np.column_stack([a,b]),ref,rtol=0,atol=1e-10):
            raise ValueError("trace changed the two roots")
        trace_s = perf_counter()-t
        # The arena and its absolute addresses live only within this action(h).
        arena,info,hits = prepare(bridge,plan,layout[:,0],(16 if n==7 else 128)<<20)
        info.update(trace_s=trace_s, cold_s=perf_counter()-t,
                    pairs=sums[2], cheaper_pairs=sums[5],
                    alternative_saving=sums[6], paired_flops=sums[7])
        out.update(reuse=info,selected=hits)
        samples, control, order = [], [], []
        ops = (mv,lambda z: apply(z,-2),lambda z: apply(z,-3),apply)
        for i in (0,1,2,3,3,2,1,0):
            flag = i if (step+offset)%2==0 else 3-i
            packed = flag==3
            op = ops[flag]
            result = np.column_stack([op(x),op(y)])
            rel = np.linalg.norm(result-ref,axis=0)/np.maximum(1.,np.linalg.norm(ref,axis=0))
            quality = validate(op,v)
            if not (max(rel)<=1e-10 and max(quality["residual"])<=1e-9):
                raise ValueError(("inaccurate replay",rel,quality))
            f0 = seq.cumulative_nflop
            t = perf_counter()
            for _ in range(5):
                op(x)
            dt = (perf_counter()-t)/5
            if (packed or flag==1) and stats[:,3:5].sum(axis=0).tolist()!=hits:
                raise ValueError("cache accounting")
            if flag==2:
                order.append(dict(seconds=dt,rel=rel.tolist(),residual=quality["residual"],
                                  flops=2*(seq.cumulative_nflop-f0)/5-sums[6]))
                continue
            if flag==1:
                if not np.array_equal(result,ref):
                    raise ValueError("lookup control diverged")
                control.append(dt)
                continue
            samples.append(dict(packed=packed,setup=info["prepare_s"] if packed else 0.,
                                seconds=dt,flops=2*(seq.cumulative_nflop-f0)/5,
                                rel=rel.tolist(),residual=quality["residual"]))
        del arena
        return dict(**out,samples=samples,lookup_control_s=control,order=order)
