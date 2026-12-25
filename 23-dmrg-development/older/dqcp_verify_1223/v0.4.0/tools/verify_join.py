"""Opt-in full-state checks. Keep the original assembly, weights and two-column QR."""
from collections import Counter
import numpy as np
from spin_dmrg import stream_verify as sv


def cached_form(side, offsets, h, group, width, reverse, stats):
    # Entries hold strong references to both arrays until this batch is done.
    # Never deduplicate by .base: different columns can share the same QR.
    counts = Counter((id(r),id(a)) for key,_ in group for _,r,a,_ in side[key])
    remaining = 32 << 20
    cached = {}
    out = np.zeros((h,width))
    hits = 0
    for key,col in group:
        for row,R,A,weight in side[key]:
            token = (id(R),id(A))
            n = counts[token]-1
            counts[token] = n
            product = cached.get(token)
            if product is None:
                product = R @ (A.T if reverse else A)
                if n and product.nbytes <= remaining:
                    cached[token] = product
                    remaining -= product.nbytes
            else:
                hits += 1
                if not n:
                    remaining += cached.pop(token).nbytes
            out[offsets[row],col] += weight*product
    stats["hits"] += hits
    stats["distinct"] += len(counts)
    return out


def share_left():
    # verify.paths builds both states from identical site objects except at
    # the terminal site. _side on the left never reads that last site.
    original = sv._side
    held = None
    def side(state, target, mpo, reverse):
        nonlocal held
        if reverse:
            return original(state,target,mpo,reverse)
        prior, held = held, None
        if prior is not None:
            old, q, operator, result = prior
            if (q==target and operator is mpo and len(old)==len(state)
                    and all(a is b for a,b in zip(old[:-1],state[:-1]))):
                return result
            del prior,old,q,operator,result
        result = original(state,target,mpo,reverse)
        # columns consumes only the outer dictionary via popitem().
        held = state,target,mpo,result.copy()
        return result
    sv._side = side


def native_assembler(stats, workers, *, prefix=""):
    import ctypes as ct
    from hashlib import sha256
    import os
    from pathlib import Path
    import sys
    if sys.implementation.name!="cpython" or sys.version_info[:2]!=(3,9):
        raise RuntimeError("this experiment is pinned to research-cluster CPython 3.9")
    path = Path(__file__).resolve().parent/"verify_native"/"join.so"
    print("native_library",sha256(path.read_bytes()).hexdigest(),flush=True)
    call = ct.PyDLL(str(path)).assemble
    args = ct.c_longlong*3
    call.argtypes = [ct.py_object,ct.py_object,ct.c_int,ct.c_int,ct.c_int,ct.POINTER(ct.c_longlong)]
    call.restype = ct.c_int
    available = int(os.environ["SLURM_CPUS_PER_TASK"])
    threads = available if workers is None else workers
    if not 1<=threads<=available:
        raise ValueError("invalid assembly worker count")

    def assemble(entries,h,width,reverse):
        out = np.zeros((h,width))
        if not entries:
            return out
        counters = args()
        used = call((out,),entries,len(entries),int(reverse),threads,counters)
        if used==-6:
            stats[prefix+"fallback"] += 1
            # The original input still owns the matrix views. Drop this
            # output before allocating the fallback's destination.
            return None
        if used<1 or used>threads:
            raise ValueError(f"native AB assembly returned {used}")
        name = prefix + ("R" if reverse else "L")
        stats[name+"_products"] += len(entries)
        stats[name+"_distinct"] += counters[0]
        stats[name+"_flops"] += counters[1]
        stats[prefix+"max_scratch"] = max(stats[prefix+"max_scratch"], counters[2])
        stats[prefix+"max_threads"] = max(stats[prefix+"max_threads"],used)
        return out
    return assemble


def native_form(original, stats, both, workers):
    assemble = native_assembler(stats, workers)

    def form(side,offsets,h,group,width,reverse):
        if not reverse and not both:
            return original(side,offsets,h,group,width,reverse)
        entries = []
        for key,col in group:
            for row,R,A,weight in side[key]:
                span = offsets[row]
                if (R.shape[0] != span.stop-span.start or
                        A.shape[0 if reverse else 1] != col.stop-col.start):
                    raise ValueError("mismatched join slice")
                entries.append((R,A,weight,span.start,col.start))
        out = assemble(entries,h,width,reverse)
        if out is None:
            return original(side,offsets,h,group,width,reverse)
        return out
    return form


def native_advance(stats, workers=None):
    """Reuse the join kernel before each half-chain sector QR."""
    assemble = native_assembler(stats, workers, prefix="half_")

    def form(rows, columns, h, width, reverse):
        entries = []
        offset = 0
        for incoming in rows.values():
            height = incoming[0][1].shape[0]
            for key, R, mat, weight in incoming:
                col = columns[key]
                if (R.shape[0] != height or
                        mat.shape[0 if reverse else 1] != col.stop-col.start):
                    raise ValueError("mismatched half-chain slice")
                entries.append((R, mat, weight, offset, col.start))
            offset += height
        if offset != h:
            raise ValueError("inconsistent half-chain row count")
        return assemble(entries, h, width, reverse)
    return form


def install(mode, stats):
    original = sv._form
    if mode in ("cache","shared"):
        def form(side,offsets,h,group,width,reverse):
            if reverse:
                return cached_form(side,offsets,h,group,width,reverse,stats)
            return original(side,offsets,h,group,width,reverse)
        sv._form = form
    elif mode in ("native","native1","native2","native4","native8","native16","right"):
        workers = int(mode[6:]) if mode.startswith("native") and mode[6:] else None
        sv._form = native_form(original,stats,mode!="right",workers)
    else:
        raise ValueError(mode)
    if mode!="cache":
        share_left()
