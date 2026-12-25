"""Insert one optional dispatch site into an isolated, hash-pinned copy."""
from collections import Counter
from hashlib import sha256
from pathlib import Path

STOCK = Path("v0.4.0/speed/extension")
BUNDLE = "e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac"
MARKER = b"    out = {}\n    spill = {}\n"
HOOK = b"""    if reuse_views and right is not None and not partial:
        from bridge import dispatch
        matrices = dispatch(B.mat, rev, ways, ket_ways, links, diagonal,
                            dims, inputs, used, limit, _BUDGET, _project)
        result = Block(dims, names, matrices)
        if local_only:
            result.local_for = (cut, rev)
        return result
"""
counts = Counter()
_call = None


def sha(data):
    return sha256(data).hexdigest()


def derive(files):
    spec = files["bundle.sha256"]
    if sha(spec) != BUNDLE:
        raise ValueError("expected verified pair extension")
    hashes = {name: h for row in spec.decode().splitlines() for h,name in [row.split("  ")]}
    if hashes != {k:sha(v) for k,v in files.items() if k != "bundle.sha256"}:
        raise ValueError("unexpected provider")
    name = "overlay/fastenv.py"
    if files[name].count(MARKER) != 1:
        raise ValueError("review fastenv.grow")
    src = files[name].replace(MARKER, HOOK + MARKER)
    compile(src,name,"exec")
    return dict(files, **{name:src,"bundle.sha256":spec.replace(hashes[name].encode(),sha(src).encode())})


def dispatch(blocks,rev,ways,ket,links,diagonal,dims,inputs,used,limit,budget,project):
    import numpy as np
    import ctypes as ct
    global _call
    if _call is None:
        _call = ct.PyDLL(str(Path("walk.so").resolve())).walk
        _call.argtypes = [ct.py_object]
        _call.restype = ct.c_int
    batch = project.__self__
    if batch.items:
        raise ValueError("pending work at a new growth")
    rect = inputs is not None
    if rect:
        # The same row slice is visited by several target channels.
        all_rows = slice(None)
        ways = {a:{n:[(q,(all_rows,sl,all_rows),c,i) for q,sl,c,i in seq]
                   for n,seq in groups.items()} for a,groups in ways.items()}
    routes = {e:[(dn,edge,edge.coeff,edge in diagonal) for dn,edge in group]
              for e,group in links.items()}
    out,spill = {},{}
    extra = misses = spill_hits = 0

    def create(q,p,coeff):
        pair = q,p
        if pair in out:
            raise ValueError("distinct objects for an equal path label")
        width = dims[p] if inputs is None else inputs[p].shape[1]
        out[pair] = matrix = np.zeros((len(coeff),dims[q],width))
        return matrix

    def miss(edge,key,bra,ket_channel):
        # Reuse the original miss path and byte limits in fastenv.grow.
        nonlocal extra,misses,spill_hits
        if used[0]>=limit and (edge,key) in spill:
            spill_hits += 1
            return spill[edge,key]
        misses += 1
        coeff = edge.matrix(bra,ket_channel)
        if coeff is not None and key[-1]:
            coeff *= -1
        cost = 128 + (0 if coeff is None else 256+coeff.nbytes)
        if used[0]<limit:
            edge.coeff[key] = coeff
            used[0] += cost
        else:
            if extra>=budget:
                spill.clear()
                extra=0
            spill[edge,key]=coeff
            extra += cost+64
        return coeff

    result = _call((blocks,ways,ket,routes,batch.items,batch.flush,project,None,miss,create,0,1,rect,rev))
    if result != 0:
        raise RuntimeError("invalid path descriptor")
    counts.update(calls=1,rect=int(rect),blocks=len(out),misses=misses,spill_hits=spill_hits)
    return out


if __name__=="__main__":
    files = {p.relative_to(STOCK).as_posix():p.read_bytes() for p in STOCK.rglob("*") if p.is_file()}
    target = Path("candidate")
    target.mkdir()
    for name,data in derive(files).items():
        path=target/name
        path.parent.mkdir(exist_ok=True)
        with path.open("xb") as fp:
            fp.write(data)
