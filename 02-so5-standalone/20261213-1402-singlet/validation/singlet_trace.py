"""S1 readback. No spectrum import. Arrays use chain, measurement, cut/pair, late, early."""
from pathlib import Path
import csv
import numpy as np
from frontend import archive, analysis, protocol, singlet_study as s1

LOCK = "4c5ca0bf595504c2ec67a5a89177e906203184ea2760841fd58a9940ca9d6aa8"
EXISTING = {
    384: ("1a1e27a399868ff320bbe1a6815ee8d54d7ab9b7f639bdfd038f3e01740642e1",
          "9c4e2f1c26ecd47a1343a48701722b28bb967658afc9655a827150d36afc0d0f"),
    192: ("440cff7f089190df1c04fd5201ec6ca137650a5f71fd8e4d27c8c39c7443f1eb",
          "967e52395dc16388bc61f193b43d31bf331e36d0bb7c808b3fa24106a94bf421")}


def write(path, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as f:
        table = csv.DictWriter(f, list(rows[0]))
        table.writeheader()
        table.writerows(rows)


def sealed(root, pin, seal):
    if archive.digest(root/"plan.json") != pin or archive.digest(root/"seal.json") != seal:
        raise ValueError("bad manifest pin")
    stamp = protocol.load(root/"seal.json")
    if stamp["plan"] != pin:
        raise ValueError("seal not bound to plan")
    return stamp, protocol.load(root/"plan.json")


def collect(root, plan, pin, lock, key, seen):
    small = pin == LOCK
    point = plan["points"][key]
    rows = []
    worst = 0.
    for i, entry in enumerate(lock["chains"][key]):
        if small:
            src = s1.source(root,key,i)
            rec, blocks, series = s1.terminal(root,plan,pin,key,i)
            if rec != entry:
                raise ValueError("changed attempt history")
        else:
            src = root/"runs"/f"n{key}-{i:04d}"
            meta,chain,blocks,series = analysis._load(src)
            if (chain != entry["chain"] or meta["config"] != dict(point["config"],chain_id=i)
                    or chain["binary_sha256"] != plan["tools"]["solver"]
                    or chain["blas_sha256"] != plan["tools"]["blas"]):
                raise ValueError("changed archived chain")
        receipt,d = archive.generation(src)
        if receipt["sha256"] != entry["chain"]["checkpoint_sha256"]:
            raise ValueError("wrong trace")
        cfg = point["config"]
        w = series["weight"]
        size = cfg["block_length"]
        count = 3*size
        idx = cfg["warmup"]+cfg["measure_every"]*np.arange(1,count+1)-1
        r = len(cfg["relatives"])
        if (not np.array_equal(w,d["reweight"][idx]) or not np.array_equal(w,d["weight"])
                or d["singlet_one"].shape != (count,33,r)
                or d["singlet_two"].shape != (count,17,r,r)
                or not np.isfinite(d["target"][idx]).all()
                or not np.isfinite(d["condition"]).all()
                or not np.isin(d["weight_midpoint"][idx],[0,1]).all()
                or np.any(d["weight_midpoint"] > d["collective_accept"])
                or (cfg["bridge_weight"] == 0 and np.any(d["weight_midpoint"]))
                or (cfg["bridge_weight"] == 0 and not np.all(w == 1))):
            raise ValueError("invalid weights, sweep alignment, or dimensions")
        s1.pp._fresh(series["field_sha256"],seen)
        for name in ("singlet_one","singlet_two"):
            for j,b in enumerate(analysis.BLOCKS):
                sl = slice(j*size,(j+1)*size)
                a = np.tensordot(w[sl], d[name][sl],axes=1)
                ref = blocks[b][name]
                err = np.max(abs(a-ref)/np.maximum(1.,np.maximum(abs(a),abs(ref))))
                if not np.isfinite(err) or err > 1e-9:
                    raise ArithmeticError("weighted block mismatch")
                worst = max(worst,float(err))
        rows.append(dict(weight=w,one=d["singlet_one"],two=d["singlet_two"],
                         energy=d["energy"],condition=d["condition"],dd=d["dd"],
                         midpoint=d["weight_midpoint"][idx],jump=d["collective_accept"][idx],
                         target=d["target"][idx],sha=d["field_sha256"],accept=d["accept"]))
    if len(rows) != len(point["streams"]):
        raise ValueError("wrong number of chains")
    return {k:np.stack([a[k] for a in rows]) for k in rows[0]}, worst


def fold(z, block=slice(None)):
    """Full and all delete-one estimates. Do not subtract disconnected terms per field."""
    w = z["weight"][:,block]
    def sums(x):
        return np.concatenate([x.sum(0,keepdims=True),analysis._without_each(x)])
    denom = sums(w.sum(1))
    result = {}
    for name in ("one","two","energy"):
        num = sums(np.einsum("ij,ij...->i...",w,z[name][:,block]))
        result[name] = num/denom.reshape((-1,)+(1,)*(num.ndim-1))
    a = result["one"]
    result["disc"] = a[:,16:,:,None]*a[:,16::-1,None,:]
    result["connected"] = result["two"]-result["disc"]
    return result


def jk(x):
    return np.std(x[1:],axis=0)*np.sqrt(len(x)-2)


def pointwise(z, tag):
    all_ = fold(z)
    first,last = fold(z,slice(0,96)), fold(z,slice(-96,None))
    for name,x in all_.items():
        drift = (last[name]-first[name]).real
        err, drift_err = jk(x.real),jk(drift)
        for idx in np.ndindex(x.shape[1:]):
            if name=="one":
                j,k,l = idx[0]-16, 2*idx[1], None
            elif name=="energy":
                j,k,l = 0,None,None
            else:
                j,k,l = idx[0],2*idx[1],2*idx[2]
            cuts = (192 if tag["slices"]==384 else 96)
            a,b = (cuts+j,cuts+j) if name=="one" else (cuts-j,cuts+j)
            y = x[(slice(None),)+idx].real
            h = (y[1:]-y[1:].mean())**2
            yield dict(**tag,quantity=name,j=j,k=k,l=l,early_slice=a,late_slice=b,
                       tau=(b-a)*.04,value=y[0],se=err[idx],imag=x[0][idx].imag,
                       b3_b1=drift[0][idx],b3_b1_se=drift_err[idx],
                       top_chain=int(h.argmax()),top_chain_share=h.max()/h.sum() if h.sum() else None),idx
