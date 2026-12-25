"""S1: two-stage finite-depth calibration. Seal all observations before any ED import."""
import argparse
from pathlib import Path
import numpy as np
from scipy.stats import t
from frontend import archive, protocol, singlet_study as s1
from . import singlet_trace as trace


def publish(out, metadata):
    files = {p.name:archive.digest(p) for p in out.iterdir() if p.is_file()}
    archive.write_json(out/"report.json",dict(metadata,files=files))
    key = archive.digest(out/"report.json")
    (out/"COMPLETE").write_text(key,encoding="ascii")
    return key


def verify(src, pin, schema):
    if (archive.digest(src/"report.json") != pin or (src/"COMPLETE").read_bytes() != pin.encode()):
        raise ValueError("missing or changed report")
    doc = protocol.load(src/"report.json")
    if doc["schema"] != schema or any(archive.digest(src/p)!=h for p,h in doc["files"].items()):
        raise ValueError("unbound files")
    return doc


def observe(root, seal, dest):
    stamp,plan = trace.sealed(root,trace.LOCK,seal)
    if plan != s1.checked(root,trace.LOCK) or set(stamp["chains"]) != set(plan["points"]):
        raise ValueError("unexpected study inputs")

    def save(out):
        metrics,seen,all_rows = {},set(),[]
        for n,length,mode,m in s1.ARMS:
            cfg = s1.settings(n,length,mode)
            key = cfg["task_id"]
            z,worst = trace.collect(root,plan,trace.LOCK,stamp,key,seen)
            if len(z["weight"]) != m:
                raise ValueError("incomplete arm")
            tag = dict(n=n,slices=length,mode=mode,count=m)
            all_rows.extend(r for r,_ in trace.pointwise(z,tag))
            # Store the complex center and all jackknives in addition to the field traces.
            np.savez_compressed(out/(key+".npz"),**z)
            np.savez_compressed(out/(key+"-jk.npz"),**trace.fold(z))
            w = z["weight"].mean(1)
            metrics[key] = dict(**tag,worst=worst,alpha=cfg["bridge_weight"],
                   weight=float(w.mean()),weight_se=float(w.std(ddof=1)/np.sqrt(m)),
                   promoted=int(z["dd"].sum()),accept=float(z["accept"].mean()))
        if len(seen)!=stamp["distinct_fields"] or len(seen)!=384*288:
            raise ValueError("different number of fields")
        trace.write(out/"observations.csv",all_rows)
        return publish(out,dict(schema="s1-observed/1",plan=trace.LOCK,seal=seal,
                                distinct_fields=len(seen),arms=metrics))
    return protocol.publish(dest,save,root)


def compared(row, exact, idx, total):
    q = row["quantity"]
    def read(d):
        if q=="disc":
            a = d["one"]
            return float((a[16:,:,None]*a[16::-1,None,:])[idx])
        return float(np.asarray(d[q])[idx])
    disc,cont = read(exact["discrete"]),read(exact["continuous"])
    delta,se = row["value"]-disc,row["se"]
    limit = t.ppf(1-.025/total,row["count"]-1) if q=="connected" else None
    finite = se>0 and np.isfinite(se)
    return dict(**row,discrete=disc,continuous=cont,dt_effect=disc-cont,
                diff=delta,z=delta/se if finite else None,critical=limit,
                excludes=bool(abs(delta)>se*limit) if finite and limit is not None else None)


def compare(src, pin, dest):
    doc = verify(src,pin,"s1-observed/1")
    if doc["plan"] != trace.LOCK:
        raise ValueError("unknown sampling plan")
    from .singlet_ed import reference
    from .singlet_norm import expected_weight
    total = sum(17*((n+1)//2)**2 for n,*_ in s1.ARMS)
    def save(out):
        results,arms = [],{}
        for n,length,mode,m in s1.ARMS:
            key = s1.settings(n,length,mode)["task_id"]
            info = doc["arms"][key]
            exact = reference(n,length)
            with np.load(src/(key+".npz"),allow_pickle=False) as f:
                z = {k:f[k] for k in ("weight","one","two","energy")}
            rows = [compared(row,exact,idx,total) for row,idx in trace.pointwise(
                z,dict(n=n,slices=length,mode=mode,count=m))]
            results.extend(rows)
            tests = [r for r in rows if r["quantity"]=="connected"]
            w = expected_weight(n,length,info["alpha"])
            arms[key] = dict(**info,ref_check=exact["diagnostics"],weight_exact=w,
                            weight_z=(info["weight"]-w)/info["weight_se"] if info["weight_se"] else None,
                            entries=len(tests),outside=sum(r["excludes"] is True for r in tests),
                            undefined=sum(r["excludes"] is None for r in tests))
        if sum(a["entries"] for a in arms.values())!=total:
            raise ValueError("missing comparisons")
        trace.write(out/"compare.csv",results)
        return publish(out,dict(schema="s1-compare/1",observed=pin,plan=doc["plan"],
                                seal=doc["seal"],family_size=total,arms=arms))
    return protocol.publish(dest,save,src)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["observe","compare"])
    parser.add_argument("src",type=Path)
    parser.add_argument("pin")
    parser.add_argument("dest",type=Path)
    args = parser.parse_args()
    print((observe if args.stage=="observe" else compare)(args.src,args.pin,args.dest))
