"""Replay the S1 diagnostics frozen in docs/singlet_checks.md, using PP1 tools."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from frontend import archive, protocol
from . import singlet_bridge as bridge, singlet_trace as trace
from .path import bridges

PREVIOUS = {(8,0,6):(271,224), (8,0,11):(16,187),
            (8,6,16):(26,224), (12,8,13):(116,83)}


def geometry(d, rotations):
    n = len(d)//2
    u,s,vh = np.linalg.svd(d)
    # The column frame of D spans Q_R, the row frame spans Q_L.
    left, right = vh[:n], u[:,:n]
    overlap = left @ np.asarray(rotations) @ right
    sv = np.linalg.svd(overlap,compute_uv=False)
    det = abs(np.linalg.det(overlap))**2
    eye = np.eye(2*n)
    ratios = abs(np.linalg.det(eye+(np.asarray(rotations)-eye)@d))**2
    a = det[0]+.125*(det[1]+det[2])
    if (not np.all(np.isfinite(s)) or s[n]>1.e-9*s[0] or
            not np.allclose(sv[0,::-1]*s[:n],1,rtol=1.e-9,atol=0) or
            not np.allclose(det/det[0],ratios,rtol=1.e-8,atol=1.e-10)):
        raise ArithmeticError("inconsistent projector or bridge determinant")
    return dict(d0=det[0],d1=det[1],d2=det[2],mix=a,r_geom=det[0]/a,
                min_sv=sv[0,-1],min_sv1=sv[1,-1],min_sv2=sv[2,-1],
                ratio1=ratios[1],ratio2=ratios[2],norm_d=s[0])


def load(root,seal,n,i):
    path = root/"runs"/f"n{n}-{i:04d}"
    rec = seal["chains"][str(n)][i]["chain"]
    receipt,raw = archive.generation(path)
    if (receipt["sha256"]!=rec["checkpoint_sha256"] or
            archive.digest(path/"input.bin")!=rec["input_sha256"]):
        raise ValueError("changed inputs")
    return path,raw


def select(root,seal,n,table):
    keys = [(n,0,j) for j in (0,6,11,16)] + [k for k in PREVIOUS if k[0]==n and k[1]]
    parts = {key:[] for key in keys}
    for i in range(384):
        _,raw = load(root,seal,n,i)
        x = raw["singlet_one"]
        for key in keys:
            _,k,j = key
            r = k//2
            parts[key].append(np.stack((raw["weight"],raw["singlet_two"][:,j,r,r],
                                        x[:,16+j,r],x[:,16-j,r])))
    rows = []
    for key,items in parts.items():
        _,k,j = key
        weights,b,l,e = np.stack(items,axis=1)
        w = weights.real
        mass,h = bridge.centered(w,b,l,e)
        ref = table[key]
        idx = np.unravel_index(abs(h).argmax(),h.shape)
        if (idx!=(int(ref["field_chain"]),int(ref["record"])) or
                abs(mass.sum()-float(ref["c"]))>1.e-9 or not (w>=.5).any()):
            raise ArithmeticError("inconsistent field selection")
        high = np.unravel_index(np.where(w>=.5,abs(h),-1).argmax(),h.shape)
        chosen = [("all",idx),("high",high)]
        if key in PREVIOUS:
            chosen.append(("previous",PREVIOUS[key]))
        for kind,(i,t) in chosen:
            for label,a in ((kind,t),(kind+"_control",0)):
                rows.append(dict(n=n,k=k,j=j,kind=label,chain=int(i),record=int(a),
                    weight=w[i,a],impact=h[i,a],contribution=mass[i,a],raw_two=b[i,a].real))
    return rows


def error(x,y):
    if np.shape(x)!=np.shape(y):
        raise ValueError("different shapes")
    return float(np.max(abs(x-y)/np.maximum(1.,np.maximum(abs(x),abs(y)))))


def replay(job):
    root,n,i,records = job
    seal,plan = trace.sealed(root,*trace.EXISTING[384])
    path,d = load(root,seal,n,i)
    inputs = archive.read(path/"input.bin")
    rot = bridges(n,.9)
    np.testing.assert_allclose(rot[1:],inputs["bridges"],rtol=0.,atol=1.e-13)
    cfg = plan["points"][str(n)]["config"]
    tools = plan["paths"]
    rows = []
    with TemporaryDirectory() as name:
        work = Path(name)
        indices = np.array(sorted(records),"<i4")
        hist = {k:d[k] for k in ("accepted","collective_accept","slice_steps",
                                  "collective_step","rng_words","field_sha256")}
        archive.atomic(work/"traj",archive.pack(dict(hist,indices=indices)))
        subprocess.run([tools["fields"],path/"input.bin",work/"traj",work/"fields"],check=True)
        fields = np.fromfile(work/"fields",dtype="<f8").reshape(len(indices),384,-1)
        for idx,x in zip(indices,fields):
            digest = sha256(x.tobytes()).digest()
            if digest!=d["field_sha256"][idx].tobytes():
                raise ValueError("wrong field")
            t = cfg["warmup"]+(int(idx)+1)*cfg["measure_every"]-1
            extra = {k:d[k][t:t+1] for k in ("collective_accept","weight_midpoint")}
            dst = work/str(idx)
            dst.mkdir()
            archive.atomic(dst/"fixed",archive.pack(dict(inputs,fields=x,**extra)))
            subprocess.run([tools["spot"],dst/"fixed",dst,tools["blas"],
                            "--matrices","--promote"],check=True)
            info,obs = archive.generation(dst)
            if (info["input_sha256"]!=archive.digest(dst/"fixed") or not obs["dd"][0] or
                    info["binary_sha256"]!=plan["tools"]["spot"] or
                    info["blas_sha256"]!=plan["tools"]["blas"]):
                raise ValueError("wrong replay")
            g = geometry(obs["greens"][0,0],rot)
            w = d["weight"][idx]
            errs = dict(err_one=error(obs["singlet_one"],d["singlet_one"][idx]),
                        err_two=error(obs["singlet_two"],d["singlet_two"][idx]),
                        err_target=error(obs["target"][0],d["target"][t]),
                        err_weight=abs(obs["weight"][0]/w-1),err_geom=abs(g["r_geom"]/w-1))
            if not np.isfinite(list(errs.values())).all() or max(errs.values())>1.e-9:
                raise ArithmeticError((n,i,idx,errs))
            rows.append(dict(n=n,chain=i,record=int(idx),sha256=digest.hex(),
                             condition=d["condition"][idx],dd=d["dd"][idx],**g,**errs))
    return rows


def run(root,summary,pin,dest,workers=4):
    report = bridge.cal.verify(summary,pin,"s1-bridge/1")
    seal,plan = trace.sealed(root,*trace.EXISTING[384])
    if report["old_inputs"]["384"]!=list(trace.EXISTING[384]):
        raise ValueError("wrong bridge source")
    for k in ("fields","spot","blas"):
        if archive.digest(plan["paths"][k])!=plan["tools"][k]:
            raise ValueError("wrong replay tool")
    with (summary/"points.csv").open() as f:
        table = {(int(r["n"]),int(r["k"]),int(r["j"])):r
                 for r in csv.DictReader(f) if r["slices"]=="384"}
    def save(stage):
        selected = [r for n in (8,12) for r in select(root,seal,n,table)]
        groups = {}
        for r in selected:
            groups.setdefault((r["n"],r["chain"]),set()).add(r["record"])
        with ProcessPoolExecutor(max_workers=workers) as pool:
            results = pool.map(replay,[(root,*key,v) for key,v in groups.items()])
            fields = {(r["n"],r["chain"],r["record"]):r for rows in results for r in rows}
        for row in selected:
            row.update(fields[row["n"],row["chain"],row["record"]])
            ref = table[row["n"],row["k"],row["j"]]
            if row["kind"]=="all" and row["sha256"]!=ref["field_sha256"]:
                raise ValueError("mismatched influence")
        trace.write(stage/"overlaps.csv",selected)
        return bridge.cal.publish(stage,dict(schema="s1-overlap/1",bridge=pin,
                           tools=plan["tools"],distinct=len(fields),rows=len(selected)))
    return protocol.publish(dest,save,root,summary)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("root","summary","pin","dest"):
        p.add_argument(k,type=str if k=="pin" else Path)
    p.add_argument("--workers",type=int,default=4)
    print(run(**vars(p.parse_args())))
