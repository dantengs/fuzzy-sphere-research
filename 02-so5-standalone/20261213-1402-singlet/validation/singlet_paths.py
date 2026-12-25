"""Post-comparison check. Propagate small-system fixed fields in the full spin sector."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from frontend import archive, protocol, singlet_study as s1
from . import fock, path, singlet_compare as cal, singlet_trace as trace
from .singlet_overlap import error


@lru_cache(maxsize=2)
def matrices(n):
    return fock.contact(n,(n,n),1.)[1]


def evaluate(n, fields, alpha):
    """Lift each slice by its minors. The two spin blocks have the same one-body map."""
    layers = path.layers(n,1.,.04,fields)
    indices = np.array(fock.occ(2*n,n))
    exterior = np.linalg.det(layers[:,indices[:,None,:,None],indices[None,:,None,:]])
    size = len(indices)
    state = fock.trial(n).reshape(size,size)
    def history(maps):
        v = state
        result = [v]
        for a in maps:
            v = a @ v @ a.T
            result.append(v)
        return result
    # These are bra coefficients, not complex-conjugated ket coefficients.
    right = history(exterior)
    left = history(exterior[::-1].transpose(0,2,1))[::-1]
    m = len(layers)//2
    den = np.sum(left[m]*right[m])
    ops = matrices(n)
    one = [[left[t].ravel() @ (op @ right[t].ravel())/den for op in ops]
           for t in range(m-16,m+17)]
    two = []
    for j in range(17):
        v = np.stack([(op @ right[m-j].ravel()).reshape(size,size) for op in ops])
        for a in exterior[m-j:m+j]:
            v = a @ v @ a.T
        l = np.stack([op @ left[m+j].ravel() for op in ops])
        two.append(l @ v.reshape(len(ops),-1).T/den)
    # Independently propagate the two rank-N frames, retaining both QR scales.
    q0 = np.eye(2*n)[:,::2]
    def walk(maps):
        p,w = q0,0.
        for a in maps:
            p,r = np.linalg.qr(a@p)
            w += 2*np.log(np.abs(np.diag(r))).sum()
        return p,w
    ql,wl = walk(layers[m:][::-1].conj().transpose(0,2,1))
    qr,wr = walk(layers[:m])
    d = abs(np.linalg.det(ql.conj().T @ np.asarray(path.bridges(n,.9)) @ qr))**2
    mix = d[0]+alpha/2*(d[1]+d[2])
    return dict(one=np.array(one),two=np.array(two),weight=d[0]/mix,
                target=wl+wr+np.log(mix),den_log_diff=abs(np.log(abs(den))-wl-wr-np.log(d[0])))


def check(job):
    root,tool,key,i,selected,seal = job
    lock,plan = trace.sealed(root,trace.LOCK,seal)
    src = s1.source(root,key,i)
    receipt,d = archive.generation(src)
    expected = lock["chains"][key][i]["chain"]
    if (receipt["sha256"]!=expected["checkpoint_sha256"] or
            archive.digest(src/"input.bin")!=expected["input_sha256"]):
        raise ValueError("wrong checkpoint")
    cfg = plan["points"][key]["config"]
    indices = np.array(sorted(selected),"<i4")
    hist = {k:d[k] for k in ("accepted","collective_accept","slice_steps",
                              "collective_step","rng_words","field_sha256")}
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        archive.atomic(work/"traj",archive.pack(dict(hist,indices=indices)))
        subprocess.run([tool,src/"input.bin",work/"traj",work/"fields"],check=True)
        fields = np.fromfile(work/"fields",dtype="<f8").reshape(len(indices),cfg["slices"],-1)
    rows = []
    for idx,x in zip(indices,fields):
        digest = sha256(x.tobytes()).digest()
        if digest!=d["field_sha256"][idx].tobytes():
            raise ValueError("wrong reconstructed field")
        got = evaluate(cfg["n"],x,cfg["bridge_weight"])
        t = cfg["warmup"]+(int(idx)+1)*cfg["measure_every"]-1
        errs = dict(one=error(got["one"],d["singlet_one"][idx]),
                    two=error(got["two"],d["singlet_two"][idx]),
                    log_target=abs(got["target"]-d["target"][t]),
                    weight=abs(got["weight"]/d["weight"][idx]-1),
                    den_log_diff=got["den_log_diff"])
        rows.append(dict(key=key,chain=i,record=idx,sha=digest.hex(),r=d["weight"][idx],
                         **errs,passed=np.isfinite(list(errs.values())).all()
                         and max(errs.values())<=1.e-8))
    return rows


def run(root,summary,pin,decoder,dest,workers=6):
    report = cal.verify(summary,pin,"s1-bridge/1")
    seal = archive.digest(root/"seal.json")
    if seal!="cca10f3f5ec457256bb26e6c7ff7dfd6cc10042bdd26863add7b96026fb281dd":
        raise ValueError("not the original S1 data")
    if archive.digest(decoder)!="3014eff8dfeebeb1007a38b04acfe421aeaf6686268b8df2f2193c96a39106e4":
        raise ValueError("wrong decoder")
    groups = defaultdict(set)
    targets = {}
    with (summary/"points.csv").open() as f:
        for r in csv.DictReader(f):
            n = int(r["n"])
            if n in (2,3):
                key = s1.settings(n,int(r["slices"]),r["mode"])["task_id"]
                i,a = int(r["field_chain"]),int(r["record"])
                groups[key,i].add(a)
                targets[key,i,a] = r["field_sha256"]
    for n,length,mode,_ in s1.ARMS:
        groups[s1.settings(n,length,mode)["task_id"],0].add(0)
    def save(out):
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = [r for result in pool.map(check,[(root,decoder,*k,v,seal)
                          for k,v in groups.items()]) for r in result]
        by_id = {(r["key"],r["chain"],r["record"]):r["sha"] for r in rows}
        if any(by_id[k]!=v for k,v in targets.items()):
            raise ValueError("inconsistent field identity")
        trace.write(out/"paths.csv",rows)
        return cal.publish(out,dict(schema="s1-paths/1",seal=seal,bridge=pin,
               comparison=report["comparison"],decoder=archive.digest(decoder),
               fields=len(rows),distinct_maxima=len(targets),failed=sum(not r["passed"] for r in rows)))
    return protocol.publish(dest,save,root,summary)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("root","summary","pin","decoder","dest"):
        p.add_argument(k,type=str if k=="pin" else Path)
    p.add_argument("--workers",type=int,default=6)
    print(run(**vars(p.parse_args())))
