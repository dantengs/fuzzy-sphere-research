"""PP1 post-seal only: legacy CLI versus physical CLI on the same real fields."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np

from frontend import archive, physical_study as study, protocol, remeasure


def _compare(sealed, replay, old):
    for key in ("weight","field_sha256"):
        if (sealed[key].shape!=replay[key].shape or sealed[key].dtype!=replay[key].dtype or
                sealed[key].tobytes()!=replay[key].tobytes()):
            raise ValueError("changed "+key)
    differences = {}
    for channel in ("dJ","tensor_T"):
        a,b = sealed[channel],replay[channel]
        if old:
            a = a[...,:2,:2]
        if a.shape!=b.shape or b.dtype!=a.dtype:
            raise ValueError("unexpected "+channel+" matrix")
        mix = np.abs(a-b)/np.maximum(1.,np.maximum(np.abs(a),np.abs(b)))
        if not np.isfinite(mix).all():
            raise ValueError("invalid matrix comparison")
        differences[channel] = dict(entries=a.size,max_error=float(mix.max()))
    return differences


def _cpu():
    t = os.times()
    return t.children_user + t.children_system


def _invoke(chain, original, tools, dest, old):
    args = [sys.executable,"-B","-m","frontend.remeasure","measure",chain,dest]
    for name in ("fields","spot","blas"):
        args.extend(("--"+name,tools[name]))
    if not old:
        args.append("--physical")
    with (dest.parent/(dest.name+".log")).open("xb") as log:
        cpu,start = _cpu(),time.monotonic()
        subprocess.run(args,check=True,cwd=protocol.SOURCE,stdout=log,stderr=subprocess.STDOUT,
                       env=dict(os.environ,TMPDIR=str(dest.parent)))
        elapsed,work = time.monotonic()-start,_cpu()-cpu
    report = protocol.load(dest/"report.json")
    pin = archive.digest(dest/"report.json")
    expected = dict(original["spec"])
    if old:
        del expected["operators"]
        expected["schema"] = remeasure.SCHEMA
    if (pin!=(dest/"COMPLETE").read_text() or
            pin!=(dest.parent/(dest.name+".log")).read_text().strip().splitlines()[-1] or
            archive.digest(dest/"matrices.npz")!=report["sha256"] or
            report["spec"]!=expected or any(report[k]!=original[k]
            for k in ("chain","stream","measurements","bridge_order_source","promotions"))):
        raise ValueError("mismatched replay provenance")
    return dict(digest=pin,wall_s=elapsed,cpu_s=work,measured_s=report["elapsed_s"])


def verify(root, pin, seal, out):
    if os.name!="posix":
        raise OSError("use the recorded Linux environment for child CPU accounting")
    if archive.digest(root/"seal.json")!=seal:
        raise ValueError("wrong seal")
    lock = protocol.load(root/"seal.json")
    plan = study.inspect(root,pin)
    if lock["plan"]!=pin or any(p in out.parents for p in (root,protocol.SOURCE)):
        raise ValueError("wrong plan or unsafe output")
    out.mkdir()
    rows = []
    for n in study.SIZES:
        for i,order in enumerate((("legacy","physical"),("physical","legacy"))):
            record,_,original = study._receipt(root,plan,pin,n,i)
            if record!=lock["chains"][str(n)][i]:
                raise ValueError("source changed after seal")
            chain,probe = study._job(root,n,i)
            for name in order:
                dest = out/f"{chain.name}-{name}"
                old = name=="legacy"
                timing = _invoke(chain,original,plan["paths"],dest,old)
                with (np.load(probe/"matrices.npz",allow_pickle=False) as a,
                      np.load(dest/"matrices.npz",allow_pickle=False) as b):
                    checks = _compare(a,b,old)
                row = dict(n=n,chain=i,mode=name,source=record["probe"],checks=checks,**timing)
                rows.append(row)
                print(archive.canon(row).decode(),flush=True)
    report = dict(plan=pin,seal=seal,rows=rows)
    archive.write_json(out/"checks.json",report)
    if any(r["max_error"]>1e-9 for row in rows for r in row["checks"].values()):
        raise ArithmeticError("unresolved legacy or physical mismatch")
    return archive.digest(out/"checks.json")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("pin")
    parser.add_argument("seal")
    parser.add_argument("out",type=Path)
    a = parser.parse_args()
    print(verify(a.root.resolve(),a.pin,a.seal,a.out.resolve()))
