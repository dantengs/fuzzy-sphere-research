"""Custodian only. Archive import and post-freeze identity restoration, never a production result."""
import argparse
import csv
import io
import json
from pathlib import Path
import shutil

import numpy as np

from frontend import masked as worker
from frontend.protocol import publish

ROOT = Path(__file__).resolve().parents[1]
CHANNELS = ("phi_perp", "dJ", "tensor_T", "dT")
CASE_COUNT = 8


def _order(tag):
    return worker.digest(("archive-split-v1/"+tag).encode())


def _imports(source, pin):
    """Discard all previous windows, parameters, classifications and comparisons."""
    sums = (source/"SHA256SUMS").read_bytes()
    if worker.digest(sums) != pin:
        raise ValueError("source manifest pin mismatch")
    lines = [line.split(None,1) for line in sums.decode().splitlines() if line.strip()]
    expected = {k:h for h,k in lines}
    if len(expected) != len(lines):
        raise ValueError("duplicate archive name")

    def checked(name):
        raw = (source/name).read_bytes()
        if worker.digest(raw) != expected[name]:
            raise ValueError("changed input "+name)
        return raw

    seen = set()
    for n in (8,12):
        cfg = json.loads(checked(f"n{n}.json"))["config"]
        if (cfg["n"] != n or cfg["g"] != 1 or not np.isfinite(cfg["dt"]) or cfg["dt"] <= 0):
            raise ValueError("source identity mismatch")
        with np.load(io.BytesIO(checked(f"new{n}.npz")), allow_pickle=False) as z:
            ids = z["id"]
            streams = z["streams"]
            count = len(ids)
            if (not np.array_equal(ids, np.arange(count)) or streams.shape != (count,)
                    or streams.dtype.kind != "U" or len(set(streams)) != count or seen.intersection(streams)):
                raise ValueError("missing, duplicate or reused chains")
            seen.update(streams)
            # No random rerolls. Sorted stream digests define a common partition for every channel.
            order = sorted(range(count), key=lambda i:_order(streams[i]))
            weights = z["weight"]
            if (weights.shape != (count,3) or not np.isfinite(weights).all() or
                    weights.dtype != np.float64 or not np.all(weights>0)):
                raise ValueError("invalid block weights")
            w = weights.sum(axis=1)[order]
            for key in CHANNELS:
                data = z[key]
                if (data.ndim != 5 or data.shape[:2] != weights.shape or data.shape[-2:] != (2,2)
                        or not np.isfinite(data).all()):
                    raise ValueError("invalid correlation blocks")
                lags = [b-a for a,b in cfg["pairs"]]
                if lags != np.repeat(np.arange(data.shape[2]),4).tolist():
                    raise ValueError("expected four anchors per integer separation from zero")
                numerator = data.sum(axis=1)[order]
                total = numerator.sum(axis=0)
                if np.max(abs(total.imag)) > 1e-9*np.max(abs(total)):
                    raise ValueError("unexpected imaginary component in the sum")
                # Projection is real symmetric. One common power of two preserves both basis directions.
                c = (numerator.real + numerator.real.swapaxes(-1,-2))*.5
                train = slice(0, count//2)
                scale = float(np.max(abs(c[train].sum(axis=0)))/w[train].sum())
                if not np.isfinite(scale) or scale <= 0:
                    raise ValueError("invalid matrix normalization")
                scale = float(2.**np.floor(np.log2(scale)))
                identity = dict(n=n, channel=key, dt=cfg["dt"], amplitude_divisor=scale,
                                chains=count, train_ids=order[:count//2], holdout_ids=order[count//2:])
                yield identity, c/scale, w


def prepare(source, pin, destination):
    source = Path(source).resolve(strict=True)

    def writer(output):
        folder = output/"anonymous"
        folder.mkdir()
        batch = sorted(_imports(source,pin),
                       key=lambda x:_order(pin+"/"+str(x[0]["n"])+"/"+x[0]["channel"]))
        key = dict(source=pin, labels={str(i):v[0] for i,v in enumerate(batch)})
        (output/"identity.json").write_bytes(worker.encode(key))
        for name in worker.FILES[:3]:
            shutil.copyfile(ROOT/"frontend"/name,folder/name)
        arrays = {f"{s}{i}":v[j] for i,v in enumerate(batch) for s,j in (("c",1),("w",2))}
        np.savez(folder/"samples.npz",**arrays)
        hashes = {k:worker.digest((folder/k).read_bytes()) for k in worker.FILES}
        plan = dict(schema=worker.SCHEMA, status=worker.STATUS, files=hashes, runtime=worker.runtime(),
                    cases=CASE_COUNT, key=worker.digest(worker.encode(key)),
                    custodian=worker.digest(Path(__file__).read_bytes()))
        list(worker.samples((folder/"samples.npz").read_bytes(),plan))
        ticket = worker.encode(plan)
        (folder/"ticket.json").write_bytes(ticket)
        return worker.digest(ticket)

    return publish(destination,writer,source)


def _scaled(x, dt):
    return None if x is None else x/dt


def _tables(cases):
    """Fixed long tables retain every case, method, window, fit role and warning."""
    fields = ("energy","se","se_train","se_holdout","drift","drift_se","delta_raw","delta_raw_se")
    for case in cases:
        info = case["label"]
        meta = dict(N=info["n"],channel=info["channel"])
        dt = info["dt"]
        methods = case["projection"]["methods"]
        if set(methods) != {"raw","mix25","mix50","mix75","gevp"}:
            raise ValueError("incomplete projection comparison")
        for name,row in methods.items():
            values = {k:_scaled(row[k],dt) for k in fields}
            for item in row["windows"]:
                fixed = {k:_scaled(item[k],dt) for k in fields}
                yield "scan",dict(**meta,method=name,indices=item["window"],status=item["status"],
                                  train_failures=item["train_failures"],holdout_failures=item["holdout_failures"],
                                  min_snr=item["min_snr"],max_shape_z=item["max_shape_z"],
                                  se_ratio=item["se_ratio"],**fixed)
            yield "projection",dict(**meta,method=name,status=row["status"],reasons=row["reasons"],
                                    window_indices=row["window"],se_ratio=row["se_ratio"],**values)
        windows = case["spectrum"]["windows"]
        if set(windows) != {"full","drop_first","drop_last"}:
            raise ValueError("incomplete matrix comparison")
        for window, record in windows.items():
            common = dict(**meta,window=window,indices=record["t"])
            for k in ("K2","K3"):
                item = record[k]
                for role in ("train","validation"):
                    fit = item[role]
                    fields0 = {col:_scaled(fit[col][0],dt) if fit[col] else None
                               for col in ("energy","se","drift","drift_se")}
                    yield "matrix",dict(**common,model=k,role=role,**fields0,
                                        converged=fit["converged"],fit_warnings=fit["warnings"],
                                        model_warnings=item["warnings"],window_warnings=record["warnings"])
            for name in ("K2","K3","K3_minus_K2"):
                d = record[name] if name=="K3_minus_K2" else record[name]["prediction"]
                factor = info["amplitude_divisor"]**2
                def mse(x):
                    return [a*factor if a is not None else None for a in x] if x is not None else None
                yield "prediction",dict(**common,model=name,cov=d["cov"],cov_se=d["se"]["cov"],
                                        diag=d["diag"],diag_se=d["se"]["diag"],mse=mse(d["mse"]),
                                        mse_se=mse(d["se"]["mse"]),warnings=d["warnings"],
                                        window_warnings=record["warnings"])


def restore(study, pin, result_pin, destination):
    study = Path(study).resolve(strict=True)
    folder = study/"anonymous"
    plan = worker.verify(folder,pin)
    if plan["custodian"] != worker.digest(Path(__file__).read_bytes()):
        raise ValueError("custodian or reporting rules changed after preparation")
    key = (study/"identity.json").read_bytes()
    raw = (folder/"estimates.json").read_bytes()
    if worker.digest(key)!=plan["key"] or worker.digest(raw)!=result_pin:
        raise ValueError("mapping or sealed result mismatch")
    labels = json.loads(key)["labels"]
    estimates = json.loads(raw)
    if (estimates["ticket"]!=pin or estimates["status"]!=worker.STATUS or
            set(labels)!=set(estimates["cases"]) or set(labels)!={str(i) for i in range(CASE_COUNT)}):
        raise ValueError("wrong study or missing case")
    cases = [dict(label=labels[i],**v) for i,v in estimates["cases"].items()]
    cases.sort(key=lambda x:(x["label"]["n"],CHANNELS.index(x["label"]["channel"])))

    def writer(dest):
        bundle = dict(status=worker.STATUS, ticket=pin, result=result_pin, cases=cases,
                      units="energies per lattice step in nested fits, physical units in CSV tables")
        (dest/"all.json").write_bytes(worker.encode(bundle))
        tables = {}
        for table,row in _tables(cases):
            tables.setdefault(table,[]).append(row)
        for name,rows in tables.items():
            with (dest/(name+".csv")).open("x",encoding="utf-8-sig",newline="") as handle:
                w = csv.DictWriter(handle,fieldnames=["evidence",*rows[0]])
                w.writeheader()
                for r in rows:
                    w.writerow(dict(evidence=worker.STATUS,**{k:json.dumps(v,ensure_ascii=False)
                               if isinstance(v,(list,dict)) else v for k,v in r.items()}))
        summary = {p.name:worker.digest(p.read_bytes()) for p in sorted(dest.iterdir())}
        (dest/"hashes.json").write_bytes(worker.encode(summary))
        return worker.digest(worker.encode(summary))
    return publish(destination,writer,study)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    actions = p.add_subparsers(required=True)
    for kind,fn in (("prepare",prepare),("restore",restore)):
        parser = actions.add_parser(kind)
        parser.add_argument("source")
        parser.add_argument("pin")
        if kind=="restore":
            parser.add_argument("result_pin")
        parser.add_argument("out")
        parser.set_defaults(fn=fn)
    a = p.parse_args()
    args = [a.result_pin] if a.fn is restore else []
    print(a.fn(a.source,a.pin,*args,a.out))


if __name__ == "__main__":
    main()
