"""Replay full chains for exploratory two-operator measurements, without ED."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import time

import numpy as np

from . import analysis, archive, config, operators, protocol, rng, variational, vertices


SCHEMA = "variational-probe/1"
CHANNELS = ("phi_perp","dJ","tensor_T","dT")
OBS = ("spin","spin_one","singlet_one","singlet_two","structure","energy","m2")


def _compare(errors, key, actual, expected):
    x,y = np.asarray(actual),np.asarray(expected)
    if x.shape!=y.shape:
        raise ValueError(f"wrong shape for {key}")
    scale = np.maximum(1.,np.maximum(abs(x),abs(y)))
    error = float(np.max(abs(x-y)/scale))
    if not np.isfinite(error) or error>1e-9:
        raise ArithmeticError(f"unresolved {key} discrepancy {error}")
    errors[key] = max(errors.get(key,0.),error)


def _history(source, data, cfg):
    trace = {k:data[k] for k in ("collective_accept","slice_steps","collective_step",
                                  "rng_words","field_sha256")}
    trace["indices"] = np.arange(len(data["weight"]),dtype="<i4")
    if "accepted_bits" in data:
        original = protocol.load(source/"summary.json")["original"]
        trace["accepted"] = np.unpackbits(data["accepted_bits"],axis=-1,count=cfg["slices"])
        if hashlib.sha256(trace["accepted"].tobytes()).hexdigest()!=original["accepted"]["sha256"]:
            raise ValueError("damaged packed acceptance history")
        final = original["fields"]["sha256"]
    else:
        trace["accepted"] = data["accepted"]
        final = hashlib.sha256(data["fields"].tobytes()).hexdigest()
    if final!=trace["field_sha256"][-1].tobytes().hex():
        raise ValueError("incorrect final field digest")
    return trace


def _reconstruct(source, data, cfg, inputs, tools, promoted, report, work):
    """Stream one field at a time. A failed final hash or RNG check aborts publication."""
    fields,spot,blas = tools
    trace = _history(source,data,cfg)
    order = archive.weight_midpoint(data)
    report["bridge_order_source"] = "weight_midpoint" if "weight_midpoint" in data else "collective_accept"
    history = work.parent/"trace.bin"
    archive.atomic(history,archive.pack(trace))
    size = cfg["slices"]*2*cfg["n"]*(2*cfg["n"]-1)*({0:1,4:3}.get(cfg["g"],4))
    env = dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    cmd = [fields,source/"input.bin",history,"--stdout","-"]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,cwd=work.parent,env=env) as proc:
        try:
            for i in range(len(trace["indices"])):
                buf = proc.stdout.read(8*size)
                if len(buf)!=8*size or hashlib.sha256(buf).digest()!=trace["field_sha256"][i].tobytes():
                    raise ValueError(f"field mismatch at measurement {i}")
                sweep = cfg["warmup"]+(i+1)*cfg["measure_every"]-1
                x = np.frombuffer(buf,dtype="<f8").reshape(cfg["slices"],-1)
                jump = trace["collective_accept"][sweep:sweep+1]
                with TemporaryDirectory(dir=work) as folder:
                    src = Path(folder)/"fixed.bin"
                    archive.atomic(src,archive.pack(dict(inputs,fields=x,collective_accept=jump,
                                                         weight_midpoint=order[sweep:sweep+1])))
                    subprocess.run([spot,src,folder,blas,"--matrices",*(["--promote"] if promoted else [])],
                                   check=True,env=env)
                    receipt,row = archive.generation(folder)
                    if (receipt["input_sha256"]!=archive.digest(src)
                            or receipt["binary_sha256"]!=report["spec"]["tools"]["spot"]
                            or receipt["blas_sha256"]!=report["spec"]["tools"]["blas"]
                            or (promoted and not row["dd"][0])):
                        raise ValueError("unbound fixed-field evaluation")
                _compare(report["errors"],"target",row["target"][0],data["target"][sweep])
                _compare(report["errors"],"weight",row["weight"][0],data["weight"][i])
                for name in ("energy","m2"):
                    row[name] = row[name][0]
                    _compare(report["errors"],name,row[name],data[name][i])
                report["promotions"] += int(row["dd"][0])
                yield row
            if proc.stdout.read(1) or proc.wait():
                raise ValueError("decoder failed or emitted trailing bytes")
        finally:
            if proc.poll() is None:
                proc.kill()


def _geometry(cfg,shift):
    pairs = cfg["pairs"]
    if type(shift) is not int or shift<0:
        raise ValueError("shift must be a nonnegative integer")
    if shift:
        if any(a+b!=cfg["slices"] for a,b in pairs):
            raise ValueError("extra origins require centered input pairs")
        pairs = pairs+[[a+k,b+k] for k in (-shift,shift) for a,b in pairs]
        config.validate(dict(cfg,pairs=pairs))
    return pairs


def _measure(rows, cfg, pairs, data, blocks, report, *, probes=vertices, channels=CHANNELS):
    """Check every original block and all available component rows before returning."""
    p = len(cfg["pairs"])
    cuts = sorted({x for ab in pairs for x in ab})
    old = [cuts.index(x) for x in sorted({t for ab in cfg["pairs"] for t in ab})]
    length = cfg["block_length"]
    errors = report["errors"]
    result = {k:[] for k in channels}
    selected = {}
    if "sample_indices" in data:
        indices = data["sample_indices"]
        if (indices.ndim!=1 or indices.dtype!=np.dtype("<i4") or not len(indices)
                or indices[0]<0 or indices[-1]>=len(data["weight"]) or np.any(np.diff(indices)<=0)):
            raise ValueError("invalid compact sample indices")
        selected = {i:j for j,i in enumerate(indices)}

    def check_row(key,x,i):
        if key in data:
            _compare(errors,key,x,data[key][i])
        if i in selected and "sample_"+key in data:
            _compare(errors,"sample_"+key,x,data["sample_"+key][selected[i]])

    for i,row in enumerate(rows):
        if i%length==0:
            totals = {}
        for key in OBS:
            x = row[key]
            if key.endswith("_one"):
                x = x[old]
            elif key in ("spin","singlet_two"):
                x = x[:p]
            totals[key] = totals.get(key,0.)+data["weight"][i]*x
            check_row(key,x,i)
        if i%length==length-1:
            block = analysis.BLOCKS[i//length]
            for key,x in totals.items():
                _compare(errors,"block_"+key,np.atleast_1d(x),blocks[block][key])
        check_row("components",row["components"][:p],i)
        values = probes.measure(cfg["n"],cfg["g"],row["greens"])
        if set(values) != set(result):
            raise ValueError("wrong replay channel set")
        first = 0
        for name,count in operators.widths(cfg["n"]):
            if name in values:
                x = values[name]
                _compare(errors,name,x[:,:,0,0],row["components"][:,first:first+count])
                result[name].append(x)
            first += count
    if len(result["dJ"])!=len(data["weight"]):
        raise ValueError("incomplete measurement stream")
    return {name:np.stack(values) for name,values in result.items()}


def remeasure(source,destination,*,fields=None,spot=None,blas=None,shift=0,promote=False,
              physical=False):
    source = Path(source).resolve(strict=True)
    start = time.monotonic()
    meta,chain,blocks,_ = analysis._load(source)
    cfg = meta["config"]
    if meta["versions"]!=config.VERSIONS or cfg["n"]<3:
        raise ValueError("variational replay requires a current N >= 3 chain with measurement hashes")
    receipt,data = archive.generation(source)
    if receipt["sha256"]!=chain["checkpoint_sha256"]:
        raise ValueError("checkpoint changed")
    inputs = archive.read(source/"input.bin")
    static = {k:inputs[k] for k in ("u_hat","rho","bridges","w_anti","w0","op_row","op_value")}
    payload,_,_,_ = config.encode(cfg,config.tensors(cfg,static))
    if hashlib.sha256(payload).hexdigest()!=meta["input_sha256"]:
        raise ValueError("input and stream identity mismatch")
    pairs = _geometry(cfg,shift)
    inputs["pairs"] = np.asarray(pairs,"<i4")
    tools = tuple(Path(x).resolve(strict=True) if x is not None else None for x in (fields,spot,blas))
    replay = any(k is not None for k in tools)
    if replay and (None in tools or cfg["bridge_weight"]<=0):
        raise ValueError("replay needs --fields, --spot, --blas and a positive bridge")
    if not replay and (shift or promote or "greens" not in data):
        raise ValueError("provide replay tools or use an intact trace=2 without additional origins")
    runtime = protocol.runtime()
    spec = dict(schema=SCHEMA,config={k:v for k,v in cfg.items() if k not in analysis.STREAM},
                versions=meta["versions"],pairs=pairs,shift=shift,promote=promote,
                tables={k:meta["arrays"][k] for k in static},runtime=runtime,
                solver=receipt["binary_sha256"],library=receipt["blas_sha256"],
                tools={k:archive.digest(t) for k,t in zip(("fields","spot","blas"),tools) if t})
    report = dict(spec=spec,chain=chain,stream=meta["arrays"]["rng_state"],errors={},promotions=0)
    options = {}
    if physical:
        from . import physical as expanded
        spec.update(schema=expanded.SCHEMA, operators=expanded.NAMES)
        options = dict(probes=expanded, channels=tuple(expanded.NAMES))

    def write(work):
        # For long replay campaigns TMPDIR may be a private RAM-backed
        # filesystem. Only the small final probe is published on disk.
        with TemporaryDirectory(dir=None if physical else work.parent) as tmp:
            if replay:
                scratch = Path(tmp)/"fields"
                scratch.mkdir()
                rows = _reconstruct(source,data,cfg,inputs,tools,promote,report,scratch)
            else:
                report["promotions"] = int(data["dd"].sum())
                rows = ({k:data[k][i] for k in (*OBS,"greens","components")}
                        for i in range(len(data["weight"])))
            try:
                arrays = _measure(rows,cfg,pairs,data,blocks,report,**options)
            finally:
                rows.close()
        if archive.digest(source/"input.bin")!=chain["input_sha256"]:
            raise ValueError("source changed")
        if replay and archive.digest(tools[0])!=spec["tools"]["fields"]:
            raise ValueError("field decoder changed")
        payload = work/"matrices.npz"
        arrays.update(weight=data["weight"],field_sha256=data["field_sha256"])
        np.savez_compressed(payload,**arrays)
        with np.load(payload,allow_pickle=False) as saved:
            for key,x in arrays.items():
                y = saved[key]
                if x.dtype!=y.dtype or x.shape!=y.shape or x.tobytes()!=y.tobytes():
                    raise ValueError(f"matrix archive verification failed for {key}")
        report.update(sha256=archive.digest(payload),measurements=len(data["weight"]),
                      elapsed_s=time.monotonic()-start)
        archive.write_json(work/"report.json",report)
        pin = archive.digest(work/"report.json")
        archive.atomic(work/"COMPLETE",pin.encode())
        return pin
    return protocol.publish(destination,write,source)


def _read(folder):
    path = folder/"report.json"
    pin = archive.digest(path)
    if pin!=(folder/"COMPLETE").read_text():
        raise ValueError("damaged measurement report")
    info = protocol.load(path)
    spec = info["spec"]
    cfg = spec["config"]
    chain = info["chain"]
    state = rng.initial_state(*(chain[k] for k in analysis.STREAM))
    stream = archive.identity([state.dtype.str,state.shape,hashlib.sha256(state.tobytes()).hexdigest()])
    original = config.validate(dict(cfg,**{k:chain[k] for k in analysis.STREAM}))
    if stream!=info["stream"] or _geometry(original,spec["shift"])!=spec["pairs"]:
        raise ValueError("inconsistent stream or geometry")
    path = folder/"matrices.npz"
    if spec["schema"]!=SCHEMA or archive.digest(path)!=info["sha256"]:
        raise ValueError("damaged matrix payload or schema")
    with np.load(path,allow_pickle=False) as raw:
        w = raw["weight"]
        if (w.dtype!=np.dtype("<f8") or w.shape!=(3*cfg["block_length"],)
                or info["measurements"]!=len(w) or not np.isfinite(w).all()
                or np.any(w<=0) or np.any(w>1)):
            raise ValueError("invalid archived weights")
        fields = raw["field_sha256"]
        if fields.dtype!=np.uint8 or fields.shape!=(len(w),32):
            raise ValueError("invalid measurement hashes")
        rows = dict(weight=float(w.sum()),streams=stream,sha256=pin,
                    run=chain["run_id"],checkpoint=chain["checkpoint_sha256"],
                    trajectory=hashlib.sha256(fields.tobytes()).hexdigest())
        for name,count in operators.widths(cfg["n"]):
            if name in CHANNELS:
                x = raw[name]
                if (x.dtype!=np.dtype("<c16") or x.shape!=(len(w),len(spec["pairs"]),count,2,2)
                        or not np.isfinite(x).all()):
                    raise ValueError("invalid matrix payload")
                rows[name] = np.einsum("i,ipmab->pmab",w,x)
    return spec,rows


def fit(training,validation,t0,td,window,*,rules=None):
    """Average equivalent M and origins within a chain, then train on disjoint streams."""
    spec = None
    groups = []
    for folders in (training,validation):
        group = []
        for folder in folders:
            plan,row = _read(Path(folder))
            if spec is None:
                spec = plan
            if plan!=spec:
                raise ValueError("mixed probe plans, codes, tables or sampling configurations")
            group.append(row)
        if len(group)<3:
            raise ValueError("need at least three chains per set")
        groups.append(group)
    for key in ("streams","run","checkpoint","trajectory"):
        ids = [row[key] for group in groups for row in group]
        if len(set(ids))!=len(ids):
            raise ValueError(f"duplicate {key} across probe chains")
    a,b = np.asarray(spec["pairs"]).T
    gaps = np.unique((b-a)[b>a])
    times = gaps*spec["config"]["dt"]
    report = dict(spec=spec,fit_runtime=protocol.runtime(),training=[r["sha256"] for r in groups[0]],
                  validation=[r["sha256"] for r in groups[1]],channels={})

    def ensemble(rows,name,center):
        x = np.stack([r[name] for r in rows])
        values = []
        for gap in gaps:
            mask = b-a==gap
            if center:
                mask &= a+b==spec["config"]["slices"]
            values.append(x[:,mask].mean(axis=(1,2)))
        return dict(numerator=np.stack(values,axis=1),weight=[r["weight"] for r in rows],
                    streams=[r["streams"] for r in rows])

    for name in CHANNELS:
        def evaluate(center):
            train,test = (ensemble(rows,name,center) for rows in groups)
            return variational.analyze(train,test,times,t0,td,window,rules=rules)
        report["channels"][name] = evaluate(False)
        if spec["shift"]:
            report.setdefault("center_only",{})[name] = evaluate(True)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action",required=True)
    probe = commands.add_parser("measure")
    probe.add_argument("source",type=Path)
    probe.add_argument("destination",type=Path)
    for name in ("fields","spot","blas"):
        probe.add_argument("--"+name,type=Path)
    probe.add_argument("--shift",type=int,default=0)
    probe.add_argument("--promote",action="store_true")
    probe.add_argument("--physical",action="store_true",
                       help="expanded PP1 dJ (4 by 4) and tensor_T (3 by 3) matrices")
    study = commands.add_parser("fit")
    for name in ("training","validation"):
        study.add_argument("--"+name,type=Path,nargs="+",required=True)
    for name in ("t0","td"):
        study.add_argument("--"+name,type=int,required=True)
    study.add_argument("--window",type=int,nargs="+",required=True)
    study.add_argument("--rules",type=Path)
    study.add_argument("--output",type=Path,required=True)
    args = vars(parser.parse_args())
    if args.pop("action")=="measure":
        print(remeasure(**args))
    else:
        output = args.pop("output")
        output = output.parent.resolve(strict=True)/output.name
        if (protocol.SOURCE in output.parents or
                any(d.resolve() in output.parents for d in args["training"]+args["validation"])):
            parser.error("choose a new report outside the source and input packages")
        if args["rules"]:
            args["rules"] = protocol.load(args["rules"])
        payload = archive.canon(fit(**args))
        with output.open("xb") as f:
            f.write(payload+b"\n")


if __name__=="__main__":
    main()
