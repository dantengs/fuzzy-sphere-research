"""PP1 local freeze, sample, replay, seal and analyze. No spectral input or tuning flags."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
import csv
from hashlib import sha256
import io
import os
from pathlib import Path
import time

import numpy as np

from . import analysis, archive, config, physical, physical_statistics as stats, protocol, remeasure


SIZES = (8,12)
CHAINS, TRAIN = 384,128
PLAN = "physical-study/1"
STATUS = "PP1_PAIRED_FINITE_TIME_ONLY"


def settings(n):
    """Same dimensionless time grid and budget, no historical input."""
    return config.validate(dict(n=n,g=1.,dt=1/25,slices=384,warmup=1024,
        block_length=96,measure_every=2,checkpoint_every=800,trace=1,
        pairs=[[192-j,192+j] for j in range(17)],relatives=list(range(0,n,2)),
        root_seed=stats.SEED,task_id=f"physical-pp1-n{n}",chain_id=0,
        init_mode="gaussian",step=.3,collective_step=.25,bridge_geometry="orbital_rotating",
        bridge_weight=.25,bridge_theta0=.9,target=.45,max_condition=1e10,
        max_residual=1e-11,dd_threshold=400))


def _point(cfg,tables):
    streams = []
    for cid in range(CHAINS):
        current = dict(cfg,chain_id=cid)
        data = config.tensors(current,tables)
        payload,_,run,hashes = config.encode(current,data)
        streams.append(dict(input=sha256(payload).hexdigest(),run=run,stream=hashes["rng_state"]))
    order = sorted(range(CHAINS),key=lambda i:
                   sha256(("pp1-split/"+streams[i]["stream"]).encode()).digest())
    return dict(config=cfg,streams=streams,train=order[:TRAIN],hold=order[TRAIN:],
                tables=sha256(archive.pack(tables)).hexdigest())


def _sources():
    root = protocol.SOURCE
    files = ["Makefile","tests/fields.cpp","tests/spot.cpp","docs/physical_protocol.md"]
    files.extend(str(p.relative_to(root).as_posix()) for p in (root/"backend").glob("*.*")
                 if p.suffix in (".cpp",".hpp"))
    return {k:archive.digest(root/k) for k in sorted(files)}


def freeze(root,solver,blas):
    """Pin inputs and tools before any native process is started."""
    solver = str(solver.resolve(strict=True))
    paths = dict(solver=solver,fields=solver+"_fields",spot=solver+"_spot",
                 blas=str(blas.resolve(strict=True)))
    def write(stage):
        tool = {k:archive.digest(p) for k,p in paths.items()}
        plan = dict(schema=PLAN,runtime=protocol.runtime(),versions=config.VERSIONS,
                    paths=paths,tools=tool,sources=_sources(),operators=physical.NAMES,points={})
        for n in SIZES:
            cfg = settings(n)
            tables = config.static_tables(cfg)
            archive.atomic(stage/f"n{n}.bin",archive.pack(tables))
            plan["points"][str(n)] = _point(cfg,tables)
        _unique(plan)
        archive.write_json(stage/"plan.json",plan)
        return archive.digest(stage/"plan.json")
    return protocol.publish(root,write)


def _unique(plan):
    rows = [x for p in plan["points"].values() for x in p["streams"]]
    for key in ("run","input","stream"):
        if len(set(r[key] for r in rows))!=len(SIZES)*CHAINS:
            raise ValueError("duplicate/missing registered "+key)


def inspect(root,pin,*,tools=True):
    if archive.digest(root/"plan.json")!=pin:
        raise ValueError("wrong pre-sampling plan digest")
    plan = protocol.load(root/"plan.json")
    if (plan["schema"]!=PLAN or plan["runtime"]!=protocol.runtime() or
            plan["versions"]!=config.VERSIONS or plan["sources"]!=_sources() or
            plan["operators"]!=physical.NAMES or set(plan["points"])!=set(map(str,SIZES))):
        raise ValueError("changed PP1 source, runtime or geometry")
    if tools and {k:archive.digest(p) for k,p in plan["paths"].items()}!=plan["tools"]:
        raise ValueError("executable or BLAS changed")
    _unique(plan)
    for n in SIZES:
        cfg = settings(n)
        tables = archive.read(root/f"n{n}.bin")
        if (_point(cfg,tables)!=plan["points"][str(n)] or
                archive.pack(tables)!=archive.pack(config.static_tables(cfg))):
            raise ValueError("static table, assignment or input changed")
    return plan


def _job(root,n,cid):
    tag = f"n{n}-{cid:04d}"
    return root/"runs"/tag,root/"probes"/tag


def _chain(folder,plan,pin,n,cid):
    meta,identity,blocks,series = analysis._load(folder)
    point = plan["points"][str(n)]
    entry = point["streams"][cid]
    cfg = dict(point["config"],chain_id=cid)
    logpath = folder/"logs"/(identity["attempt"]+".json")
    log = protocol.load(logpath)
    env = plan["runtime"]
    if (meta["config"]!=cfg or meta["versions"]!=config.VERSIONS or
            identity["input_sha256"]!=entry["input"] or identity["run_id"]!=entry["run"] or
            meta["arrays"]["rng_state"]!=entry["stream"] or
            identity["binary_sha256"]!=plan["tools"]["solver"] or
            identity["blas_sha256"]!=plan["tools"]["blas"] or
            log["status"]!="COMPLETE" or log["exit_code"]!=0 or log["snapshot"]!=pin or
            log["config_sha256"]!=archive.identity(cfg) or log["attempt_id"]!=identity["attempt"]
            or log["python"].split()[0]!=env["python"] or log["numpy"]!=env["numpy"]
            or log["scipy"]!=env["scipy"] or meta["numpy"]!=env["numpy"]
            or "benchmark_coretype" in log or log["threads"]!=1
            or any(log[k]!=identity[k] for k in ("binary_sha256","blas_sha256","run_id"))):
        raise ValueError("wrong registered chain, environment or terminal attempt")
    return meta,identity,blocks,series,log


def _worker(root,plan,pin,n,cid):
    from . import run
    folder,dest = _job(root,n,cid)
    point = plan["points"][str(n)]
    cfg = dict(point["config"],chain_id=cid)
    paths = plan["paths"]
    latest = folder/"checkpoints"/"latest"
    done = False
    if latest.exists():
        receipt,_ = archive.generation(folder)
        done = receipt["sweep"]==cfg["warmup"]+3*cfg["block_length"]*cfg["measure_every"]
    if not done:
        os.environ["DQCP_SNAPSHOT"] = pin
        os.environ["DQCP_CONFIG_SHA256"] = archive.identity(cfg)
        frozen = archive.read(root/f"n{n}.bin"),point["streams"][cid]["input"]
        with redirect_stdout(io.StringIO()):
            run.launch(cfg,folder,paths["solver"],paths["blas"],frozen=frozen)
    *_,log = _chain(folder,plan,pin,n,cid)
    if not dest.exists():
        remeasure.remeasure(folder,dest,physical=True,fields=paths["fields"],
                            spot=paths["spot"],blas=paths["blas"])
    if (dest/"COMPLETE").read_text()!=archive.digest(dest/"report.json"):
        raise ValueError("incomplete probe")
    return log["wall_s"],protocol.load(dest/"report.json")["elapsed_s"]


def run_local(root,pin,jobs):
    plan = inspect(root,pin)
    if jobs<1:
        raise ValueError("use a positive job count")
    start = time.monotonic()
    failures = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        pending = {pool.submit(_worker,root,plan,pin,n,i):(n,i)
                   for i in range(CHAINS) for n in SIZES}
        for num,task in enumerate(as_completed(pending),1):
            n,i = pending[task]
            try:
                t,r = task.result()
                status = f"complete sample_s={t:.2f} replay_s={r:.2f}"
            except Exception as exc:
                failures.append((n,i))
                status = f"failed {exc!r}"
            print(f"{num}/{len(pending)} N={n} chain={i} wall={time.monotonic()-start:.1f} {status}",
                  flush=True)
    if failures:
        raise RuntimeError(f"unresolved attempts {failures}")


def _probe(folder,row,plan):
    meta,chain,_,series,_ = row
    report = folder/"report.json"
    digest = archive.digest(report)
    if digest!=(folder/"COMPLETE").read_text():
        raise ValueError("corrupted probe receipt")
    r = protocol.load(report)
    cfg = meta["config"]
    spec = r["spec"]
    expected = dict(schema=physical.SCHEMA,operators=physical.NAMES,
                    config={k:v for k,v in cfg.items() if k not in analysis.STREAM},
                    versions=config.VERSIONS,pairs=cfg["pairs"],shift=0,promote=False,
                    tables={k:v for k,v in meta["arrays"].items() if k in
                            ("u_hat","rho","bridges","w_anti","w0","op_row","op_value")},
                    runtime=plan["runtime"],solver=plan["tools"]["solver"],library=plan["tools"]["blas"],
                    tools={k:plan["tools"][k] for k in ("fields","spot","blas")})
    need = ({"target","weight","components","dJ","tensor_T"} | set(remeasure.OBS)
            | {"block_"+k for k in remeasure.OBS})
    if (spec!=expected or r["chain"]!=chain or r["stream"]!=meta["arrays"]["rng_state"]
            or r["measurements"]!=len(series["weight"]) or r["bridge_order_source"]!="weight_midpoint"
            or set(r["errors"])!=need or not all(0<=v<=1.e-9 for v in r["errors"].values())
            or not 0<=r["promotions"]<=r["measurements"] or not r["elapsed_s"]>0):
        raise ValueError("wrong probe provenance or incomplete native cross-check")
    data = folder/"matrices.npz"
    if archive.digest(data)!=r["sha256"]:
        raise ValueError("probe measurement digest mismatch")
    return digest,r


def _receipt(root,plan,pin,n,i):
    folder,dest = _job(root,n,i)
    if folder.resolve(strict=True)!=folder or dest.resolve(strict=True)!=dest:
        raise ValueError("redirected chain directory")
    row = _chain(folder,plan,pin,n,i)
    digest,r = _probe(dest,row,plan)
    attempts = {p.name:archive.digest(p) for p in sorted((folder/"logs").glob("*.json"))}
    record = dict(probe=digest,chain=row[1],attempts=attempts)
    return record,row,r


def _fresh(fields,seen):
    values = set(np.ascontiguousarray(fields).view("V32").ravel().tolist())
    if not values.isdisjoint(seen):
        raise ValueError("same measurement field on different chains")
    seen.update(values)


def seal(root,pin):
    plan = inspect(root,pin)
    result = dict(plan=pin,chains={})
    seen = set()
    for n in SIZES:
        entries = []
        for i in range(CHAINS):
            receipt,row,_ = _receipt(root,plan,pin,n,i)
            _fresh(row[3]["field_sha256"],seen)
            entries.append(receipt)
        result["chains"][str(n)] = entries
    result["distinct_fields"] = len(seen)
    path = root/"seal.json"
    with path.open("xb") as out:
        out.write(archive.canon(result)+b"\n")
    return archive.digest(path)


def _block_shift(x,weights):
    """Paired B3-B1 diagnostic on complete independent chains."""
    def delta(a,b):
        mean = a/b
        return mean[...,2]-mean[...,0]
    tot,w = x.sum(0),weights.sum(0)
    drops = delta(tot-x,w-weights)
    return dict(value=float(delta(tot,w)),se=float(np.std(drops)*np.sqrt(len(x)-1)))


def _matrices(folder,cfg,series,blocks):
    """Average magnetic components, then weight once. Check original 00 again."""
    count = cfg["block_length"]
    w = series["weight"]
    out = {}
    with np.load(folder/"matrices.npz",allow_pickle=False) as data:
        if (set(data.files)!=set(physical.NAMES)|{"weight","field_sha256"} or len(data.files)!=4
                or any(not np.array_equal(data[k],series[k]) for k in ("weight","field_sha256"))):
            raise ValueError("probe has wrong weights, field order or channels")
        for name,k,nm in (("dJ",4,5),("tensor_T",6,1)):
            y = data[name]
            d = len(physical.NAMES[name])
            if (y.dtype!=np.dtype("<c16") or y.shape!=(3*count,17,nm,d,d)
                    or not np.isfinite(y).all()):
                raise ValueError("wrong shape, type or nonfinite matrix")
            x = y.mean(2)
            sums = np.einsum("ij,ijtab->itab",w.reshape(3,count),x.reshape(3,count,17,d,d))
            for j,block in enumerate(analysis.BLOCKS):
                remeasure._compare({},name,sums[j,:,0,0],blocks[block]["spin"][:,k])
            out[name] = sums,x[:,8,0,0].real
    return out


def _read_size(root,plan,pin,sealed,n,seen):
    point = plan["points"][str(n)]
    order = point["train"]+point["hold"]
    evidence,weights,times = [],[],[]
    rows = {k:[] for k in physical.NAMES}
    values = {k:[] for k in (*physical.NAMES,"energy","m2")}
    series = {k:[] for k in values}
    attempts = {}
    for i in order:
        record,row,r = _receipt(root,plan,pin,n,i)
        if record!=sealed["chains"][str(n)][i]:
            raise ValueError("chain or probe changed after sealing")
        meta,_,blocks,data,log = row
        folder,dest = _job(root,n,i)
        _fresh(data["field_sha256"],seen)
        w = data["weight"]
        weights.append(w.reshape(3,-1).sum(1))
        total = 0.
        for a in record["attempts"]:
            rec = protocol.load(folder/"logs"/a)
            key = rec["status"]
            attempts[key] = attempts.get(key,0)+1
            total += rec.get("wall_s",0.)
        times.append((total,r["elapsed_s"]))
        mat = _matrices(dest,meta["config"],data,blocks)
        autocorr = {}
        for key in values:
            if key in mat:
                matrix,y = mat[key]
                rows[key].append(matrix)
            else:
                y = data[key].real
            series[key].append(y)
            values[key].append((w*y).reshape(3,-1).sum(1))
            autocorr[key] = analysis._autocorrelation(w*(y-np.dot(y,w)/w.sum()))
        evidence.append(dict(chain=i,times=times[-1],promoted=r["promotions"],
                             errors=r["errors"],autocorrelation=autocorr,accept=data["accept"].mean(),
                             weight_kish=analysis._kish(w)))
    weights = np.stack(weights)
    sample,replay = np.sum(times,axis=0)
    diagnostics = dict(role_order=order,per_chain=evidence,attempts=attempts,
                       sample_s=sample,replay_s=replay,cost_factor=sample/(sample+replay),
                       chain_weight_kish=analysis._kish(weights.sum(1)),
                       block_shift={k:_block_shift(np.stack(v),weights) for k,v in values.items()},
                       split_rhat={k:analysis._split_rhat(v) for k,v in series.items()})
    return diagnostics,dict(weight=weights,**{k:np.stack(x) for k,x in rows.items()})


def _table(n,ch,report,cost):
    base = report["rows"]["0"]
    for name,row in report["rows"].items():
        snr = row["snr"]["value"]
        late = row["windows"][-1]
        ref = base["windows"][-1]
        gain = ((snr/base["snr"]["value"])**2 if snr and snr>0
                and base["snr"]["value"] and base["snr"]["value"]>0 else None)
        yield dict(n=n,channel=ch,method=name,primary=name==report["primary"],snr=snr,
                   snr_gain=gain,retention=row["retention"]["value"],
                   snr_gain_cost=gain*(cost if name!="0" else 1) if gain else None,
                   early=row["windows"][0]["value"],early_se=row["windows"][0]["se"],
                   late=late["value"],late_se=late["se"],
                   late_gain=(ref["se"]/late["se"])**2 if ref["se"] and late["se"] else None,
                   drift=row["drift"]["value"],drift_se=row["drift"]["se"],rms=row["rms"]["value"],
                   failed_boot_drift=row["drift"]["failed_boot"],failed_boot_snr=row["snr"]["failed_boot"],
                   warnings="|".join(row["warnings"]))


def analyze(root,pin,seal_pin,destination):
    plan = inspect(root,pin,tools=False)
    if archive.digest(root/"seal.json")!=seal_pin:
        raise ValueError("unrecognized data seal")
    sealed = protocol.load(root/"seal.json")
    if sealed["plan"]!=pin:
        raise ValueError("wrong seal for plan")

    def write(stage):
        table,seen = [],set()
        for n in SIZES:
            info,raw = _read_size(root,plan,pin,sealed,n,seen)
            counts = stats.masks(n,TRAIN,CHAINS-TRAIN)
            np.savez_compressed(stage/f"n{n}_blocks.npz",**raw)
            w = raw["weight"].sum(1)
            for ch in physical.NAMES:
                x = raw[ch].sum(1)
                avg = x.sum(0)/w.sum()
                info[ch] = dict(max_imag=float(abs(avg.imag).max()),
                                max_asymmetry=float(abs(avg-avg.swapaxes(-1,-2)).max()))
                c = .5*(x.real+x.real.swapaxes(-1,-2))
                result,samples = stats.analyze(ch,c,w,counts)
                table.extend(_table(n,ch,result,info["cost_factor"]))
                archive.write_json(stage/f"n{n}_{ch}.json",result)
                np.savez_compressed(stage/f"n{n}_{ch}.npz",**samples)
                del samples
            archive.write_json(stage/f"n{n}_checks.json",stats._clean(info))
        if len(seen)!=sealed["distinct_fields"]:
            raise ValueError("unexpected field count")
        with (stage/"summary.csv").open("x",encoding="utf-8",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
        receipts = {p.name:archive.digest(p) for p in sorted(stage.iterdir())}
        archive.write_json(stage/"report.json",dict(status=STATUS,plan=pin,seal=seal_pin,files=receipts))
        key = archive.digest(stage/"report.json")
        archive.atomic(stage/"COMPLETE",key.encode())
        return key
    return protocol.publish(destination,write,root)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action",required=True)
    for cmd in ("freeze","run","seal","analyze"):
        p = sub.add_parser(cmd)
        p.add_argument("root",type=Path)
        if cmd=="freeze":
            p.add_argument("solver",type=Path)
            p.add_argument("blas",type=Path)
        else:
            p.add_argument("pin")
        if cmd=="run":
            p.add_argument("--jobs",type=int,default=1)
        if cmd=="analyze":
            p.add_argument("seal_pin")
            p.add_argument("destination",type=Path)
    opts = vars(parser.parse_args())
    action = opts.pop("action")
    opts["root"] = opts["root"].resolve()
    if protocol.SOURCE in (opts["root"],*opts["root"].parents):
        parser.error("store study outside the source tree")
    result = {"freeze":freeze,"run":run_local,"seal":seal,"analyze":analyze}[action](**opts)
    if result:
        print(result)


if __name__=="__main__":
    main()
