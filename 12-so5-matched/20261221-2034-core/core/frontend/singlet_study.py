"""S1 sample-only entry point. All sizes, bridges and sampling streams are fixed."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout
import io
from hashlib import sha256
import os
from pathlib import Path

from . import analysis, archive, config, protocol, physical_study as pp

ARMS = [(n, length, "base", 32 if n == 2 else 96)
        for length in (192, 384) for n in (2, 3)] + [
            (3, 384, "strong", 64), (3, 384, "off", 64)]
ALPHA = {"base": .25, "strong": 4., "off": 0.}


def settings(n, length, mode):
    key = f"s1-n{n}-l{length}-{mode}"
    m = length // 2
    return config.validate(dict(pp.settings(n), task_id=key, root_seed=2026121303,
                                slices=length, bridge_weight=ALPHA[mode],
                                pairs=[[m-j, m+j] for j in range(17)]))


def manifest(solver, blas, folder=None):
    paths = dict(solver=str(solver.resolve(strict=True)), blas=str(blas.resolve(strict=True)))
    root = protocol.SOURCE
    plan = dict(schema="singlet-study/1", paths=paths, versions=config.VERSIONS,
                runtime=protocol.runtime(), tools={k: archive.digest(p) for k,p in paths.items()},
                sources={**pp._sources(), "docs/singlet_protocol.md": archive.digest(
                    root / "docs/singlet_protocol.md")}, points={})
    seen = set()
    for n, length, mode, count in ARMS:
        cfg = settings(n, length, mode)
        key = cfg["task_id"]
        table = config.static_tables(cfg)
        payload = archive.pack(table)
        if folder is not None:
            archive.atomic(folder / (key+".bin"), payload)
        streams = []
        for i in range(count):
            c = dict(cfg, chain_id=i)
            data, _, run, h = config.encode(c, config.tensors(c, table))
            if h["rng_state"] in seen:
                raise ValueError("duplicate stream")
            seen.add(h["rng_state"])
            streams.append(dict(input=sha256(data).hexdigest(), run=run, stream=h["rng_state"]))
        plan["points"][key] = dict(config=cfg, streams=streams, table=sha256(payload).hexdigest())
    return plan


def freeze(root, solver, blas):
    def write(stage):
        archive.write_json(stage/"plan.json", manifest(solver, blas, stage))
        return archive.digest(stage/"plan.json")
    return protocol.publish(root, write)


def checked(root, pin):
    if archive.digest(root/"plan.json") != pin:
        raise ValueError("plan mismatch")
    plan = protocol.load(root/"plan.json")
    if plan != manifest(**{k:Path(v) for k,v in plan["paths"].items()}):
        raise ValueError("executable, input, source or runtime changed")
    for key, p in plan["points"].items():
        if archive.digest(root/(key+".bin")) != p["table"]:
            raise ValueError("changed static tables")
    return plan


def source(root, key, i):
    return root/"runs"/f"{key}-{i:04d}"


def terminal(root, plan, pin, key, i):
    folder = source(root,key,i)
    meta, chain, blocks, series = analysis._load(folder)
    logs = {p.name:archive.digest(p) for p in sorted((folder/"logs").glob("*.json"))}
    attempt = chain["attempt"]+".json"
    log = protocol.load(folder/"logs"/attempt)
    point = plan["points"][key]
    spec = point["streams"][i]
    cfg = dict(point["config"],chain_id=i)
    if (meta["config"] != cfg or meta["versions"] != plan["versions"]
            or meta["arrays"]["rng_state"] != spec["stream"]
            or chain["input_sha256"] != spec["input"] or chain["run_id"] != spec["run"]
            or log["status"] != "COMPLETE" or log["exit_code"] != 0
            or log["attempt_id"] != chain["attempt"] or log["snapshot"] != pin
            or log["config_sha256"] != archive.identity(cfg) or log["threads"] != 1
            or any(log[x] != chain[x] for x in ("binary_sha256","blas_sha256","run_id"))
            or chain["binary_sha256"] != plan["tools"]["solver"]
            or chain["blas_sha256"] != plan["tools"]["blas"]
            or any(protocol.load(folder/"logs"/name)["status"] in ("COMPLETE","FAILED")
                   for name in logs if name != attempt)):
        raise ValueError("bad chain receipt, rerun or failed attempt")
    return dict(chain=chain, attempts=logs), blocks, series


def worker(root, plan, pin, key, i):
    from . import run
    folder = source(root,key,i)
    point = plan["points"][key]
    cfg = dict(point["config"],chain_id=i)
    if not (folder/"checkpoints"/"latest").exists() or archive.generation(folder)[0]["sweep"] < (
            cfg["warmup"] + 3*cfg["measure_every"]*cfg["block_length"]):
        os.environ["DQCP_SNAPSHOT"] = pin
        os.environ["DQCP_CONFIG_SHA256"] = archive.identity(cfg)
        with redirect_stdout(io.StringIO()):
            run.launch(cfg, folder, plan["paths"]["solver"], plan["paths"]["blas"],
                       frozen=(archive.read(root/(key+".bin")),point["streams"][i]["input"]))
    terminal(root,plan,pin,key,i)


def run_all(root, pin, jobs):
    if (root/"seal.json").exists():
        raise FileExistsError("already sealed")
    plan = checked(root,pin)
    todo = [(k,i) for k,p in plan["points"].items() for i in range(len(p["streams"]))]
    failed = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        work = {pool.submit(worker,root,plan,pin,k,i):(k,i) for k,i in todo}
        for j, f in enumerate(as_completed(work),1):
            try:
                f.result()
                print(j,len(work),*work[f],"complete",flush=True)
            except Exception as exc:
                failed.append(work[f])
                print(j,*work[f],repr(exc),flush=True)
    if failed:
        raise RuntimeError(f"failed registered chains: {failed}")
    seen = set()
    chains = {k:[] for k in plan["points"]}
    for k,i in todo:
        receipt,_,series = terminal(root,plan,pin,k,i)
        pp._fresh(series["field_sha256"],seen)
        chains[k].append(receipt)
    if len(seen) != 288*len(todo):
        raise ValueError("missing or duplicate fields")
    with (root/"seal.json").open("xb") as f:
        f.write(archive.canon(dict(plan=pin,chains=chains,distinct_fields=len(seen)))+b"\n")
    return archive.digest(root/"seal.json")


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    subs = a.add_subparsers(required=True)
    for name, fn in (("freeze",freeze),("run",run_all)):
        p = subs.add_parser(name)
        p.set_defaults(fn=fn)
        p.add_argument("root",type=Path)
        if fn is freeze:
            p.add_argument("solver",type=Path)
            p.add_argument("blas",type=Path)
        else:
            p.add_argument("pin")
            p.add_argument("--jobs",type=int,default=16)
    opt = vars(a.parse_args())
    print(opt.pop("fn")(**opt))
