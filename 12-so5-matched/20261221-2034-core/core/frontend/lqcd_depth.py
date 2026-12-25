"""LQ1 independent shorter-depth holdout. No spectra or training data are read."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
import time

import numpy as np

from . import archive, config, physical, physical_study as pp, protocol, rng


SCHEMA = "lq1-depth/1"
SIZES = (8, 12)
CHAINS = 16
# Use the exact original binaries and BLAS for this comparison.
PP1_TOOLS = dict(
    solver="4dea633be4e2a6ffc4b135b1c271e988b0c6e597e621c8639ffdc8cdf572b7ce",
    fields="3014eff8dfeebeb1007a38b04acfe421aeaf6686268b8df2f2193c96a39106e4",
    spot="aa1cd5c8d8656d40ed6a005b79ca537c21b0fed4cebe756fd3683340a316f47b",
    blas="2a5b4c1a6311873c59132b2ceaaf3c26258a17350b7cd27ea8782a47e3322981",
)


def settings(n):
    return config.validate(dict(pp.settings(n), slices=192, root_seed=2026121302,
                                task_id=f"lq1-depth-n{n}-l192",
                                pairs=[[96-j, 96+j] for j in range(17)]))


def _points(root, write):
    # Compare complete PCG64 initial states, independently of the choice of labels.
    seen = {rng.initial_state(c["root_seed"], c["task_id"], i).tobytes()
            for c in map(pp.settings, pp.SIZES) for i in range(pp.CHAINS)}
    points = {}
    for n in SIZES:
        cfg = settings(n)
        tables = config.static_tables(cfg)
        raw = archive.pack(tables)
        path = root/f"n{n}.bin"
        if write:
            archive.atomic(path, raw)
        elif path.read_bytes() != raw:
            raise ValueError("changed static tables")
        streams = []
        for i in range(CHAINS):
            chain = dict(cfg, chain_id=i)
            data = config.tensors(chain, tables)
            state = data["rng_state"].tobytes()
            if state in seen:
                raise ValueError("duplicate PP1 or LQ1 stream")
            seen.add(state)
            payload, _, run, hashes = config.encode(chain, data)
            streams.append(dict(input=sha256(payload).hexdigest(), run=run, stream=hashes["rng_state"]))
        points[str(n)] = dict(config=cfg, tables=sha256(raw).hexdigest(), streams=streams,
                              train=[], hold=list(range(CHAINS)))
    return points


def _sources():
    key = "docs/lqcd_protocol.md"
    return {**pp._sources(), key: archive.digest(protocol.SOURCE/key)}


def _tools(paths):
    if {k: archive.digest(p) for k, p in paths.items()} != PP1_TOOLS:
        raise ValueError("not the frozen PP1 tools")


def freeze(root, solver, blas):
    solver = str(Path(solver).resolve(strict=True))
    paths = dict(solver=solver, fields=solver+"_fields", spot=solver+"_spot",
                 blas=str(Path(blas).resolve(strict=True)))
    _tools(paths)

    def write(stage):
        plan = dict(schema=SCHEMA, versions=config.VERSIONS, operators=physical.NAMES,
                    paths=paths, tools=PP1_TOOLS, sources=_sources(),
                    runtime=protocol.runtime(), points=_points(stage, True))
        archive.write_json(stage/"plan.json", plan)
        return archive.digest(stage/"plan.json")
    return protocol.publish(root, write)


def inspect(root, pin, *, sampling=True):
    if archive.digest(root/"plan.json") != pin:
        raise ValueError("wrong depth plan digest")
    plan = protocol.load(root/"plan.json")
    if (plan["schema"] != SCHEMA or plan["versions"] != config.VERSIONS
            or plan["operators"] != physical.NAMES or plan["tools"] != PP1_TOOLS
            or plan["points"] != _points(root, False)):
        raise ValueError("depth inputs, assignments or tools changed")
    if sampling:
        _tools(plan["paths"])
        if plan["runtime"] != protocol.runtime() or plan["sources"] != _sources():
            raise ValueError("depth source or runtime changed")
    return plan


def run_local(root, pin, jobs):
    plan = inspect(root, pin)
    if (root/"seal.json").exists() or jobs < 1:
        raise ValueError("need an unsealed study and positive job count")
    start = time.monotonic()
    failed = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        pending = {pool.submit(pp._worker, root, plan, pin, n, i): (n, i)
                   for i in range(CHAINS) for n in SIZES}
        for j, task in enumerate(as_completed(pending), 1):
            n, i = pending[task]
            try:
                sample, replay = task.result()
                msg = f"complete sample_s={sample:.2f} replay_s={replay:.2f}"
            except Exception as exc:
                msg = f"failed {exc!r}"
                failed.append((n, i))
            print(f"{j}/{len(pending)} N={n} chain={i} wall={time.monotonic()-start:.1f} {msg}",
                  flush=True)
    if failed:
        raise RuntimeError(f"unresolved attempts {failed}")


def seal(root, pin):
    plan = inspect(root, pin)
    chains, seen = {}, set()
    for n in SIZES:
        records = []
        for i in range(CHAINS):
            record, row, _ = pp._receipt(root, plan, pin, n, i)
            pp._fresh(row[3]["field_sha256"], seen)
            records.append(record)
        chains[str(n)] = records
    data = dict(plan=pin, chains=chains, distinct_fields=len(seen))
    path = root/"seal.json"
    with path.open("xb") as f:
        f.write(archive.canon(data)+b"\n")
    return archive.digest(path)


def _verified(root, pin, seal_pin):
    plan = inspect(root, pin, sampling=False)
    path = root/"seal.json"
    if archive.digest(path) != seal_pin:
        raise ValueError("wrong depth seal digest")
    sealed = protocol.load(path)
    if (sealed["plan"] != pin or set(sealed["chains"]) != set(plan["points"])
            or any(len(records) != CHAINS for records in sealed["chains"].values())):
        raise ValueError("seal does not cover the registered chains")
    return plan, sealed


def load_depth(root, pin, seal, n):
    """Rebuild the requested size from the sealed run, independent of any export.

    Return (real symmetric weighted numerators, denominators) in chain ID order.
    The unprojected time axis includes equal time at index 0. No division here.
    """
    root = Path(root).resolve(strict=True)
    if n not in SIZES:
        raise ValueError("unregistered size")
    plan, sealed = _verified(root, pin, seal)
    _, raw = pp._read_size(root, plan, pin, sealed, n, set())
    x = raw["tensor_T"].sum(axis=1).real
    return .5*(x+x.swapaxes(-1, -2)), raw["weight"].sum(axis=1)


def export(root, pin, seal_pin):
    plan, sealed = _verified(root, pin, seal_pin)

    def write(stage):
        seen = set()
        for n in SIZES:
            info, raw = pp._read_size(root, plan, pin, sealed, n, seen)
            np.savez_compressed(stage/f"n{n}_blocks.npz", **raw)
            archive.write_json(stage/f"n{n}_checks.json", info)
        if len(seen) != sealed["distinct_fields"]:
            raise ValueError("wrong field count")
        files = {p.name: archive.digest(p) for p in sorted(stage.iterdir())}
        report = dict(schema=SCHEMA, plan=pin, seal=seal_pin, files=files,
                      runtime=protocol.runtime(), status="LQ1_DEPTH_HOLDOUT_ONLY")
        archive.write_json(stage/"report.json", report)
        digest = archive.digest(stage/"report.json")
        archive.atomic(stage/"COMPLETE", digest.encode())
        return digest
    return protocol.publish(root/"results", write)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for cmd in ("freeze", "run", "seal", "export"):
        p = commands.add_parser(cmd)
        p.add_argument("root", type=Path)
        if cmd == "freeze":
            p.add_argument("solver", type=Path)
            p.add_argument("blas", type=Path)
        else:
            p.add_argument("pin")
        if cmd == "run":
            p.add_argument("--jobs", type=int, default=1)
        if cmd == "export":
            p.add_argument("seal_pin")
    args = vars(parser.parse_args())
    action = args.pop("action")
    root = args["root"] = args["root"].resolve()
    if protocol.SOURCE in (root, *root.parents):
        parser.error("store study outside source")
    result = {"freeze": freeze, "run": run_local, "seal": seal, "export": export}[action](**args)
    if result:
        print(result)


if __name__ == "__main__":
    main()
