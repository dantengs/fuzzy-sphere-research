"""Check a frozen multi-point plan. Submission and analysis are explicit modes."""
import argparse
import json
import os
from pathlib import Path
import re

from . import analysis, submit
from .archive import digest, write_json
from .frozen import frozen_config
from .rng import initial_state


_RECORD = "campaign.json"


def _release(release, blas):
    manifest = release/"freeze.sha256"
    snapshot = digest(manifest)
    verified = {}
    for line in manifest.read_text(encoding="utf8").splitlines():
        path = (release/line[66:]).resolve(strict=True)
        if (line[64:66]!="  " or path in verified or
                (path!=blas and release not in path.parents) or digest(path)!=line[:64]):
            raise ValueError("invalid frozen manifest or file checksum")
        verified[path] = line[:64]
    exe = release/"build"/"dqcp_cpu"
    if any(path not in verified for path in (exe,blas,release/"src"/"cluster"/"chain.sbatch")):
        raise ValueError("missing frozen executable, worker or BLAS")
    return dict(release_sha256=snapshot,binary_sha256=verified[exe],blas_sha256=verified[blas])


def _preflight(release, blas, plan):
    if (not isinstance(plan,dict) or set(plan)!={"points"} or
            not isinstance(plan["points"],list) or not plan["points"]):
        raise ValueError("expected a nonempty points array")
    binding = _release(release,blas)
    points, configs, streams = {}, [], set()
    for point in plan["points"]:
        if not isinstance(point,dict) or set(point)!={"config","chains"}:
            raise ValueError("each point requires config and chains")
        name, chains = point["config"], point["chains"]
        if not isinstance(name,str) or not re.fullmatch(r"[A-Za-z0-9_-][A-Za-z0-9_.-]*\.json",name):
            raise ValueError("expected a frozen configuration filename")
        if not isinstance(chains,list) or not chains or any(type(c)!=int or c<0 for c in chains):
            raise ValueError("expected nonnegative chain IDs")
        cfg, checksum = frozen_config(release,release/"src"/"configs"/name,binding["release_sha256"])
        params = {k:v for k,v in cfg.items() if k not in analysis.STREAM}
        label = Path(name).stem
        if label.casefold() == _RECORD:
            raise ValueError(f"point output conflicts with {_RECORD}")
        if label.casefold() in {p.casefold() for p in points} or params in configs:
            raise ValueError("duplicate parameter point")
        configs.append(params)
        for c in chains:
            state = initial_state(cfg["root_seed"],cfg["task_id"],c).tobytes()
            if state in streams:
                raise ValueError("duplicate chain stream")
            streams.add(state)
        points[label] = dict(config=name,chains=chains,config_sha256=checksum,cfg=cfg)
    return dict(binding,points=points)


def _analyze(folder, point, binding):
    folders = [folder/f"chain-{c}" for c in point["chains"]]
    for chain,path in zip(point["chains"],folders):
        meta = json.loads((path/"input.json").read_text(encoding="utf8"))
        if path.resolve()!=path or meta["config"]!=dict(point["cfg"],chain_id=chain):
            raise ValueError(f"unexpected configuration or stream in {path}")
    report = analysis.analyze(folders)
    for source in report["chains"]:
        if any(source[k]!=binding[k] for k in ("binary_sha256","blas_sha256")):
            raise ValueError(f"wrong executable or BLAS in {folder}")
    return report


def campaign(release, blas, out, plan, *, mode="dry-run", node=None, expected_snapshot=None):
    if mode not in ("dry-run","submit","analyze"):
        raise ValueError("unknown campaign mode")
    release, blas = Path(release).resolve(strict=True), Path(blas).resolve(strict=True)
    if mode!="analyze" and os.path.lexists(out):
        raise FileExistsError(out)
    out = Path(out).resolve()
    if any(p==out or p in out.parents for p in (submit.SOURCE,release)):
        raise ValueError("keep results outside the source and release")
    binding = _preflight(release,blas,plan)
    if expected_snapshot is not None and binding["release_sha256"] != expected_snapshot:
        raise ValueError("release changed after plan verification")
    record = out/_RECORD
    points = binding["points"]
    if mode=="submit":
        out.mkdir(parents=True,exist_ok=False)
        write_json(record,binding)
        for label,point in points.items():
            submit.submit(argparse.Namespace(command="run",release=release,blas=blas,out=out/label,
                node=node,config=point["config"],chains=point["chains"],legacy=None,
                expected_snapshot=binding["release_sha256"]))
    elif mode=="analyze":
        if json.loads(record.read_text(encoding="utf8"))!=binding:
            raise ValueError("campaign plan or release mismatch")
        reports = {label:_analyze(out/label,p,binding) for label,p in points.items()}
        return dict(binding,reports=reports)
    return binding


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("release","blas","out","plan"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--node")
    group = parser.add_mutually_exclusive_group()
    for mode in ("submit","analyze"):
        group.add_argument("--"+mode,dest="mode",action="store_const",const=mode)
    args = parser.parse_args()
    result = campaign(args.release,args.blas,args.out,json.loads(args.plan.read_text(encoding="utf8")),
                      mode=args.mode or "dry-run",node=args.node)
    if args.mode!="submit":
        print(json.dumps(result,allow_nan=False,indent=2))


if __name__=="__main__":
    main()
