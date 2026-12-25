"""Preregister the design, collect pilot chains, lock and test on fresh streams."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from . import archive, config, design, protocol
from . import seals


def pilot(base, rules, parent, blas, out):
    protocol.check_rules(rules)
    if base["warmup"] < 1 or base["chain_id"] != 0 or base["init_mode"] != "gaussian":
        raise ValueError("start with a warmed-up Gaussian pilot template at chain 0")
    configs = design.pilot_configs(base, rules)
    return protocol.freeze(parent, blas, out, dict(stage="pilot", base=base, rules=rules, configs=configs))


def lock(folder, pin, out):
    spec,curves,sources,diagnostics = protocol.observations(folder, pin, "pilot")
    rules,base = spec["rules"],spec["base"]
    selection = design.choose(curves, spec["configs"], rules)
    accepted = any(v["status"]=="PASS" for v in selection.values())
    configs = design.production_configs(base,rules,selection) if accepted else {}
    stage = "production" if accepted else "NO_PLATEAU"
    policy = dict(stage=stage, base=base, rules=rules, selection=selection, configs=configs,
                  pilot_sha256=pin, pilot_configs=spec["configs"], pilot_sources=sources,
                  pilot_curves=seals.pack(curves), build_sha256=spec["parent_sha256"],
                  pilot_inputs=spec["inputs"],pilot_tables=spec["tables"],pilot_diagnostics=diagnostics,
                  pilot_manifest=(Path(folder)/"release"/"freeze.sha256").read_bytes().decode("utf8"))
    if accepted:
        seals.verify_policy(dict(policy,parent_sha256=pin,runtime=spec["runtime"],blas=spec["blas"]))
    return stage,protocol.freeze(Path(folder)/"release", spec["blas"], out, policy)


def _model(base):
    return dict(n=base["n"], g=base["g"], relatives=base["relatives"], versions=config.VERSIONS, unit="V0")


def _tests(fits, rules):
    return {a+"__"+b:design.compare_gaps(fits[a],fits[b],rules["z"])
            for a,b in combinations(sorted(fits),2)}


def evaluate(spec, curves):
    """Use the registered point indices only. Never scan the independent data."""
    base, rules, selection = spec["base"],spec["rules"],spec["selection"]
    configs = design.production_configs(base, rules, selection)
    names = seals.channels(base)
    if (configs!=spec["configs"] or configs.keys()!=curves.keys() or set(selection)!=set(names)
            or any(set(c)!=set(names) for c in curves.values())):
        raise ValueError("incomplete or mismatched channel or control grid")
    from .plateau import fit
    pilot_times = design._times(base)
    channels = {}
    for name in names:
        choice = selection[name]
        if choice["status"]!="PASS":
            channels[name] = dict(status="NO_PILOT_PLATEAU",gap=None,se=None)
            continue
        times = [pilot_times[i] for i in choice["indices"]]
        fits = {}
        for point,cfg in configs.items():
            # Exact grid matching. The half step doubles both indices.
            grid = design._times(cfg)
            cols = [grid.index(t) for t in times]
            fits[point] = fit(times,curves[point][name][:,cols],rules)
        checks = _tests(fits,rules)
        pilot = choice["candidates"][choice["indices"][0]]["fits"]
        selected = pilot["pilot_deep" if choice["depth"]==1 else "pilot_deeper"]
        replication = design.compare_gaps(selected,fits["base_hot"],rules["z"])
        status = "PASS"
        if any(f["status"]!="PASS" for f in fits.values()):
            status = "PLATEAU_FAILED"
        elif any(c["status"]!="PASS" for c in checks.values()):
            status = "CONTROL_MISMATCH"
        elif replication["status"]!="PASS":
            status = "PILOT_NOT_REPRODUCED"
        # Always use the same predeclared primary. Controls are never pooled.
        main = fits["base_hot"]
        channels[name] = dict(status=status,times=times,fits=fits,checks=checks,replication=replication,
                              gap=main["gap"] if status=="PASS" else None,
                              se=main["se"] if status=="PASS" else None)
    return channels


def finalize(folder, pin, out):
    spec,curves,sources,diagnostics = protocol.observations(folder, pin, "production")
    channels = evaluate(spec,curves)
    report = dict(schema="blind-results/1",plan_sha256=pin,model=_model(spec["base"]),policy=spec,
                  sources=sources,channels=channels,primary="base_hot",curves=seals.pack(curves),
                  manifest=(Path(folder)/"release"/"freeze.sha256").read_bytes().decode("utf8"),
                  diagnostics=diagnostics,
                  scope="Finite-grid effective gaps. Whole-chain sampling SE. Empirical screens only.")

    def write(work):
        path = work/"results.json"
        archive.write_json(path, report)
        checksum = archive.digest(path)
        archive.atomic(work/"COMPLETE",checksum.encode("ascii"))
        read_results(work,checksum)
        for p in work.iterdir():
            p.chmod(p.stat().st_mode & ~0o222)
        return checksum

    return protocol.publish(out,write,Path(folder).resolve())


def read_results(folder, expected_sha256):
    """Require an externally retained pin and the entire frozen panel before comparison."""
    folder = Path(folder)
    raw = (folder/"results.json").read_bytes()
    if (sha256(raw).hexdigest()!=expected_sha256
            or (folder/"COMPLETE").read_bytes()!=expected_sha256.encode("ascii")):
        raise ValueError("incomplete or changed result bundle")
    result = json.loads(raw)
    try:
        spec = result["policy"]
        if (result["schema"]!="blind-results/1" or result["model"]!=_model(spec["base"])
                or result["primary"]!="base_hot"):
            raise ValueError("wrong result format or physical model")
        pilot = seals.verify_policy(spec)
        production = seals.verify_panel(spec,result["plan_sha256"],result["manifest"],result["sources"])
        if (spec["pilot_tables"]!=spec["tables"] or
                any(pilot[k]!=production[k] for k in ("build/dqcp_cpu",spec["blas"],"src/cluster/chain.sbatch"))):
            raise ValueError("production binary changed since pilot")
        curves = seals.unpack(result["curves"],spec["configs"],spec["rules"]["chains"])
        if archive.canon(result["channels"])!=archive.canon(evaluate(spec,curves)):
            raise ValueError("frozen decisions do not reproduce")
    except (KeyError,IndexError,AttributeError,TypeError) as exc:
        raise ValueError("invalid or incomplete frozen bundle") from exc
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action",required=True)
    p = sub.add_parser("pilot")
    for k in ("base","rules","release","blas","out"):
        p.add_argument(k,type=Path)
    for name in ("submit","lock","finalize"):
        p = sub.add_parser(name)
        p.add_argument("folder",type=Path)
        p.add_argument("pin")
        if name=="submit":
            p.add_argument("--node")
        else:
            p.add_argument("out",type=Path)
    args = parser.parse_args()
    if args.action=="pilot":
        print(pilot(protocol.load(args.base),protocol.load(args.rules),args.release,args.blas,args.out))
    elif args.action=="submit":
        protocol.dispatch(args.folder,args.pin,args.node)
    elif args.action=="lock":
        stage,checksum = lock(args.folder,args.pin,args.out)
        print(stage,checksum)
    else:
        print(finalize(args.folder,args.pin,args.out))


if __name__=="__main__":
    main()
