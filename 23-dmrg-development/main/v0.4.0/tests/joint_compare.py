"""Postprocess matched pairs after the independent verification processes finish."""
import argparse
import json
from pathlib import Path
from baseline import compare


def summarize(folder,archive):
    data = json.loads((folder/"verified.json").read_bytes())
    gate = compare(data,archive)
    options = data["spec"]
    manifest = folder/"checkpoints"/"generation_00000001"/"manifest.json"
    trace = json.loads(manifest.read_bytes())["history"]
    rows = [row for scan in trace for row in scan["records"]]
    if not (len(rows)==(data["N"]-1)*options["count"] and options["count"]==data["sweeps"]):
        raise ValueError("missing cuts")
    return dict(strict=gate["strict_pair_observables"] and max(data["reconstruction"])<1.e-8,
                strict_failures=gate["strict_failures"],dE=gate["energy_abs_error"],
                H=[r["H_residual"] for r in data["checks"]],
                L2=[r["L2_residual"] for r in data["checks"]],
                parity=[r["parity_residual"] for r in data["checks"]],
                local_dimensions=[r["size"] for r in rows],
                kernel_rank=[r["joint"]["rank"] for r in rows if r.get("joint")],
                kernel_s=sum(r["joint"]["kernel_seconds"] for r in rows if r.get("joint")),
                gram_s=sum(r["joint"]["gram_seconds"] for r in rows if r.get("joint")),
                components={k:sum(r[k] for r in rows) for k in ("env","setup","solve","napply")},
                loss=max(max(row.get("loss",[0.])) for row in rows),
                used=max(row.get("used",0) for row in rows),scan_s=data["scan_s"],
                body_s=sum(data["scan_s"]),last_pair_s=sum(data["scan_s"][-2:]),
                init_s=data["init_s"],dmrg_s=data["dmrg_s"],peak_kib=data["peak_kib"],
                verification=data["verification"]),options


def audit(path,archive):
    status = json.loads((path/"status.json").read_bytes())
    results = dict(status=status)
    conf = []
    for name in status["order"]:
        if name in status["failures"]:
            continue
        record,spec = summarize(path/name,archive)
        if spec["config"].pop("joint")!=(name=="joint"):
            raise ValueError("wrong mode")
        conf.append(spec)
        results[name] = record
    results["comparisons"] = None
    if len(conf)==2:
        p,q = results["p0"],results["joint"]
        if conf[0]!=conf[1]:
            raise ValueError("unmatched settings")
        if p["strict"] and q["strict"]:
            results["comparisons"] = dict(p0_over_joint={k:p[k]/q[k] for k in
                ("dmrg_s","last_pair_s","body_s","peak_kib")})
    results["settings"] = conf[0] if conf else None
    return results


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ids",nargs="+",type=int)
    p.add_argument("--archive",type=Path,required=True)
    args = p.parse_args()
    out = {i:audit(Path("pairs")/str(i),args.archive) for i in args.ids}
    print(json.dumps(out,indent=1,allow_nan=False))
