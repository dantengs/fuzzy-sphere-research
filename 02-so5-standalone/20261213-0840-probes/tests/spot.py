"""Replay the largest-overlap-condition N8_r0 guarded sample on chain 0.

Default mode only reads the pinned oracle in OUT (or --fixtures DIR).
Explicit --legacy OLD_GUARDED extracts into unused paths in OUT. The new
files still have to match the repository manifest before any replay.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from frontend import archive, config
from frontend.operators import widths
from .fixtures import checked_bytes, verified
from .legacy import MANIFESTS, EPS, TOL, discrepancy

LIMIT = 64*EPS
PLAN = Path(__file__).resolve().parents[1]/"configs"/"n8.json"


def extract(old, out, cfg):
    for name in ("spot.npz", "spot_meta.json"):
        if os.path.lexists(out/name):
            raise FileExistsError(out/name)
    hashes = dict(MANIFESTS)
    info = json.loads(checked_bytes(old/"timing.json",hashes["timing.json"]))
    execution = json.loads(checked_bytes(old/"execution.json",hashes["execution.json"]))
    sources = {}
    for key in ("checkpoint","trace","extra"):
        name = key+".npz"
        hashes[name] = (execution if key=="extra" else info)[key+"_sha256"]
        sources[key] = BytesIO(checked_bytes(old/name,hashes[name]))
    if (any(cfg[k]!=info[k] for k in ("n","task_id","slices","warmup","measure_every","block_length"))
            or cfg["chain_id"]!=0 or cfg["root_seed"]!=info["seed"]
            or len(cfg["pairs"])!=info["pair_count"]):
        raise ValueError("unexpected fixed-field plan")
    with np.load(sources["checkpoint"],allow_pickle=False) as c, \
            np.load(sources["trace"],allow_pickle=False) as t, \
            np.load(sources["extra"],allow_pickle=False) as e:
        if c["chain_ids"].tolist()!=[0,1]:
            raise ValueError("legacy chain order")
        # parallel.py stores sweep+1 since the end of warmup. The trace and
        # extra sampling series include warmup, the measurement arrays do not.
        sweep = int(c["worst_max_condition_sweeps"][0])
        every = cfg["measure_every"]
        if not 1<=sweep<=3*cfg["block_length"]*every or sweep%every:
            raise ValueError("invalid production sweep")
        m, s = sweep//every-1, cfg["warmup"]+sweep-1
        values = dict(fields=c["worst_max_condition_fields"][0],
                      condition=c["worst_max_condition_scores"][:1],
                      dd=t["dd_flags"][m,:1].astype("u1"),
                      collective_accept=e["collective_accept"][s,:1].astype("u1"),
                      target=t["target"][s,:1],weight=c["series_weight"][0,m:m+1],
                      energy=c["series_energy"][0,m:m+1],m2=c["series_m2"][0,m:m+1],
                      singlet_one=t["singlet_one_point"][m,0],
                      singlet_two=t["singlet_two_point"][m,0])
        if not np.array_equal(values["weight"],e["reweight"][s,:1]):
            raise ValueError("inconsistent weight at selected sweep")
        for name,_ in widths(cfg["n"]):
            values["pair_"+name] = t["pair_"+name][m,0]
            values["M_"+name] = e["M_"+name][m,0]
    if (values["fields"].dtype!=np.dtype("<f8") or values["fields"].shape!=(cfg["slices"],960)
            or any(not np.isfinite(x).all() for x in values.values())):
        raise ValueError("invalid archived field or observations")
    data = BytesIO()
    np.savez_compressed(data,**values)
    payload = data.getvalue()
    meta = dict(config=cfg,legacy_job=info["job"],legacy_sha256=hashes,
        production_sweep=sweep,measurement_index=m,global_sweep=s+1,chain_id=0,
        field_key="worst_max_condition_fields[0]",sha256=sha256(payload).hexdigest())
    with (out/"spot.npz").open("xb") as f:
        f.write(payload)
    with (out/"spot_meta.json").open("xb") as f:
        f.write(json.dumps(meta,sort_keys=True,indent=2,allow_nan=False).encode()+b"\n")


def compare(data, ref, cfg):
    actual = {k:data[k] for k in ("condition","dd","energy","m2","weight","target",
                                  "singlet_one","singlet_two")}
    first = 0
    for i,(name,width) in enumerate(widths(cfg["n"])):
        actual["pair_"+name] = data["spin"][:,i]
        actual["M_"+name] = data["components"][:,first:first+width]
        first += width
    if first!=22 or set(actual)!=set(ref)-{"fields","collective_accept"}:
        raise ValueError("incomplete fixed-field coverage")
    rows = {}
    for key,x in actual.items():
        y = ref[key]
        row = rows[key] = discrepancy(key,x,y)
        row["within_legacy_tolerance"] = row["passed"]
        row["passed"] = row["exact"] or (not row["required_exact"] and row["max_scaled"]<=LIMIT)
        idx = tuple(row.get("worst_index",[0]*x.ndim))
        row.update(new=[float(x[idx].real),float(x[idx].imag)],
                   old=[float(y[idx].real),float(y[idx].imag)])
        if key.startswith(("pair_","M_")) or key=="singlet_two":
            row["pair"] = cfg["pairs"][idx[0]]
            if key.startswith(("pair_tensor","M_tensor","pair_dT","M_dT")):
                row["G_norm_fourth_power"] = float(data["tensor_scale"][idx[0]])
        if key.startswith("M_"):
            row["magnetic_number"] = idx[1]-x.shape[1]//2
    failures = [k for k,v in rows.items() if not v["passed"]]
    diagnostics = {k:data[k][0].item() for k in ("condition","dd","refined","spread",
                                                 "projector_residual","qr_residual")}
    diagnostics["bridge_order"] = "midpoint" if ref["collective_accept"][0] else "forward"
    notes = ["The same binary64 field is used with no RNG draws or acceptance decisions.",
             "Structure factors and spin one-point values were stored only as weighted block sums.",
             "The condition number is a binary64 overlap diagnostic before any Green refinement."]
    if diagnostics["dd"]:
        notes.append("Refinement uses binary128 here and double-double in v2. The old archive "
                     "has no Green matrices to isolate upstream rounding from Wick contractions.")
    if diagnostics["refined"]:
        notes.append("The guarded tensor contractions use long double when G's fourth-power scale "
                     "is large relative to a component or mean. This ratio is not an error bound.")
    if failures:
        notes.append("The reported worst indices use zero-based axes. Differences at a fixed field "
                     "cannot be explained by Monte Carlo noise. No precision threshold was relaxed.")
    return dict(passed=not failures,failures=failures,values=rows,diagnostics=diagnostics,
                arrays=len(rows),exact=sum(v["exact"] for v in rows.values()),
                max_scaled_in_eps=max((v["scaled_in_eps"],k) for k,v in rows.items()),
                max_abs=max((v["max_abs"],k) for k,v in rows.items()),
                within_legacy_tolerance=all(v["within_legacy_tolerance"] for v in rows.values()),
                notes=notes)


def run(out, exe, blas, legacy=None, fixtures=None):
    if fixtures is not None and legacy is not None:
        raise ValueError("choose a fixture directory or explicit legacy extraction")
    out.mkdir(parents=True,exist_ok=True)
    cfg = config.validate(json.loads(PLAN.read_text()))
    if legacy is not None:
        extract(legacy,out,cfg)
    snapshot = verified(fixtures if fixtures is not None else out, spot_only=True)
    meta = json.loads(snapshot["spot_meta.json"])
    if (meta["config"]!=cfg
            or any(meta["legacy_sha256"][k]!=v for k,v in MANIFESTS.items())):
        raise ValueError("invalid or incompatible fixed-field fixture")
    with np.load(BytesIO(snapshot["spot.npz"]),allow_pickle=False) as raw:
        ref = {k:raw[k] for k in raw.files}
    report = dict(passed=False,fixture=meta,versions=config.VERSIONS,job=os.getenv("SLURM_JOB_ID"),
                  fixture_source="legacy_extraction" if legacy is not None else "fixed",
                  binary_sha256=archive.digest(exe),blas_sha256=archive.digest(blas),
                  eps=EPS,tolerance=LIMIT,legacy_tolerance=TOL,
                  scale="abs(new-old)/max(1,abs(new),abs(old))")
    try:
        with TemporaryDirectory(dir=out) as tmp:
            folder = Path(tmp)
            params = config.prepare(cfg,folder)
            path = folder/"spot.bin"
            arrays = archive.read(folder/"input.bin")
            arrays.update(fields=ref["fields"],collective_accept=ref["collective_accept"])
            archive.atomic(path,archive.pack(arrays))
            env = dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
            cmd = [str(exe.resolve()),str(path),str(folder),str(blas.resolve())]
            result = subprocess.run(cmd,env=env,capture_output=True,text=True)
            report.update(returncode=result.returncode,stderr=result.stderr)
            result.check_returncode()
            receipt, data = archive.generation(folder)
            if (receipt["input_sha256"]!=archive.digest(path) or receipt["run_id"]!=params["run_id"]
                    or any(receipt[k]!=report[k] for k in ("binary_sha256","blas_sha256"))):
                raise ValueError("unbound fixed-field result")
            report.update(receipt=receipt,**compare(data,ref,cfg))
    except Exception as exc:
        report["error"] = repr(exc)
        raise
    finally:
        archive.write_json(out/"spot.json",report)
    print(json.dumps({k:v for k,v in report.items() if k not in ("fixture","receipt","values")}))
    return report["passed"]


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("out","exe","blas"):
        parser.add_argument(arg,type=Path)
    source=parser.add_mutually_exclusive_group()
    source.add_argument("--legacy",type=Path)
    source.add_argument("--fixtures",type=Path)
    raise SystemExit(0 if run(**vars(parser.parse_args())) else 1)
