"""Check the analytic N=2 trial state before any Monte Carlo sweep."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from frontend.archive import digest, write_json
from frontend.config import prepare


def run(outdir, exe, blas):
    report = outdir/"physics.json"
    if report.exists():
        raise FileExistsError(report)
    base = Path(__file__).resolve().parents[1]
    cfg = json.loads((base/"configs"/"analytic.json").read_text(encoding="utf8"))
    if cfg["bridge_geometry"]!="orbital_rotating":
        raise ValueError("the analytic bridge expression requires orbital_rotating")
    fixture = outdir/"analytic"
    meta = prepare(cfg,fixture)
    env = dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    cmd = [str(exe.resolve()),str(fixture/"input.bin"),str(blas.resolve())]
    result = subprocess.run(cmd,env=env,capture_output=True,text=True)
    record = dict(status="FAILED",returncode=result.returncode,
                  input=meta,binary_sha256=digest(exe),blas_sha256=digest(blas),
                  job=os.getenv("SLURM_JOB_ID"),threads=1,
                  precision_tests=[cfg["dd_threshold"],0.],bridge_tests=[0.,.25],
                  scope="Analytic trial state at zero field, before sampling. "
                        "No Gaussian average, projection or continuum extrapolation.")
    if result.returncode:
        write_json(report,dict(record,stderr=result.stderr,stdout=result.stdout))
        result.check_returncode()
    data = json.loads(result.stdout)
    if data.get("rejected_bad_layers")!=5:
        raise ValueError("physical-layer rejection coverage missing")
    errors = data["maximum_absolute_errors"]
    for precision in ("double","quad"):
        for key in ("greens","energy","m2","components","singlet_two"):
            if precision+"_"+key not in errors:
                raise ValueError("missing analytic check")
    record.update(data,status="PASS")
    write_json(report,record)
    print(report,record["status"],record["checks"],max(errors.values()))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("outdir","exe","blas"):
        parser.add_argument(arg,type=Path)
    run(**vars(parser.parse_args()))
