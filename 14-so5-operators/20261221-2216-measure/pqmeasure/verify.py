"""N=5 fixed fields only. Results outside sealed/ contain errors and timing, no observations."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from frontend import archive
import fixed

root = Path.cwd()
job = root / "pqmeasure" / ("job-" + os.environ["SLURM_JOB_ID"])
private = job / "sealed"
base = root / "score/fresh01"
plan = json.loads(Path(__file__).with_name("plan.json").read_text())
limits = plan["gates"]
phase, blas = sys.argv[1:3]
layout = dict(layers=(200,10,10), greens=(12,4,10,10), middle=(10,10), singlet_one=(23,3),
              singlet_two=(12,3,3), components=(12,22), spin=(12,8), spin_one=(23,8),
              structure=(3,), energy=(), m2=())
diagnostics = ("condition", "spread", "qr_residual", "projector_residual")


def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def save(file, x):
    with file.open("x") as f:
        json.dump(x, f, allow_nan=False, indent=2)
        f.write("\n")


def fields(target, folder):
    chain, t = target["chain"], target["t"]
    origin = base / "chains" / str(chain)
    source = json.loads((base / "aggregate/meta.json").read_text())["resources"][chain]["source"]
    host = json.loads((base / "aggregate/meta.json").read_text())["resources"][chain]["node"]
    require(host.split(".")[0] == os.environ["SLURMD_NODENAME"], "wrong node")
    receipt, data = archive.generation(origin)
    require(receipt["sha256"] == source["checkpoint_sha256"] and receipt["measurements"] == 288, "source")
    for k in ("run_id", "generation", "binary_sha256", "blas_sha256", "attempt", "input_sha256"):
        require(receipt[k] == source[k], "receipt " + k)
    require(source["input_sha256"] == archive.digest(origin/"input.bin") and
            source["binary_sha256"] == archive.digest(root/"solver") and
            source["blas_sha256"] == archive.digest(blas), "source inputs")
    hist = {k: data[k] for k in ("accepted","collective_accept","slice_steps","collective_step",
                                   "rng_words","field_sha256")}
    archive.atomic(folder/"history", archive.pack(dict(hist,indices=np.array([t],dtype="<i4"))))
    raw = subprocess.check_output([root/"audit_fields", origin/"input.bin", folder/"history","--stdout","-"])
    require(sha256(raw).digest() == data["field_sha256"][t].tobytes(), "field digest")
    archive.atomic(folder/"fixed.bin", archive.pack(dict(fields=np.frombuffer(raw,"<f8").reshape(200,-1))))
    save(folder/"source.json", dict(target=target, receipt=receipt, field=sha256(raw).hexdigest()))
    return origin/"input.bin", {k:data[k][t] for k in data.keys() & (layout.keys() | set(diagnostics) |
                                                                      {"refined","dd"})}


def execute(binary, source, folder, timing=False, output=False):
    path = folder/(binary+".bin")
    result = json.loads(subprocess.check_output([job/binary,source,folder/"fixed.bin",blas,
                         path if output else "-", "time" if timing else "check"]))
    if not output:
        return result
    row = {}
    with path.open("rb") as f:
        for k, shape in layout.items():
            row[k] = np.fromfile(f, "<c16", count=int(np.prod(shape))).reshape(shape)
            require(np.isfinite(row[k]).all(), "nonfinite " + k)
        require(not f.read(), "trailing fields")
    row.update({k:result[k] for k in diagnostics + ("refined",)})
    row["dd"] = result["promoted"]
    return result, row


def compare(row, ref):
    require(row["dd"] == ref["dd"] and row["refined"] == ref["refined"], "promotion mismatch")
    errors = {}
    for k in ref:
        require(np.shape(row[k]) == np.shape(ref[k]), k + " shape")
        errors[k] = float(np.max(np.abs(row[k]-ref[k])/np.maximum(1.,np.abs(ref[k]))))
        require(np.isfinite(errors[k]) and errors[k] < limits["regression_strict"], k + " regression")
    return errors


def projected(row):
    return dict(one=row["singlet_one"][11::-1], late=row["singlet_one"][11:],
                two=row["singlet_two"], jm=row["components"][:,9:12],
                j=row["spin"][:,3], energy=row["energy"])


def independent(row, direct):
    errors = {k:fixed.error(v, direct[k]) for k,v in projected(row).items()}
    require(max(errors.values()) < limits["independent_strict"], "independent insertion")
    return errors


def check_case(target, label):
    folder = private / label
    folder.mkdir()
    source, trace = fields(target, folder)
    baseline, ref = execute("ref",source,folder,output=True)
    report = dict(baseline=baseline, history=compare(ref,trace))
    direct = fixed.insert(ref["layers"])
    np.savez(folder/"direct.npz", **direct)
    report["direct"] = independent(ref,direct)
    if phase == "profile":
        report["timing"] = execute("ref",source,folder,timing=True)
    else:
        for mode in ("shadow","fast"):
            info, row = execute(mode,source,folder,output=True)
            report[mode] = dict(telemetry=info, regression=compare(row,ref),
                                history=compare(row,trace), direct=independent(row,direct))
            profile = info["profile"]
            require(profile["r_screen_pass"] + profile["r_screen_fallback"] == 800, "missing QR gates")
            require(profile["r_shadow_mismatches"] == 0 and
                    profile["r_shadow_checks"] == (profile["r_screen_pass"] if mode=="shadow" else 0),
                    "shadow checks")
        require(archive.digest(folder/"fast.bin") == archive.digest(folder/"shadow.bin"), "shadow output")
        ref_times, fast_times = [], []
        for i in range(5):
            order = [("ref",ref_times),("fast",fast_times)]
            for binary,series in (order[::-1] if i%2 else order):
                series.append(execute(binary,source,folder,timing=True))
        report["timing"] = {}
        for key in ("green","obs","spin","wick","both"):
            r = [x["us"][key] for x in ref_times]
            f = [x["us"][key] for x in fast_times]
            report["timing"][key] = dict(ref_us=r, fast_us=f, speedup=float(np.median(r)/np.median(f)))
        report["peak_kib"] = [max(x["rss_kib"] for x in series) for series in (ref_times,fast_times)]
    save(job/(label+".json"),report)
    print("PASSED",label, flush=True)


evidence = root / "estats/replay/job-43214/sealed/evidence.json"
require(archive.digest(evidence) == "a9f540627988484d9ca136335aa7e61c05efab2976a32071ad0c6b1a9fe3e285","evidence")
targets = json.loads(evidence.read_text())
require(1 <= len(targets) <= 2 and all(x["report"]["passed"] for x in targets),"cases")
if os.environ["SLURMD_NODENAME"] == "example-node-384-0":
    check_case(dict(chain=0,t=0),"ordinary")
else:
    for i, entry in enumerate(targets):
        check_case(entry["target"],"tail"+str(i))
