"""Two-stage, fixed-criterion replay of existing fields. No solver invocation."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import traceback

import numpy as np
import fixed
import sampler
from frontend import archive
from audit import load_route


HERE = Path(__file__).resolve().parent
BASE = HERE.parent
ROOT = BASE.parents[1]
PLAN = json.loads((HERE / "plan.json").read_text())
FRESH = ROOT / PLAN["source"]
AGG = FRESH / "aggregate"
BLIND = ROOT / "estats/fresh01-43210/blind.json"
NODES = {f"example-node-384-{i}" for i in range(5)}
HISTORY = ("accepted", "collective_accept", "slice_steps", "collective_step",
           "rng_words", "field_sha256")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False, default=lambda a: a.tolist())
        f.write("\n")


def peak(h):
    q = h*h
    require(np.isfinite(q).all() and q.sum() > 0, "peak_unavailable")
    index = tuple(map(int, np.unravel_index(q.argmax(), q.shape)))
    return index, float(q.max() / q.sum()), int((q == q.max()).sum())


def select(out, resources):
    # Synthetic sanity check, including a tie and a peak at t=0.
    require(peak(np.array([[-2., 1.], [2., 0.]])) == ((0, 0), 4/9, 2), "selector")
    with np.load(AGG / "trace.npz", allow_pickle=False) as tr, \
            np.load(AGG / "combined.npz", allow_pickle=False) as means:
        w = tr["weight"]
        require(w.shape == (64, 288), "layout")
        a, b = means["late"][0], means["one"][0]
        da, db = tr["late"] - a, tr["one"] - b
        dt = tr["two"] - means["two"][0]
        disc = da[..., :, None] * b[:, None, :] + a[:, :, None] * db[..., None, :]
        h = (dt - disc).real * w[..., None, None, None]
        c = means["conn"][0].real
    # Independent tensor contraction, not the projection-first path used in estats/v1.
    v = np.asarray(load_route()._singlet(c)["anchor"]["direction"])
    require(v.shape == (2,) and np.isfinite(v).all(), "missing_direction")
    hc = np.einsum("i,...ij,j->...", v, h[..., 1:, 1:], v)
    projected = np.einsum("i,...ij,j->...", v, c[:, 1:, 1:], v)
    def relative_moment(d):
        k = np.array([12., 6., 4., 3.])
        denom = np.dot(projected[d:d+4], k)
        require(denom > 0, "moment")
        return (hc[..., d:d+4] @ k) / denom
    s = (relative_moment(0) - relative_moment(2)) / .16
    s_ref = json.loads(BLIND.read_text())["influence"]["S_main"]["peak_measurement_h2"]
    criteria = {"C22_i5": (h[:, :, 5, 1, 1], PLAN["C22_peak_reference"]), "S_main": (s, s_ref)}
    targets, errors = {}, {}
    for key, (series, reference) in criteria.items():
        (chain, t), share, ties = peak(series)
        node = resources[chain]["node"].split(".")[0]
        require(node in NODES and resources[chain]["source"]["chain_id"] == chain, "source_host")
        target = targets.setdefault((chain, t), dict(node=node, chain=chain, t=t, criteria={}))
        target["criteria"][key] = dict(ties=ties, share=share)
        errors[key] = abs(share - reference)
    path = out / "sealed/selection.json"
    save(path, list(targets.values()))
    passed = max(errors.values()) <= 1e-12  # Numerical identity of blind shares only.
    save(out / "blind.json", dict(peak_share_abs_error=errors, reference_match=passed,
                                  same_target=len(targets) == 1))
    require(passed, "peak_reference_mismatch")
    save(out / "dispatch.json", dict(nodes=sorted({x["node"] for x in targets.values()}),
                                    selection_sha256=archive.digest(path)))


def source_check(resource, chain, folder, host, blas):
    source = resource["source"]
    receipt, data = archive.generation(folder)
    log = json.loads((folder / "logs" / (source["attempt"] + ".json")).read_text())
    require(host == resource["node"].split(".")[0] == log["node"].split(".")[0], "node")
    require(log["status"] == "COMPLETE" and log["exit_code"] == log["solver"]["resumed"] == 0,
            "nonproduction_attempt")
    require(source["chain_id"] == chain and log["attempt_id"] == source["attempt"], "identity")
    for k in ("run_id", "generation", "input_sha256", "attempt", "binary_sha256", "blas_sha256"):
        require(receipt[k] == source[k], "receipt_" + k)
    require(source["checkpoint_sha256"] == receipt["sha256"] and receipt["measurements"] == 288,
            "checkpoint")
    require(archive.digest(folder / "input.bin") == source["input_sha256"], "input")
    for idx, name, path in ((0, "binary_sha256", ROOT / "solver"), (3, "blas_sha256", blas)):
        require(Path(log["cmd"][idx]).resolve() == path.resolve(), "command_path")
        require(log[name] == source[name] == archive.digest(path), name)
    return data


def original(data, t):
    return dict(one=data["singlet_one"][t, 11::-1], late=data["singlet_one"][t, 11:],
                two=data["singlet_two"][t], j=data["spin"][t, :, 3],
                jm=data["components"][t, :, 9:12], energy=data["energy"][t])


def replay(target, resources, host, blas, out):
    chain, t = target["chain"], target["t"]
    folder = FRESH / "chains" / str(chain)
    data = source_check(resources[chain], chain, folder, host, blas)
    old = original(data, t)
    with np.load(AGG / "trace.npz", allow_pickle=False) as tr:
        for k in ("one", "late", "two", "j"):
            require(np.array_equal(tr[k][chain, t], old[k]), "trace_" + k)
        require(tr["weight"][chain, t] == data["weight"][t], "trace_weight")
    idx = np.arange(max(0, t-1), t+1, dtype="<i4")
    with tempfile.TemporaryDirectory(dir=out / "sealed") as temp:
        history = Path(temp) / "history"
        archive.atomic(history, archive.pack(dict({k: data[k] for k in HISTORY}, indices=idx)))
        raw = subprocess.check_output([ROOT / "audit_fields", folder / "input.bin", history,
                                       "--stdout", "-"], stderr=subprocess.PIPE)
    fields = np.frombuffer(raw, "<f8").reshape(len(idx), 200, -1).copy()
    for x, i in zip(fields, idx):
        require(sha256(x.tobytes()).digest() == data["field_sha256"][i].tobytes(), "field_hash")
    sweeps = sampler.verify(data, fields[0], t, fields[-1]) if t else None
    if sweeps is not None:
        require(sweeps["local_decisions"] == 400 and sweeps["jumps"] == 2, "sweep_count")
    y = sampler.paths(fields[-1])
    target_log, weight = sampler.log_prob(y)
    errors = dict(logw=abs(target_log - data["target"][1025 + 2*t]),
                  weight=abs(weight - data["weight"][t]))
    steps = y[:, 0]
    if "layers" in data:
        errors["layers"] = fixed.error(steps, data["layers"][t])
    for k, result in fixed.insert(steps).items():
        errors[k] = fixed.error(result, old[k])
    if sweeps is not None:
        errors["target_err"] = sweeps["target_err"]
    require(np.all(np.isfinite(list(errors.values()))), "nonfinite_error")
    within = bool(max(errors.values()) < PLAN["error_limit_strict"])
    report = dict(errors=errors, condition=data["condition"][t], field_match=True,
                  two_sweeps_verified=True if t else None, available_errors_pass=within,
                  passed=within if t or not within else None)
    evidence = dict(target=target, field_sha256=data["field_sha256"][t].tobytes().hex(),
                    source=resources[chain]["source"], sweeps=sweeps, report=report)
    return report, evidence


def run(out, resources, host, blas, selector_id, digest):
    require(selector_id.isdigit(), "selector_id")
    path = BASE / ("job-" + selector_id) / "sealed/selection.json"
    require(archive.digest(path) == digest, "selection_hash")
    selected = [x for x in json.loads(path.read_text()) if x["node"] == host]
    require(1 <= len(selected) <= 2, "wrong_replay_host")
    results, records = {}, []
    for target in selected:
        try:
            report, evidence = replay(target, resources, host, blas, out)
        except Exception as exc:
            report = dict(passed=False, check_error=type(exc).__name__)
            evidence = dict(target=target, traceback=traceback.format_exc(),
                            stderr=str(getattr(exc, "stderr", "")), report=report)
        records.append(evidence)
        for name in target["criteria"]:
            results[name] = report
    save(out / "sealed/evidence.json", records)
    save(out / "blind.json", results)
    require(all("check_error" not in row for row in results.values()), "incomplete_replay")


if __name__ == "__main__":
    host = os.environ["SLURMD_NODENAME"]
    require(host in NODES and os.uname().nodename.split(".")[0] == host, "host")
    require(archive.digest(AGG / "seal") == PLAN["aggregate_seal_sha256"] and
            archive.digest(FRESH / "raw/seal") == PLAN["raw_seal_sha256"] and
            archive.digest(BLIND) == PLAN["S_summary_sha256"], "source_seals")
    resources = json.loads((AGG / "meta.json").read_text())["resources"]
    require(len(resources) == 64, "chain_count")
    out = BASE / ("job-" + os.environ["SLURM_JOB_ID"])
    out.mkdir(mode=0o700)
    (out / "sealed").mkdir(mode=0o700)
    if sys.argv[1] == "select":
        select(out, resources)
    elif sys.argv[1] == "replay":
        run(out, resources, host, Path(sys.argv[2]), *sys.argv[3:])
    else:
        raise ValueError("phase")
