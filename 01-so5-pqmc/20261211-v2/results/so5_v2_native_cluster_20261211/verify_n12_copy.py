"""Fetch the two completed N=12 groups and verify their raw arrays locally."""
import hashlib
import json
from pathlib import Path
import subprocess
import time

import numpy as np


HOST = "ResearchCluster"
REMOTE = "/nfs/work/researcher/dqcp_v2_native_bench_20261211.F99AKB/release/full"
DEST = Path(__file__).resolve().parent / "release" / "full"
STAGES = ("baseline", "layer", "bridge", "greens")
RAW = ("checkpoint.npz", "trace.npz", "timing.json")
REPORTS = ("comparison.json", "fixed_path_times.json")
CASES = (("baseline", "layer"), ("layer", "bridge"), ("bridge", "greens"), ("baseline", "greens"))
SSH_OPTIONS = ("-o", "BatchMode=yes", "-o", "ConnectTimeout=15")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def remote(command):
    return subprocess.check_output(["ssh", *SSH_OPTIONS, HOST, command], text=True, timeout=90)


def download(relative):
    path = DEST / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".downloading")
    subprocess.run(["scp", "-q", *SSH_OPTIONS, f"{HOST}:{REMOTE}/{relative}", str(temp)],
                   check=True, timeout=300)
    temp.replace(path)


def check_copy(group):
    directory = DEST / group
    names = [f"{s}/{f}" for s in STAGES for f in RAW] + list(REPORTS)
    lines = remote(f"cd {REMOTE}/{group} && sha256sum " + " ".join(names)).splitlines()
    hashes = {}
    for line in lines:
        value, name = line.split(maxsplit=1)
        name = name.strip()
        if name not in names or name in hashes:
            raise ValueError(f"unexpected remote hash entry {name!r}")
        if sha(directory / name) != value:
            print(f"recopy after hash mismatch: {group}/{name}", flush=True)
            download(f"{group}/{name}")
        if sha(directory / name) != value:
            raise ValueError(f"remote/local checksum differs at {group}/{name}")
        hashes[name] = value
    if set(hashes) != set(names):
        raise ValueError("incomplete remote hash inventory")
    return hashes


def compare_arrays(directory, before, after, stored):
    summary = {"count": 0, "max_abs": 0., "max_scaled": 0., "excluded_diagnostics": {}}
    checked = {}
    for kind in ("checkpoint", "trace"):
        with np.load(directory / before / f"{kind}.npz", allow_pickle=False) as xfile, \
             np.load(directory / after / f"{kind}.npz", allow_pickle=False) as yfile:
            if set(xfile.files) != set(yfile.files):
                raise ValueError(f"key mismatch {kind}")
            for k in xfile.files:
                key = f"{kind}/{k}"
                x, y = xfile[k], yfile[k]
                if x.shape != y.shape or x.dtype != y.dtype:
                    raise ValueError(f"layout mismatch {key}")
                if not (np.isfinite(x).all() and np.isfinite(y).all()):
                    raise ValueError(f"nonfinite {key}")
                if k.startswith("worst_"):
                    summary["excluded_diagnostics"][key] = bool(np.array_equal(x, y))
                    continue
                number = x.dtype.kind
                exact = number in "iub" or k in ("final_fields", "final_step", "collective_step")
                if number in "iub":
                    delta = np.abs(x.astype(np.float64) - y.astype(np.float64))
                else:
                    delta = np.abs(x - y)
                err = float(np.max(delta))
                rel = float(np.max(delta / np.maximum(1., np.maximum(np.abs(x), np.abs(y)))))
                ok = np.array_equal(x, y) if exact else rel <= 1.e-9
                got = {"max_abs": err, "max_scaled": rel, "passed": bool(ok)}
                if k == "accepted_bits":
                    summary["different_decisions"] = int(np.unpackbits(x ^ y).sum())
                    got["different_decisions"] = summary["different_decisions"]
                remote_entry = stored["arrays"][key]
                if (got["passed"] != remote_entry["passed"]
                        or not np.isclose(err, remote_entry["max_abs"], atol=0, rtol=1e-14)
                        or not np.isclose(rel, remote_entry["max_scaled"], atol=0, rtol=1e-14)
                        or got.get("different_decisions") != remote_entry.get("different_decisions")):
                    raise ValueError(f"local/cluster independent comparison differs {key}")
                if rel >= summary["max_scaled"]:
                    summary["max_scaled"] = rel
                    summary["max_scaled_key"] = key
                summary["max_abs"] = max(summary["max_abs"], err)
                checked[key] = got
    if set(checked) != set(stored["arrays"]):
        raise ValueError("comparison missing an observable")
    summary["count"] = len(checked)
    summary["failures"] = [k for k, v in checked.items() if not v["passed"]]
    if stored["passed"] != (not summary["failures"]):
        raise ValueError("overall pass mismatch")
    return summary


def verify(group):
    hashes = check_copy(group)
    d = DEST / group
    meta = {s: read_json(d / s / "timing.json") for s in STAGES}
    previous = read_json(d / "comparison.json")
    fixed = read_json(d / "fixed_path_times.json")
    for stage, record in meta.items():
        if record != previous["stages"][stage]:
            raise ValueError(f"stage metadata changed: {stage}")
        for kind in ("trace", "checkpoint"):
            if hashes[f"{stage}/{kind}.npz"] != record[f"{kind}_sha256"]:
                raise ValueError(f"raw SHA-256 differs from timing metadata {stage}/{kind}")
        if any(record[k] != meta["baseline"][k] for k in ("n", "replica", "chain_ids", "seed",
                "task_id", "slices", "pair_count", "warmup", "block_length", "measure_every",
                "total_sweeps", "measurements", "host")):
            raise ValueError("different runs used in paired comparison")
    if (meta["baseline"]["n"], meta["baseline"]["total_sweeps"], meta["baseline"]["measurements"]) != (12, 1720, 360):
        raise ValueError("not a complete N=12 main-arm trajectory")
    if meta["baseline"]["chain_ids"] != [int(group[-1])]:
        raise ValueError("unexpected chain IDs")
    if fixed.get("fields_source_sha256") != hashes["baseline/checkpoint.npz"]:
        if hashes["baseline/checkpoint.npz"] not in fixed.values():
            raise ValueError("fixed-path benchmark cites a different source checkpoint")
    comparisons = {}
    for a, b in CASES:
        key = f"{a}_to_{b}"
        comparisons[key] = compare_arrays(d, a, b, previous["differences"][key])
    seconds = {k: r["elapsed_s"] for k, r in meta.items()}
    result = dict(group=group, node=meta["baseline"]["host"], chain_ids=meta["baseline"]["chain_ids"],
        remote=f"{HOST}:{REMOTE}/{group}", file_sha256=hashes, seconds=seconds,
        stage_ratios={f"{a}_to_{b}": seconds[a]/seconds[b] for a,b in CASES},
        dd_chain_measurements={s:r["dd_chain_measurements"] for s,r in meta.items()},
        comparisons=comparisons, fixed_path_ratios={k:fixed[k]["ratio"] for k in ("layer", "bridge", "green")})
    (d / "local_verification.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(group, json.dumps({k:v for k,v in result.items() if k not in ("file_sha256", "comparisons")}), flush=True)
    print({k:(v["count"],v["different_decisions"],v["max_scaled"],v["failures"]) for k,v in comparisons.items()}, flush=True)


def main():
    groups = ("N12_r0", "N12_r1")
    pending = {f"{g}/{s}/timing.json": [f"{g}/{s}/{f}" for f in RAW] for g in groups for s in STAGES}
    pending.update({f"{g}/{f}": [f"{g}/{f}"] for g in groups for f in REPORTS})
    verified = set()
    while pending:
        try:
            command = (f"cd {REMOTE} && for f in " + " ".join(pending)
                       + '; do if test -s "$f"; then echo "$f"; fi; done')
            ready = remote(command).splitlines()
            for key in ready:
                for f in pending[key]:
                    if not (DEST / f).is_file():
                        download(f)
                print(f"downloaded {key}", flush=True)
                del pending[key]
            for g in groups:
                if g not in verified and not any(k.startswith(g + "/") for k in pending):
                    verify(g)
                    verified.add(g)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as error:
            print(f"will retry SSH/SCP after {error}", flush=True)
        if pending:
            time.sleep(45)
    for g in set(groups) - verified:
        verify(g)


if __name__ == "__main__":
    main()
