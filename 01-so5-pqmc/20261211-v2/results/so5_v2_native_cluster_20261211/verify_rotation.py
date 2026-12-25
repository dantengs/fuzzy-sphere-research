"""Copy Slurm 23536, verify its affinity history and replay the paired comparisons."""
from collections import Counter
import json
from pathlib import Path
import subprocess
import time

import numpy as np

from verify_n12_copy import CASES, RAW, SSH_OPTIONS, STAGES, compare_arrays, read_json, remote, sha


BASE = Path(__file__).resolve().parent
DEST = BASE / "rotation"
GROUP = "full/N12_r1"
REMOTE = "/nfs/work/researcher/dqcp_v2_native_bench_20261211.F99AKB/rotation"
FILES = ["affinity.json", f"{GROUP}/comparison.json"]
FILES += [f"{GROUP}/{stage}/{name}" for stage in STAGES for name in RAW]


def download(relative):
    target = DEST / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(target.name + ".downloading")
    subprocess.run(["scp", "-q", *SSH_OPTIONS, f"ResearchCluster:{REMOTE}/{relative}", str(tmp)],
                   timeout=300, check=True)
    tmp.replace(target)


def fetch():
    pending = {f"{GROUP}/{stage}/timing.json": [f"{GROUP}/{stage}/{k}" for k in RAW] for stage in STAGES}
    pending.update({file: [file] for file in FILES[:2]})
    while pending:
        try:
            command = (f"cd {REMOTE} && for f in " + " ".join(pending)
                       + '; do if test -s "$f"; then echo "$f"; fi; done')
            for key in remote(command).splitlines():
                for relative in pending[key]:
                    if not (DEST / relative).exists():
                        download(relative)
                print("downloaded", key, flush=True)
                del pending[key]
            if pending:
                status = remote("squeue -h -j 23536 -o %T").strip()
                if not status and set(pending):
                    verify_command = f"cd {REMOTE} && test -s {GROUP}/comparison.json"
                    ready = remote(verify_command + " && echo yes || echo no").strip()
                    if ready != "yes":
                        raise RuntimeError("Slurm job ended without a comparison; inspect its logs")
                time.sleep(45)
        except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as error:
            print("retrying transfer:", error, flush=True)
            time.sleep(30)
    inventory = remote(f"cd {REMOTE} && sha256sum " + " ".join(FILES))
    hashes = {}
    for line in inventory.splitlines():
        expected, name = line.split(maxsplit=1)
        if name not in FILES or name in hashes:
            raise ValueError("unexpected hash entry " + name)
        if sha(DEST / name) != expected:
            download(name)
        if sha(DEST / name) != expected:
            raise ValueError("hash mismatch " + name)
        hashes[name] = expected
    if set(hashes) != set(FILES):
        raise ValueError("incomplete inventory")
    return hashes


def check_affinity():
    data = read_json(DEST / "affinity.json")
    cpus = list(data["cpu_groups"].values())
    rows = data["samples"]
    counts = {s: Counter() for s in STAGES}
    elapsed = np.array([r["elapsed"] for r in rows])
    if len(set(cpus)) != 4 or len(cpus) != 4 or np.any(np.diff(elapsed) <= 0):
        raise ValueError("invalid physical-core sampling")
    for i, row in enumerate(rows):
        seen = set()
        for j, stage in enumerate(STAGES):
            if stage not in row:
                continue
            cpu = cpus[(i+j)%4]
            if row[stage] != [cpu] or cpu in seen:
                raise ValueError(f"inconsistent affinity at sample {i} of {stage}")
            seen.add(cpu)
            counts[stage][cpu] += 1
    if any(set(c) != set(cpus) or max(c.values()) - min(c.values()) > 1 for c in counts.values()):
        raise ValueError("imbalanced per-stage use of four cores")
    return {"physical_sibling_groups": data["cpu_groups"], "samples": len(rows),
            "median_slot_s": float(np.median(np.diff(elapsed))),
            "elapsed_last_sample_s": float(elapsed[-1]), "sample_counts": counts}


def compare_same_stage(fixed, rotated):
    compared = 0
    changed = []
    peak = 0.
    decisions = 0
    for kind in ("checkpoint", "trace"):
        with np.load(fixed / (kind+".npz"), allow_pickle=False) as a, np.load(rotated / (kind+".npz"), allow_pickle=False) as b:
            if set(a.files) != set(b.files):
                raise ValueError("mixed schemas")
            for k in a.files:
                x,y = a[k],b[k]
                if x.shape != y.shape or x.dtype != y.dtype or not np.isfinite(x).all() or not np.isfinite(y).all():
                    raise ValueError("invalid array " + k)
                if not np.array_equal(x,y):
                    changed.append(kind+"/"+k)
                    delta = np.abs(x.astype(float)-y.astype(float)) if x.dtype.kind in "iub" else np.abs(x-y)
                    peak = max(peak,float(np.max(delta/np.maximum(1.,np.maximum(np.abs(x),np.abs(y))))))
                    if k == "accepted_bits":
                        decisions = int(np.unpackbits(x^y).sum())
                compared += 1
    return dict(arrays_including_diagnostics=compared, differing_arrays=changed, max_scaled=peak,
                different_acceptance_decisions=decisions)


def verify():
    hashes = fetch()
    here = DEST / GROUP
    ref = BASE / "release" / GROUP
    current = read_json(here / "comparison.json")
    affinity = check_affinity()
    rotation = {s: read_json(here / s / "timing.json") for s in STAGES}
    if rotation != current["stages"]:
        raise ValueError("inconsistent timing metadata")
    for stage, meta in rotation.items():
        if meta["chain_ids"] != [1] or meta["n"] != 12 or meta["job"] != "23536":
            raise ValueError("unexpected chain or job")
        for kind in ("checkpoint", "trace"):
            if meta[f"{kind}_sha256"] != hashes[f"{GROUP}/{stage}/{kind}.npz"]:
                raise ValueError("inconsistent timing digest")
    crosses = {}
    for a,b in CASES:
        name = a+"_to_"+b
        crosses[name] = compare_arrays(here, a, b, current["differences"][name])
    print("rotation seconds:", {s:m["elapsed_s"] for s,m in rotation.items()}, flush=True)
    while not (ref / "local_verification.json").exists():
        time.sleep(30)
    fixed = {s:read_json(ref/s/"timing.json") for s in STAGES}
    same = {}
    cfg = ("n", "replica", "chain_ids", "seed", "task_id", "slices", "pair_count", "warmup",
           "block_length", "measure_every", "total_sweeps", "measurements", "host", "backend",
           "bridge", "green", "library_sha256", "source_sha256")
    for stage in STAGES:
        if any(fixed[stage][k] != rotation[stage][k] for k in cfg):
            raise ValueError("configuration changed for " + stage)
        for kind in ("checkpoint", "trace"):
            if sha(ref/stage/(kind+".npz")) != fixed[stage][kind+"_sha256"]:
                raise ValueError("fixed raw hash mismatch")
        same[stage] = compare_same_stage(ref/stage, here/stage)
    def ratios(rows):
        return {a+"_to_"+b:rows[a]["elapsed_s"]/rows[b]["elapsed_s"] for a,b in CASES}
    output = dict(file_sha256=hashes, affinity=affinity, replica=1, rotated_seconds={s:x["elapsed_s"] for s,x in rotation.items()},
                  fixed_seconds={s:x["elapsed_s"] for s,x in fixed.items()}, rotated_ratios=ratios(rotation),
                  fixed_ratios=ratios(fixed), comparison=crosses, equivalent_stages=same)
    (DEST/"local_verification.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print("rotated speedups:", output["rotated_ratios"], "matched arrays:", same, flush=True)


if __name__ == "__main__":
    verify()
