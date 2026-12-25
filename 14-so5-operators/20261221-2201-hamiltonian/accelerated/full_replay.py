"""Replay a frozen v4 chain in new directories, stopping on any data divergence."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import monotonic

import numpy as np

from frontend import archive, run


def require(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def capture(folder, binary, blas):
    meta = json.loads((folder/"input.json").read_bytes())
    logs = list((folder/"logs").glob("*.json"))
    require(len(logs)==1, "expected one fresh attempt")
    log = json.loads(logs[0].read_bytes())
    cfg, solver = meta["config"], log["solver"]
    length = cfg["warmup"] + 3*cfg["block_length"]*cfg["measure_every"]
    require((log["status"],log["exit_code"],solver["stage"],solver["resumed"],
             solver["sweeps"],solver["measurements"]) ==
            ("COMPLETE",0,"full",0,length,3*cfg["block_length"]), "incomplete replay")
    root = folder/"checkpoints"
    last = int((root/"latest").read_text())
    files = {"input.bin":archive.digest(folder/"input.bin")}
    require(files["input.bin"] == meta["input_sha256"], "input hash")
    parent = "none"
    for i in range(max(1,last-1),last+1):
        path = root/str(i)
        manifest = json.loads((path/"manifest.json").read_bytes())
        binding = files["input.bin"]+archive.digest(binary)+archive.digest(blas)+manifest["mode"]
        expected = dict(generation=i,attempt=log["attempt_id"],mode="full/-1/-1",
                        binary_sha256=archive.digest(binary),blas_sha256=archive.digest(blas),
                        input_sha256=files["input.bin"],binding=sha256(binding.encode()).hexdigest(),
                        problem_id=meta["problem_id"],run_id=meta["run_id"],
                        sha256=archive.digest(path/"state.bin"))
        if i==1 or i==last:
            expected["parent"] = parent
        parent = archive.digest(path/"manifest.json")
        require(parent==(path/"COMPLETE").read_text().strip() and
                all(manifest[k]==value for k,value in expected.items()),f"generation {i} integrity")
        files[f"state_{i}"] = expected["sha256"]
    for p in sorted((root/"segments").glob("*.bin")):
        files[p.name] = archive.digest(p)
        require(files[p.name]==p.stem,"trace digest")
    receipt, arrays = archive.generation(folder)
    require(receipt["measurements"]==solver["measurements"] and receipt["sweep"]==length and
            receipt["implementation"]=="cpp17-chain/4" and log["binary_sha256"]==archive.digest(binary)
            and log["blas_sha256"]==archive.digest(blas), "receipt/log")
    require(arrays["accepted"].shape==(length,cfg["slices"]) and
            arrays["rng_words"].shape==(length,4) and
            arrays["collective_accept"].shape==(length,) and
            arrays["field_sha256"].shape==(solver["measurements"],32), "incomplete trajectory")
    if cfg["trace"]==2:
        require(archive.TRACE_NAMES <= arrays.keys(), "missing trace")
    hashes = {k:dict(shape=list(v.shape), dtype=v.dtype.str, sha256=sha256(v).hexdigest())
              for k,v in sorted(arrays.items())}
    record = dict(files=files,arrays=hashes,meta=meta,log=log)
    if binary.name=="shadow":
        messages = logs[0].with_suffix(".stderr").read_text().splitlines()
        checks = [json.loads(s.split(" ",1)[1]) for s in messages if s.startswith("OVERLAP_AUDIT ")]
        require(len(checks)==1, "missing shadow audit")
        audit = record["overlap_audit"] = checks[0]
        profile = solver["sampling_profile"]
        count = 2*length*cfg["slices"]*(3 if cfg["bridge_weight"]>0 else 1)
        require(audit["checked"]==audit["passed"]>0 and audit["mismatched"]==0 and
                audit["passed"]+audit["fallback"]==count and
                profile["r_shadow_checks"]==profile["r_screen_pass"]>0 and
                profile["r_shadow_mismatches"]==0 and profile["r_screen_mode"]==2,
                "shadow coverage, mismatch or unexpected replay")
    return record, arrays


def check_pair(reference, candidate, out):
    ref, old = reference
    result, new = candidate
    report = dict(fields=len(old),storage=ref["files"]==result["files"],
                  inputs=ref["meta"]==result["meta"],differences=[])
    for key in ("near_replays","reference_replays","sweeps","measurements","stage"):
        if ref["log"]["solver"][key]!=result["log"]["solver"][key]:
            report["differences"].append(dict(name=key,solver=True))
    for key in sorted(old.keys() | new.keys()):
        if key not in new or key not in old or new[key].shape!=old[key].shape or new[key].dtype!=old[key].dtype:
            report["differences"].append(dict(name=key,schema=True))
            continue
        a, b = old[key].view(np.uint8).ravel(), new[key].view(np.uint8).ravel()
        if not np.array_equal(a,b):
            pos = int(np.argmax(a!=b))//old[key].dtype.itemsize
            index = [int(i) for i in np.unravel_index(pos,old[key].shape)]
            report["differences"].append(dict(name=key,first=index))
    report["bitwise"] = not report["differences"] and report["storage"] and report["inputs"]
    archive.write_json(out,report)
    require(report["bitwise"], f"replay differs, see {out}")


def main():
    # argv order is the frozen execution order. The same binary may occur twice.
    old, dest, blas, baseline, *binaries = [Path(x).resolve() for x in sys.argv[1:]]
    require(binaries and not dest.exists(), "use a fresh output directory")
    dest.mkdir()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    ref = capture(old,baseline,blas)
    archive.write_json(dest/"historical.json",ref[0])
    meta = ref[0]["meta"]
    with np.load(old.parent.parent/"tables.npz", allow_pickle=False) as f:
        tables = dict(f)
    summary = []
    for i,binary in enumerate(binaries):
        name = f"{i:02d}-{binary.name}"
        folder = dest/name
        t = monotonic()
        run.launch(meta["config"],folder,binary,blas,frozen=(tables,meta["input_sha256"]))
        launch_s = monotonic()-t
        result = capture(folder,binary,blas)
        archive.write_json(dest/(name+".json"),result[0])
        check_pair(ref,result,dest/(name+".check.json"))
        row = result[0]["log"]
        summary.append(dict(name=name,launch_s=launch_s,wall_s=row["wall_s"],
                            cpu_s=row["user_s"]+row["sys_s"],user_s=row["user_s"],
                            sys_s=row["sys_s"],block_in=row["block_in"],block_out=row["block_out"],
                            max_rss_kib=row["max_rss_kib"],solver=row["solver"],
                            arrays=len(result[1]),bitwise=True,affinity=sorted(os.sched_getaffinity(0)),
                            overlap_audit=result[0].get("overlap_audit")))
        archive.write_json(dest/"timing.json",summary)
        del result


if __name__=="__main__":
    main()
