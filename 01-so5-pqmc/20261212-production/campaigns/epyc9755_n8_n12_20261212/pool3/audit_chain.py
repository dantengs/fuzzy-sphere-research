"""Read-only audit for a single original array or pool chain.

The caller selects the frozen frontend and its CPU environment before import.
Only the attempt that published the terminal generation can verify its exit.
"""
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import re

import numpy as np
from frontend import analysis, archive, config
from frontend.frozen import frozen_config
from verify_group import check, traces


@lru_cache(maxsize=8)
def _runtime_digest(path, fingerprint):
    # Avoid rereading OpenBLAS for every chain in the same worker process.
    return archive.digest(path)


def _digest(path):
    st = path.stat()
    return _runtime_digest(path, (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns))


def _registration(folder, cfg, release, blas):
    name = folder.parent.name
    i = cfg["chain_id"]
    check(folder.name == f"chain-{i}" and not archive.archive_markers(folder), "expected raw chain")
    manifest = (release / "freeze.sha256").read_bytes()
    snapshot = sha256(manifest).hexdigest()
    approved, checksum = frozen_config(release, release / "src/configs" / (name + ".json"), snapshot)
    check(cfg == dict(approved, chain_id=i) and cfg["trace"] == 1
          and 0 <= i < (512 if name.startswith("main_") else 16), "unregistered stream or controls")
    binary = _digest(release / "build/dqcp_cpu")
    library = _digest(blas)
    lines = manifest.decode("utf8").splitlines()
    check(lines.count(binary + "  build/dqcp_cpu") == 1 and lines.count(library + "  " + str(blas)) == 1,
          "solver or BLAS differs from frozen manifest")
    if release.name == "frozen":
        pins = json.loads((release.parent / "final_pins.json").read_bytes())
        check((snapshot, binary, library) == (pins["snapshot"], pins["binary"], pins["blas"]),
              "deployment pins differ")
    return dict(snapshot=snapshot, config_sha256=checksum, binary_sha256=binary, blas_sha256=library)


def _logs(folder, release, blas, meta, rec, binding):
    """Preserve incomplete history. Never attribute a later no-op restart to the writer."""
    history = []
    current, digest, status = {}, None, "MISSING"
    for path in sorted((folder / "logs").glob("*.json")):
        raw = path.read_bytes()
        h = sha256(raw).hexdigest()
        try:
            log = json.loads(raw)
            if not isinstance(log, dict):
                raise ValueError("invalid log")
        except (ValueError, UnicodeError):
            log = {"status": "UNREADABLE"}
        slurm = log.get("slurm") or {}
        history.append(dict(attempt=path.stem, sha256=h, status=log.get("status"),
                            job=slurm.get("JOB_ID"), node=log.get("node"), exit_code=log.get("exit_code"),
                            start=log.get("start"), end=log.get("end"), wall_s=log.get("wall_s")))
        if path.stem == rec["attempt"]:
            current, digest, status = log, h, log.get("status", "INCOMPLETE")

    expected = dict(binding, attempt_id=rec["attempt"], run_id=rec["run_id"], problem_id=rec["problem_id"],
                    threads=1, numpy=meta["numpy"],
                    cmd=list(map(str, (release / "build/dqcp_cpu", folder / "input.bin", folder,
                                       blas, rec["attempt"], rec["input_sha256"]))))
    check(all(current[k] == value for k, value in expected.items() if k in current),
          "conflicting launch identity for the terminal checkpoint")
    slurm = current.get("slurm") or {}
    task = slurm.get("ARRAY_TASK_ID")
    check(task is None or int(task) == meta["config"]["chain_id"], "array task ID mismatch")
    solver = current.get("solver")
    if solver is not None:
        wanted = dict(stage="full", sweeps=rec["sweep"], measurements=rec["measurements"])
        check(all(solver[k] == v for k, v in wanted.items() if k in solver)
              and 0 <= solver.get("resumed", 0) <= rec["sweep"], "conflicting solver summary")
    verified = (status == "COMPLETE" and current.get("exit_code") == 0
                and expected.keys() <= current.keys() and bool(slurm.get("JOB_ID")) and bool(current.get("node"))
                and solver is not None and {"stage", "sweeps", "measurements", "resumed",
                                            "near_replays", "reference_replays"} <= solver.keys())
    return dict(attempt_history=history, log_sha256=digest, log_verified=verified, log_status=status,
                solver=solver, node=current.get("node"), job=slurm.get("JOB_ID"), slurm=slurm,
                start=current.get("start"), end=current.get("end"), wall_s=current.get("wall_s"),
                exit_code=current.get("exit_code"), max_rss_kib=current.get("max_rss_kib"),
                python=current.get("python"), scipy=current.get("scipy"))


def audit(folder: Path, cfg: dict, release: Path, blas: Path, static: dict):
    """Return JSON-ready provenance and 15 raw weighted sums for point.py.

    log_verified concerns the publishing frontend.run process, not the exit
    code of the surrounding Slurm allocation. Missing provenance stays null.
    """
    folder, release, blas = (Path(p).resolve(strict=True) for p in (folder, release, blas))
    binding = _registration(folder, cfg, release, blas)
    raw_meta = (folder / "input.json").read_bytes()
    meta = json.loads(raw_meta)
    tensors = config.tensors(cfg, static)
    payload, problem, run, hashes = config.encode(cfg, tensors)
    check(meta["versions"] == config.VERSIONS and meta["config"] == cfg and meta["arrays"] == hashes
          and meta["problem_id"] == problem and meta["run_id"] == run
          and meta["input_sha256"] == sha256(payload).hexdigest()
          and payload == (folder / "input.bin").read_bytes(), "reconstructed solver input mismatch")

    # generation() verifies COMPLETE, state.bin, segment hashes, ranges, and finiteness.
    rec, data = archive.generation(folder)
    config.check_implementation(meta["versions"], rec, tensors)
    m = 3 * cfg["block_length"]
    total = cfg["warmup"] + m * cfg["measure_every"]
    mode = "full/-1/-1"
    journal_key = meta["input_sha256"] + binding["binary_sha256"] + binding["blas_sha256"] + mode
    check(rec["schema"] == config.VERSIONS["schema"] and rec["mode"] == mode
          and rec["sweep"] == total and rec["measurements"] == m
          and rec["binding"] == sha256(journal_key.encode("ascii")).hexdigest()
          and all(rec[k] == meta[k] for k in ("problem_id", "run_id", "input_sha256"))
          and all(rec[k] == binding[k] for k in ("binary_sha256", "blas_sha256"))
          and re.fullmatch("[0-9a-f]{32}", rec["attempt"]), "wrong or incomplete generation")
    logs = _logs(folder, release, blas, meta, rec, binding)
    # Absent solver logs cannot independently confirm the replay counters.
    # Keep solver=None in the output and check the state's internal bounds.
    counters = dict(near_replays=int(data["_state"][1]), reference_replays=int(data["_state"][2]))
    counters.update(logs["solver"] or {})
    rows, series, diagnostics = traces(cfg, data, counters)
    check(np.all(data["rng_words"][:, 2:] == tensors["rng_state"][2:]), "PCG64 stream changed")
    checkpoints = folder / "checkpoints"
    final = checkpoints / str(rec["generation"])
    manifest = (final / "manifest.json").read_bytes()
    check((checkpoints / "latest").read_text().strip() == final.name and json.loads(manifest) == rec
          and (final / "COMPLETE").read_text().strip() == sha256(manifest).hexdigest(),
          "generation changed during audit")

    source = {k: cfg[k] for k in analysis.STREAM}
    source.update({k: rec[k] for k in ("problem_id", "run_id", "generation", "input_sha256",
                                       "attempt", "measurements", "sweep", "implementation")})
    source.update(binding, **logs, **diagnostics, folder=str(folder), numpy=meta["numpy"],
                  checkpoint_sha256=rec["sha256"], manifest_sha256=sha256(manifest).hexdigest(),
                  meta_sha256=sha256(raw_meta).hexdigest(), rng=tensors["rng_state"].tobytes().hex(),
                  final_rng=data["_rng"].tobytes().hex(), mean_acceptance=float(series["accept"].mean()),
                  kish_weight_ess=analysis._kish(series["weight"]),
                  block_weights=[row["weight"] for row in rows.values()],
                  verification="PASS_INPUTS_LOGS_RAW_BLOCK_SUMS" if logs["log_verified"]
                  else "PASS_INPUTS_RAW_BLOCK_SUMS_EXIT_UNVERIFIED")
    blocks = {b + "_" + key: row[key] for b, row in rows.items()
              for key in ("weight", "energy", "m2", "spin", "structure")}
    json.dumps(source, allow_nan=False)
    return source, blocks
