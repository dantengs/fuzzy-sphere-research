"""Verify a fresh pilot, control or main campaign array. Never launch the solver.

python -B verify_group.py RELEASE BLAS GROUP OUT_JSON [--blocks PATH]
Run with the production Python on EPYC9755. OUT_JSON must be a new file.
"""
import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import re
import sys

# Match the frozen launcher before NumPy or any of its dependencies are loaded.
os.environ.update(OPENBLAS_CORETYPE="Zen", NPY_DISABLE_CPU_FEATURES="AVX512F",
                  OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
import numpy as np


# (dt, slices, warmup, total registered streams per initial condition)
DESIGN = {"main": (.04, 576, 3200, 512), "deeper": (.04, 768, 3200, 16),
          "hotter": (.04, 576, 6400, 16), "halfdt": (.02, 1152, 3200, 16)}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def load(path):
    return json.loads(path.read_bytes())


def design(release, group, point, binding):
    from frontend import archive, config
    from frontend.frozen import frozen_config

    cfg = point["cfg"]
    ids = point["chains"]
    kind = group.name.split("_")[0]
    check(config.IMPLEMENTATION_REVISION == 4 and cfg["n"] in (8, 12)
          and cfg["g"] in (.5, .7, .9, 1., 1.1, 1.2, 1.5, 3.)
          and (cfg["block_length"], cfg["measure_every"], cfg["trace"]) == (120, 2, 1),
          "unexpected controls")
    label = ("N%d_g%.1f" % (cfg["n"], cfg["g"])).replace(".", "p")
    spacing = 2 if cfg["dt"] == .02 else 1
    check(Counter(b-a for a, b in cfg["pairs"]) == {i*spacing: 4 for i in range(36)},
          "invalid measurement grid")
    if kind == "pilot":
        check((cfg["dt"], cfg["slices"]) in ((.04, 344), (.04, 460), (.04, 576), (.02, 920))
              and cfg["warmup"] == 1600 and ids == list(range(16)), "unexpected pilot controls")
        theta = ("theta%.2f" % (cfg["dt"] * cfg["slices"])).replace(".", "p")
        name = f"pilot_{label}_{theta}" + ("_halfdt" if spacing == 2 else "") + "_" + cfg["init_mode"]
        check(group.name == name and cfg["task_id"].endswith("_" + name), "pilot label mismatch")
        return kind

    check(kind in DESIGN and release.name == "frozen", "unregistered production group")
    dt, slices, warmup, count = DESIGN[kind]
    streams = release.parent / "streams.json"
    check(archive.digest(streams) == binding["streams_sha256"], "stream registry digest")
    expected = dict(chains=count, sha=point["config_sha256"], n=cfg["n"], g=cfg["g"], kind=kind)
    check(load(streams)[group.name] == expected and group.name == f"{kind}_{label}_" + cfg["init_mode"],
          "stream registration mismatch")
    check(0 < len(ids) <= 128 and len(ids) % 16 == 0 and ids[-1] < count
          and ids == list(range(ids[0], ids[0]+len(ids))), "invalid contiguous array interval")
    # Compare all inherited controls and physical endpoints against the frozen pilot.
    template = f"pilot_{label}_theta23p04_" + cfg["init_mode"] + ".json"
    base, _ = frozen_config(release, release / "src/configs" / template, binding["release_sha256"])
    delta = (slices - 576 * spacing) // 2
    pairs = [[a*spacing + delta, b*spacing + delta] for a, b in base["pairs"]]
    check(cfg == dict(base, dt=dt, slices=slices, warmup=warmup, pairs=pairs,
                      task_id=cfg["task_id"], root_seed=cfg["root_seed"])
          and cfg["task_id"].endswith("_" + group.name), "controls or shifted endpoints differ")
    return kind


def registration(release, blas, group):
    from frontend import archive, campaign

    record = group.parent / "campaign.json"
    registered = load(record)
    plan = {"points": [dict(config=p["config"], chains=p["chains"])
                       for p in registered["points"].values()]}
    binding = campaign._preflight(release, blas, plan)
    check(registered == binding, "campaign differs from frozen preflight")
    point = binding.pop("points")[group.name]
    cfg = point["cfg"]
    ids = point["chains"]
    check({p.name for p in group.glob("chain-*")} == {f"chain-{i}" for i in ids},
          "chain directories differ from the campaign interval")
    final = release.name == "frozen"
    pins = release.parent / ("final_pins.json" if final else "pins.json")
    if final or pins.exists():
        expected = load(pins)
        for key, field in (("snapshot", "release"), ("binary", "binary"), ("blas", "blas")):
            check(expected[key] == binding[field + "_sha256"], "deployment pin mismatch: " + key)
        if final:
            binding["streams_sha256"] = expected["streams"]
    kind = design(release, group, point, binding)
    receipt, = (group / "audit").glob("*.json")
    submitted = load(receipt)
    array_id = submitted["job"].split(";")[0]
    cmd = submitted["command"]
    check(array_id.isdigit() and submitted["exit_code"] == 0 and submitted["chain_ids"] == ids
          and submitted["release_sha256"] == binding["release_sha256"]
          and submitted["config_sha256"] == point["config_sha256"] and submitted["config"] == cfg
          and cmd[:3] == ["sbatch", "--parsable", "--job-name=dq_run"]
          and cmd[-8:-6] == ["--array", ",".join(map(str, ids))]
          and cmd[-6:] == list(map(str, (release / "src/cluster/chain.sbatch", release, group, blas,
                                       "run", release / "src/configs" / point["config"]))),
          "submission receipt mismatch")
    binding.update(config_sha256=point["config_sha256"], array_job=array_id, chain_ids=ids, kind=kind,
                   campaign_sha256=archive.digest(record), receipt_sha256=archive.digest(receipt),
                   deployment_pins_sha256=archive.digest(pins) if pins.exists() else None)
    jobs = group.parent.parent / "jobs.json"
    if final and jobs.exists():
        row, = [r for r in load(jobs) if r["group"] == str(group)]
        check(row["job"] == array_id and (row["start"], row["end"]) == (ids[0], ids[-1])
              and row["campaign"] == binding["campaign_sha256"] and row["receipt"] == binding["receipt_sha256"]
              and cmd[-10:-8] == ["--nodelist", row["node"]], "dispatch receipt mismatch")
        binding.update(expected_node=row["node"], jobs_sha256=archive.digest(jobs))
    return binding, cfg


def worker_log(group, binding, job, chain_id):
    check(job.isdigit(), "invalid job ID")
    raw = (group / "audit" / (job + ".log")).read_bytes()
    worker = raw.decode("utf8")
    check(worker.splitlines()[1] == "run " + binding["release_sha256"]
          and re.findall(r"(?m)^exit=(\d+)(?:\s|$)", worker) == ["0"], "worker failed")
    rows = re.findall(r"(?m)^JobId=(\d+)\s+ArrayJobId=(\d+)\s+ArrayTaskId=(\d+)(?:\s|$)", worker)
    # scontrol for the array master can include sibling tasks.
    parent = binding["array_job"]
    check((job, parent, str(chain_id)) in rows and (len(rows) == 1 or job == parent)
          and all(p == parent and int(i) in binding["chain_ids"] for _, p, i in rows)
          and len({j for j, _, _ in rows}) == len(rows) == len({i for _, _, i in rows}),
          "ambiguous or unmatched Slurm array task")
    return sha256(raw).hexdigest()


def traces(cfg, data, solver):
    from frontend import analysis

    def array(key, shape, dtype):
        x = data[key]  # archive.read has already checked finiteness of every array
        check(x.shape == shape and x.dtype == np.dtype(dtype), "invalid array: " + key)
        return x

    warm, length, every = cfg["warmup"], cfg["block_length"], cfg["measure_every"]
    m, n, slices = 3 * length, cfg["n"], cfg["slices"]
    total = warm + m * every
    state = array("_state", (4,), "i4")
    check(state.tolist() == [total, solver["near_replays"], solver["reference_replays"], m]
          and 0 <= state[1] <= state[2] <= total, "checkpoint counters")
    check(np.array_equal(array("_rng", (4,), "u8"), array("rng_words", (total, 4), "u8")[-1]),
          "final RNG state")
    fields = array("fields", (slices, 2*n*(2*n-1)*4), "f8")
    hashes = array("field_sha256", (m, 32), "u1")
    check(sha256(fields).digest() == hashes[-1].tobytes(), "final field hash")
    params = ["slice_steps", "collective_step", "target", "reweight"]
    check(np.array_equal(array("_params", (4,), "f8"),
                         [array(k, (total,), "f8")[-1] for k in params]), "final parameters")
    for key in params[:2]:
        x = data[key]
        check(np.all(x[warm-1:] == x[-1]) and np.all((x >= 0) & (x < 1)),
              "invalid or still adapting " + key)
    accepted = array("accepted", (total, slices), "u1")
    collective = array("collective_accept", (total,), "u1")
    accept = array("accept", (m,), "f8")
    check(accepted.max() <= 1 and collective.max() <= 1
          and np.allclose(accepted[warm:].reshape(m, -1).mean(axis=1), accept, atol=2e-15, rtol=0),
          "acceptance mismatch")
    w = array("weight", (m,), "f8")
    rw = data["reweight"]
    check(np.all((rw > 0) & (rw <= 1)) and np.array_equal(w, rw[warm+every-1::every]),
          "measured weights do not match sweep history")
    array("components", (m, len(cfg["pairs"]), 22), "c16")
    check(np.array_equal(data["m2"], data["structure"][:, 0]), "m2 != S0")
    numbers = {}
    for key in ("condition", "spread", "qr_residual", "projector_residual"):
        values = array(key, (m,), "f8")
        limit = cfg["max_condition"] if key == "condition" else cfg["max_residual"]
        check(values.min() >= 0 and values.max() <= limit, "numerical gate: " + key)
        numbers[key] = float(values.max())
    dd = array("dd", (m,), "u1")
    refined = array("refined", (m,), "i4")
    check(dd.max() <= 1 and refined.min() >= 0 and np.all(dd[data["condition"] > cfg["dd_threshold"]]),
          "precision promotion mismatch")
    numbers.update(dd=int(dd.sum()), refined=int(refined.sum()), near_replays=int(state[1]),
                   reference_replays=int(state[2]))

    # Recompute all seven observables from raw measurements. A scale based on
    # sum(abs(terms)) also covers severe cancellation in complex components.
    blocks = {}
    shapes = analysis._shapes(cfg)
    for i, b in enumerate(analysis.BLOCKS):
        sl = slice(i * length, (i+1) * length)
        check(array(b + "_count", (1,), "i4").item() == length, b + " count")
        weight = float(w[sl].sum())
        check(abs(array(b + "_weight", (1,), "f8").item() - weight) <= 3e-13 * weight,
              b + " weight")
        blocks[b] = dict(weight=weight)
        for key, shape in shapes.items():
            raw_shape = () if key in ("energy", "m2") else shape
            terms = array(key, (m,) + raw_shape, "c16")[sl].reshape(length, -1) * w[sl, None]
            value = terms.sum(axis=0)
            saved = array(b + "_" + key, shape, "c16")
            check(np.all(abs(value - saved.ravel()) <= 3e-13 * abs(terms).sum(axis=0)),
                  b + " inconsistent weighted sum: " + key)
            blocks[b][key] = value.reshape(shape)
    series = {k: data[k] for k in ("weight", "accept", "energy", "m2", "field_sha256")}
    stats = dict(numerics=numbers, final_field=hashes[-1].tobytes().hex(),
                 warmup_accept=float(accepted[:warm].mean()), collective_accept=float(collective[warm:].mean()),
                 final_slice_step=float(data["slice_steps"][-1]), final_collective_step=float(data["collective_step"][-1]))
    for key in ("accepted", "energy", "m2", "field_sha256"):
        stats[key + "_digest"] = sha256(data[key]).hexdigest()
    return blocks, series, stats


def audit(release, blas, group, binding, cfg, static, block_rows=None):
    from frontend import analysis, archive, config

    i = cfg["chain_id"]
    chain = group / f"chain-{i}"
    check(chain.resolve() == chain and not archive.archive_markers(chain), "expected raw chain")
    meta = load(chain / "input.json")
    tensors = config.tensors(cfg, static)
    payload, problem, run, hashes = config.encode(cfg, tensors)
    check(meta["config"] == cfg and meta["versions"] == config.VERSIONS and meta["arrays"] == hashes
          and meta["problem_id"] == problem and meta["run_id"] == run
          and meta["input_sha256"] == sha256(payload).hexdigest() and payload == (chain / "input.bin").read_bytes(),
          "reconstructed input differs")
    rec, data = archive.generation(chain)
    config.check_implementation(meta["versions"], rec, tensors)
    m = 3 * cfg["block_length"]
    total = cfg["warmup"] + m * cfg["measure_every"]
    check(rec["schema"] == config.VERSIONS["schema"] and rec["mode"] == "full/-1/-1"
          and rec["sweep"] == total and rec["measurements"] == m
          and all(rec[k] == meta[k] for k in ("problem_id", "run_id", "input_sha256"))
          and all(rec[k] == binding[k] for k in ("binary_sha256", "blas_sha256")), "wrong generation")
    logfile, = (chain / "logs").glob("*.json")
    log = load(logfile)
    solver = log["solver"]
    job = log["slurm"]["JOB_ID"]
    if "expected_node" in binding:
        check(log["node"].split(".")[0] == binding["expected_node"], "unexpected execution node")
    check(log["attempt_id"] == logfile.stem == rec["attempt"] and log["status"] == "COMPLETE"
          and log["exit_code"] == 0 and log["threads"] == 1 and log["numpy"] == meta["numpy"]
          and log["snapshot"] == binding["release_sha256"] and log["config_sha256"] == binding["config_sha256"]
          and all(log[k] == rec[k] for k in ("run_id", "problem_id", "binary_sha256", "blas_sha256"))
          and log["cmd"] == list(map(str, (release / "build/dqcp_cpu", chain / "input.bin", chain,
                                          blas, rec["attempt"], rec["input_sha256"])))
          and int(log["slurm"]["ARRAY_TASK_ID"]) == i and solver["stage"] == "full"
          and solver["resumed"] == 0 and solver["sweeps"] == total and solver["measurements"] == m,
          "expected one successful fresh run")
    worker_digest = worker_log(group, binding, job, i)
    blocks, series, stats = traces(cfg, data, solver)
    if block_rows is not None:
        block_rows.append({b + "_" + k: row[k] for b, row in blocks.items()
                           for k in ("weight", "energy", "m2", "spin", "structure")})
    source = {k: cfg[k] for k in analysis.STREAM}
    source.update({k: rec[k] for k in ("run_id", "generation", "input_sha256", "attempt",
                                       "binary_sha256", "blas_sha256")})
    source.update(checkpoint_sha256=rec["sha256"], rng=tensors["rng_state"].tobytes().hex(),
                  job=job, node=log["node"], log_sha256=archive.digest(logfile), worker_sha256=worker_digest,
                  wall_s=log["wall_s"], **stats)
    # Store reweighted numerators, not ratios, for exact pooling of later arrays.
    scalars = {b: {k: row[k] for k in ("weight", "energy", "m2")} for b, row in blocks.items()}
    source["scalar_blocks"] = {
        b: dict(weight=row["weight"], **{key: [float(row[key][0].real), float(row[key][0].imag)]
                                       for key in ("energy", "m2")}) for b, row in scalars.items()}
    # The concatenated trace and large Green observables die with this call.
    return meta, source, scalars if len(binding["chain_ids"]) > 16 else blocks, series


def scalar_analysis(inputs):
    """Pool the scalar series from a long array, never averages of batch estimates."""
    from frontend import analysis
    from frontend.statistics import influence

    inputs = analysis._checked(inputs)
    blocks, deletes = {}, {}
    for b in analysis.BLOCKS:
        blocks[b], deletes[b] = analysis._ratios([row[b] for _, _, row, _ in inputs])
    totals = [{k: sum(row[b][k] for b in analysis.BLOCKS) for k in row["B1"]}
              for _, _, row, _ in inputs]
    combined, _ = analysis._ratios(totals)
    keys = ("energy", "m2")
    drift = {k: {} for k in keys}
    for k in keys:
        for b in ("B1", "B2"):
            delta = blocks["B3"][k]["value"]["real"][0] - blocks[b][k]["value"]["real"][0]
            se = analysis._error(deletes["B3"][k] - deletes[b][k])["real"][0]
            drift[k]["B3_minus_" + b] = dict(delta=delta, se=se, z=delta/se if se else None,
                                             status="EMPIRICAL" if se else "ZERO_SE")
    diagnostics = []
    for _, source, row, series in inputs:
        w = series["weight"]
        ac = {k: analysis._autocorrelation(w * (series[k].real - combined[k]["value"]["real"][0]))
              for k in keys}
        diagnostics.append(dict(source, mean_acceptance=float(series["accept"].mean()),
                                block_weights=[row[b]["weight"] for b in analysis.BLOCKS],
                                kish_weight_ess=analysis._kish(w), autocorrelation=ac))
    split = {k: analysis._split_rhat([series[k].real for *_, series in inputs])
             for k in (*keys, "weight")}
    weights = np.concatenate([series["weight"] for *_, series in inputs])
    meta = inputs[0][0]
    return dict(problem_id=meta["problem_id"], versions=meta["versions"], chains=diagnostics,
                n_chains=len(inputs), measurements=len(weights), blocks=blocks, combined=combined,
                drift=drift, split_rhat=split, influence=influence(inputs, combined, 3),
                influence_scope="Top three individual measurements by absolute real influence.",
                jackknife="WHOLE_CHAIN", kish_weight_ess=analysis._kish(weights),
                status="UNRESOLVED_LONG_PRODUCT_CERTIFICATE",
                scope="Ratios of sums across this array. Drift uses paired whole-chain deletions. "
                      "Classical split R-hat uses unweighted series. Autocorrelation uses weighted "
                      "influence in measurement units. These diagnostics do not establish convergence.")


def output_path(path, release, group):
    out = Path(path).resolve()
    check(not os.path.lexists(path) and out.parent.is_dir()
          and release not in out.parents and group not in out.parents,
          "choose a new output file outside the release and raw group")
    return out


def verify(release, blas, group, blocks=None):
    sys.path.insert(0, str(release / "src"))
    from frontend import analysis, archive, config
    from frontend.frozen import worker_tables

    binding, cfg = registration(release, blas, group)
    ids = binding["chain_ids"]
    block_rows = None
    if blocks is not None:
        blocks = output_path(blocks, release, group)
        block_rows = []
    check(worker_tables(release, binding["release_sha256"], group.name, ids[0]) is None,
          "expected ordinary campaign without blind frozen tables")
    static = config.static_tables(cfg)
    inputs = []
    for i in ids:
        try:
            inputs.append(audit(release, blas, group, binding, dict(cfg, chain_id=i), static, block_rows))
        except Exception as exc:
            raise ValueError(f"{group.name}/chain-{i}: {exc}") from exc
    for key in ("run_id", "input_sha256", "attempt", "job", "checkpoint_sha256", "rng",
                "final_field", "accepted_digest", "field_sha256_digest", "energy_digest", "m2_digest"):
        check(len({row[1][key] for row in inputs}) == len(ids), "duplicate " + key)
    report = analysis._analyze(inputs, top_k=3) if len(ids) == 16 else scalar_analysis(inputs)
    keep = ("problem_id", "versions", "chains", "n_chains", "measurements", "drift", "split_rhat",
            "influence", "influence_scope", "jackknife", "kish_weight_ess", "scope", "status")
    scalars = {b: {k: row[k] for k in ("weight", "energy", "m2")}
               for b, row in dict(report["blocks"], all=report["combined"]).items()}
    kind = binding["kind"]
    result = dict({k: report[k] for k in keep}, group=group.name, config=cfg, binding=binding,
                  scalar_blocks=scalars, verifier_sha256=archive.digest(__file__),
                  chain_block_format="Each chain: weight=sum(w), energy and m2=[Re sum(wX), Im sum(wX)].",
                  verification="PASS_INPUTS_LOGS_RAW_BLOCK_SUMS",
                  sampling={"pilot": "EXPLORATORY_PILOT", "main": "MAIN_INTERVAL"}.get(kind, "CONTROL"),
                  limits="No solver rerun, intermediate field replay or cross-group convergence test.")
    if block_rows is not None:
        check([c["chain_id"] for c in result["chains"]] == ids, "unexpected analysis order")
        buf = BytesIO()
        np.savez_compressed(buf, ids=ids, **{k: np.stack([row[k] for row in block_rows])
                                             for k in block_rows[0]})
        result["block_file"] = dict(path=str(blocks), sha256=sha256(buf.getbuffer()).hexdigest())
        json.dumps(result, allow_nan=False)
        with blocks.open("xb") as f:
            f.write(buf.getbuffer())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("release", "blas", "group", "out_json"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--blocks", type=Path, help="new compressed NPZ for recomputed weighted block sums")
    args = parser.parse_args()
    release, blas, group = (p.resolve(strict=True) for p in (args.release, args.blas, args.group))
    out = output_path(args.out_json, release, group)
    check(args.blocks is None or args.blocks.resolve() != out, "output paths must differ")
    result = verify(release, blas, group, args.blocks)
    payload = json.dumps(result, allow_nan=False, sort_keys=True, separators=(",", ":")) + "\n"
    with out.open("x", encoding="utf8") as f:
        f.write(payload)
    print(result["verification"], group.name, result["n_chains"], result["measurements"], out)
