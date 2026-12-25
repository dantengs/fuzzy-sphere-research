"""Compare one completed N=8 trajectory with the archived v2 guarded batch.

Run python -m tests.legacy NEW_RUN OLD_GUARDED REPORT.json. Inputs are
read-only. Only the RNG draws are replayed, without evaluating a Markov step.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from frontend.archive import digest, generation, identity, read, write_json
from frontend.config import check_implementation, readable_versions, validate
from frontend.operators import widths
from frontend.rng import words


# Release check 23696, N8_r0/guarded. Pin the metadata that authenticate
# the three payloads and identify the original binary and experiment.
MANIFESTS = {
    "timing.json": "407f83b61e94d1691faca9b89fedbee51d57c2bf5a642fe7c048b8122f01fd90",
    "execution.json": "f904ba8578dbaae41ab143504e331820c42e26241921a65a373f4c79f9e4e472",
}
TOL = 1e-9
EPS = float(np.finfo(np.float64).eps)
TRAJECTORY = {"final_fields", "final_step", "slice_steps", "collective_step"}


def inputs(run, old):
    hashes = {f: digest(old/f) for f in MANIFESTS}
    if hashes != MANIFESTS:
        raise ValueError("expected the archived N8_r0 guarded manifests")
    info = json.loads((old/"timing.json").read_text())
    execution = json.loads((old/"execution.json").read_text())
    for name in ("checkpoint", "trace", "extra"):
        filename = name + ".npz"
        hashes[filename] = digest(old/filename)
        source = execution if name == "extra" else info
        if hashes[filename] != source[name+"_sha256"]:
            raise ValueError(f"damaged legacy {filename}")

    meta = json.loads((run/"input.json").read_text())
    cfg = validate(meta["config"])
    fixed = json.loads((Path(__file__).resolve().parents[1]/"configs"/"n8.json").read_text())
    # v2 did not record the endpoint coordinates and all sampler defaults
    # in timing.json. Require the full archived plan, including their order.
    if not cfg["trace"] or any(cfg[k] != fixed[k] for k in cfg if k not in ("checkpoint_every", "trace")):
        raise ValueError("expected the fixed N=8 experiment with trace enabled")
    expected = {k: cfg[k] for k in ("n", "slices", "task_id", "warmup", "block_length", "measure_every")}
    expected.update(seed=cfg["root_seed"], pair_count=len(cfg["pairs"]), chain_ids=[0, 1],
                    stage="guarded", backend="cpp", bridge="shared", green="cached")
    if cfg["chain_id"] != 0 or any(info[k] != v for k, v in expected.items()):
        raise ValueError("legacy and standalone experiments differ")
    receipt, a = generation(run)
    check_implementation(meta["versions"],receipt,read(run/"input.bin"))
    if (not readable_versions(meta["versions"]) or receipt["schema"] != meta["versions"]["schema"] or
            receipt["mode"]!="full/-1/-1" or
            digest(run/"input.bin") != meta["input_sha256"] or
            identity([meta["problem_id"], meta["versions"], cfg, meta["arrays"]]) != meta["run_id"] or
            any(receipt[k] != meta[k] for k in ("problem_id", "run_id", "input_sha256")) or
            receipt["sweep"] != info["total_sweeps"] or receipt["measurements"] != info["measurements"]):
        raise ValueError("unbound or incomplete new generation")
    return info, execution, hashes, receipt, a


def rng_trace(info):
    """The old trace has only a joint SHA-256 over both PCG64 dictionaries."""
    n, length, sweeps = info["n"], info["slices"], info["total_sweeps"]
    width = 2 * n * (2*n-1) * 4  # g = 1, all four quadrature channels active
    streams = []
    for cid in info["chain_ids"]:
        key = f"dqcp-v2-pcn-v1\0{info['seed']}\0{info['task_id']}\0{cid}".encode()
        entropy = np.frombuffer(sha256(key).digest(), dtype="<u4").tolist()
        rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(entropy)))
        rng.standard_normal((length, width))
        streams.append(rng)
    single = np.empty((sweeps, 4), dtype="<u8")
    joint = np.empty((sweeps, 32), dtype="u1")
    for i in range(sweeps):
        for rng in streams:
            for _ in range(length + 1):  # one proposal per slice, then the collective move
                rng.standard_normal(width)
                rng.random()
        states = [rng.bit_generator.state for rng in streams]
        single[i] = words(states[0])
        joint[i] = np.frombuffer(sha256(json.dumps(states, sort_keys=True).encode()).digest(), dtype="u1")
    return single, joint


def discrepancy(name, actual, reference):
    if (actual.shape != reference.shape or not actual.size or
            not np.isfinite(actual).all() or not np.isfinite(reference).all()):
        raise ValueError(f"invalid comparison for {name} {actual.shape} vs {reference.shape}")
    discrete = reference.dtype.kind in "iub"
    if ((discrete and actual.dtype.kind not in "iub") or
            (not discrete and actual.dtype != reference.dtype)):
        raise ValueError(f"unexpected dtype for {name}")
    unequal = actual != reference
    count = int(np.count_nonzero(unequal))
    required = discrete or name == "series_accept"
    row = dict(shape=list(actual.shape), exact=count == 0, mismatches=count, required_exact=required,
               max_abs=0., max_scaled=0., scaled_in_eps=0.)
    if count:
        row["first_difference"] = [int(i) for i in np.unravel_index(unequal.argmax(), actual.shape)]
        if discrete:
            # Keep integer subtraction exact even for PCG64 words above 2**53.
            actual, reference = actual.astype(object), reference.astype(object)
        delta = abs(actual-reference)
        mixed = delta/np.maximum(1., np.maximum(abs(actual), abs(reference)))
        row.update(max_abs=float(delta.max()), max_scaled=float(mixed.max()),
                   scaled_in_eps=float(mixed.max())/EPS,
                   worst_index=[int(i) for i in np.unravel_index(mixed.argmax(), actual.shape)])
    row["passed"] = count == 0 or (not required and row["max_scaled"] <= TOL)
    if name in ("accepted_bits", "collective_accept"):
        row["flips"] = count
    return row


def compare(run, old):
    info, execution, hashes, receipt, a = inputs(run, old)
    values = {}

    def check(key, actual, expected):
        if key in values:
            raise ValueError(f"duplicate comparison {key}")
        values[key] = discrepancy(key, actual, expected)

    with np.load(old/"trace.npz", allow_pickle=False) as t, \
            np.load(old/"extra.npz", allow_pickle=False) as e, \
            np.load(old/"checkpoint.npz", allow_pickle=False) as c:
        if c["chain_ids"].tolist() != info["chain_ids"]:
            raise ValueError("legacy chain order changed")
        mask = np.unpackbits(t["accepted_bits"][:, 0], axis=-1, count=info["slices"])
        check("accepted_bits", a["accepted"], mask)
        for k in ("target", "collective_step"):
            check(k, a[k], t[k][:, 0])
        for k in ("collective_accept", "slice_steps", "reweight"):
            check(k, a[k], e[k][:, 0])
        check("dd_flags", a["dd"], t["dd_flags"][:, 0])
        for k in ("singlet_one", "singlet_two"):
            check(k+"_point", a[k], t[k+"_point"][:, 0])
        check("final_fields", a["fields"], c["final_fields"][0])
        check("final_step", a["slice_steps"][-1:], c["final_step"][:1])
        for k in ("energy", "m2", "weight", "accept"):
            check("series_"+k, a[k], c["series_"+k][0])

        channels = widths(info["n"])
        start = 0
        for i, (k, width) in enumerate(channels):
            check("pair_"+k, a["spin"][..., i], t["pair_"+k][:, 0])
            check("M_"+k, a["components"][..., start:start+width], e["M_"+k][:, 0])
            start += width
        if a["components"].shape[-1] != start or a["spin"].shape[-1] != len(channels):
            raise ValueError("inconsistent channel order or width")

        for b in ("B1_", "B2_", "B3_"):
            for k, new in (("count", "count"), ("weight_numerator", "weight"),
                           ("channel_energy", "energy"), ("channel_m2", "m2")):
                check(b+k, a[b+new], c[b+k][:1])
            # In v2 parallel.py the accumulator received no late_one argument.
            # Its stored late numerator is another copy of the early numerator.
            for k, new in (("one_numerator", "singlet_one"), ("late_one_numerator", "singlet_one"),
                           ("two_numerator", "singlet_two"), ("channel_S_L", "structure")):
                check(b+k, a[b+new], c[b+k][0])
            for i, (name, _) in enumerate(channels):
                k = b+"channel_"+name
                check(k, a[b+"spin"][:, i], c[k][0])
                key = k+"_1pt_by_time"
                check(key, a[b+"spin_one"][:, i], c[key][0])

        single, joint = rng_trace(info)
        check("rng_sha256", joint, e["rng_sha256"])
        check("rng_words", a["rng_words"], single)
        skipped = sorted(k for k in c.files if k.startswith("worst_"))
        expected = (set(c.files) | set(t.files) | set(e.files)) - set(skipped) - {"chain_ids"}
        if expected != set(values) - {"rng_words"}:
            raise ValueError("legacy observable coverage mismatch")

    passed = all(row["passed"] for row in values.values())
    trajectory = all(values[k]["exact"] for k in TRAJECTORY)
    roundoff_failures=sorted(k for k,row in values.items()
                         if not row["exact"] and (row["required_exact"] or row["max_scaled"]>64*EPS))
    return dict(passed=passed and trajectory and not roundoff_failures,
                roundoff_failures=roundoff_failures,roundoff_tolerance=64*EPS,legacy_strict=passed and trajectory,
                tolerance=TOL, eps=EPS, scale="abs(new-old)/max(1,abs(new),abs(old))",
                legacy_job=info["job"], legacy_sha256=hashes, legacy_events_both_chains=execution["events"],
                new_generation=receipt, chain_id=0, seed=info["seed"], task_id=info["task_id"],
                sweeps=info["total_sweeps"], measurements=info["measurements"],
                dd_count=int(a["dd"].sum()), tensor_refinements=int(a["refined"].sum()),
                legacy_diagnostics_without_peer=skipped, legacy_block_only=["structure", "spin_one"],
                arrays=len(values), exact=sum(v["exact"] for v in values.values()),
                max_abs=max((v["max_abs"], k) for k, v in values.items()),
                max_scaled=max((v["max_scaled"], k) for k, v in values.items()),
                max_scaled_in_eps=max((v["scaled_in_eps"], k) for k, v in values.items()),
                failures=sorted(k for k, v in values.items() if not v["passed"]), values=values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("new_run", "old_guarded", "report"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    dest = args.report.resolve()
    if any(p.resolve() in dest.parents for p in (args.new_run, args.old_guarded)):
        parser.error("write REPORT.json outside the two input directories")
    result = compare(args.new_run, args.old_guarded)
    write_json(dest, result)
    print(json.dumps({k: v for k, v in result.items() if k != "values"}, sort_keys=True), flush=True)
    raise SystemExit(0 if result["passed"] else 1)
