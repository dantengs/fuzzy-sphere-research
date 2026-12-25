"""Verify the archived replays and summarize fixed-core and rotated-core timings."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STAGES = ("baseline", "layer", "bridge", "greens")


def sha256(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(data)
    return checksum.hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def replay(directory, n, replica):
    doc = read(directory / "comparison.json")
    stages = doc["stages"]
    ref = stages["baseline"]
    for stage, metadata in stages.items():
        expected = {"baseline": ("numba", "reference", "reference"),
                    "layer": ("cpp", "reference", "reference"),
                    "bridge": ("cpp", "shared", "reference"),
                    "greens": ("cpp", "shared", "cached")}[stage]
        assert tuple(metadata[key] for key in ("backend", "bridge", "green")) == expected
        assert metadata["blas"] and all(p["num_threads"] == 1 for p in metadata["blas"])
        if metadata != read(directory / stage / "timing.json"):
            raise ValueError(f"Timing changed for {directory}/{stage}")
        for kind in ("trace", "checkpoint"):
            raw = directory / stage / (kind + ".npz")
            if sha256(raw) != metadata[kind + "_sha256"]:
                raise ValueError(f"Local raw data checksum mismatch: {raw}")
    assert ref["total_sweeps"] == {8: 1520, 12: 1720}[n]
    assert ref["measurements"] == 360 and ref["n"] == n and ref["replica"] == replica
    assert all(t["host"] == ref["host"] for t in stages.values())
    assert {k for k, v in stages["layer"]["source_sha256"].items()
            if v != ref["source_sha256"][k]} == {"propagator.py"}
    assert stages["bridge"]["source_sha256"] == stages["greens"]["source_sha256"]
    assert (stages["layer"]["library_sha256"] == stages["bridge"]["library_sha256"]
            == stages["greens"]["library_sha256"])
    checks = {}
    for pair, item in doc["differences"].items():
        a = item["arrays"]
        peak = max(a, key=lambda k: a[k]["max_scaled"])
        raw_peak = max(a, key=lambda k: a[k]["max_abs"])
        checks[pair] = dict(passed=item["passed"], checked_arrays=len(a),
            different_decisions=a["trace/accepted_bits"]["different_decisions"],
            exact_fields=a["checkpoint/final_fields"]["max_abs"] == 0,
            max_scaled=a[peak]["max_scaled"], max_scaled_key=peak,
            max_absolute=a[raw_peak]["max_abs"], max_absolute_key=raw_peak)
    row = dict(n=n, replica=replica, chain_ids=ref["chain_ids"], seed=ref["seed"],
        sweeps=ref["total_sweeps"], measurements=ref["measurements"],
        slice_decisions=len(ref["chain_ids"]) * ref["slices"] * ref["total_sweeps"],
        seconds={s: stages[s]["elapsed_s"] for s in STAGES},
        dd={s: stages[s]["dd_chain_measurements"] for s in STAGES},
        cpus={s: stages[s]["cpu"] for s in STAGES},
        midpoint_fallback_calls={s: len(stages[s]["midpoint_fallback_calls"])
                                 for s in ("bridge", "greens")},
        comparisons=checks)
    fixed = directory / "fixed_path_times.json"
    if fixed.exists():
        info = read(fixed)
        assert info["checkpoint_sha256"] == ref["checkpoint_sha256"]
        row["fixed_path_ratios"] = {key: info[key]["ratio"] for key in ("layer", "bridge", "green")}
    return row


def run():
    manifest = read(ROOT / "run_manifest.json")
    for name, digest in manifest["files_sha256"].items():
        if sha256(ROOT / name) != digest:
            raise ValueError(f"Digest mismatch for archived input {name}")
    groups = [replay(ROOT / "release" / "full" / f"N{n}_r{rep}", n, rep)
              for n in (8, 12) for rep in (0, 1)]
    by_size = []
    for n in (8, 12):
        rows = [row for row in groups if row["n"] == n]
        mean = {s: sum(r["seconds"][s] for r in rows) / len(rows) for s in STAGES}
        by_size.append(dict(n=n, mean_wall_seconds=mean,
            cumulative_speedup={s: mean["baseline"]/mean[s] for s in STAGES},
            marginal_speedup={s: mean[prev]/mean[s] for prev,s in zip(STAGES, STAGES[1:])},
            full_speedups_per_replica=[r["seconds"]["baseline"]/r["seconds"]["greens"] for r in rows],
            wall_time_saved_fraction=1.-mean["greens"]/mean["baseline"]))
    rotation = replay(ROOT / "rotation" / "full" / "N12_r1", 12, 1)
    rotated_check = read(ROOT / "rotation" / "local_verification.json")
    assert rotated_check["rotated_seconds"] == rotation["seconds"]
    rotation["same_stage_vs_fixed"] = rotated_check["equivalent_stages"]
    rotation["affinity"] = rotated_check["affinity"]
    rotation["ratios"] = rotated_check["rotated_ratios"]
    passed = (all(check["passed"] for row in groups+[rotation]
                  for check in row["comparisons"].values())
              and all(item["different_acceptance_decisions"] == 0 and item["max_scaled"] <= 1.e-9
                      for item in rotated_check["equivalent_stages"].values()))
    result = dict(passed=passed, by_size=by_size, groups=groups, n12_chain1_rotation=rotation)
    (ROOT / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps({"passed": passed, "by_size": by_size}, indent=2))
    if not passed:
        raise SystemExit("Numerical replay failed")


if __name__ == "__main__":
    run()
