"""Validate and summarize an N=10 256-core matvec receipt."""

from pathlib import Path
import statistics
import sys
import tomllib


WORKERS = [1, 8, 16, 32, 64, 128, 256]


def main(path: Path) -> None:
    with path.open("rb") as stream:
        record = tomllib.load(stream)
    assert record["status"] == "complete", record.get("error", "incomplete")
    assert record["dimension"] == 1_934_848
    assert record["composite_channel_count"] == 692
    assert record["segment_spins"] == [1, 1]
    assert record["L"] == 2
    assert record["worker_counts"] == WORKERS
    assert record["julia_threads"] == 256
    assert record["blas_threads"] == 1
    assert record["active_output_owner_tasks"] > 0
    assert record["connectivity_work_items"] > 0
    assert len(record["batches"]) == 2 * len(WORKERS)

    baseline = statistics.median(
        record["batches"][f"pass{p}_workers1"]["seconds_per_call"]
        for p in (1, 2)
    )
    print(
        "worker  ms/call  speedup  MiB/call  mean_cpu_cores  "
        "rel_error_max  task_count"
    )
    for w in WORKERS:
        batches = [record["batches"][f"pass{p}_workers{w}"] for p in (1, 2)]
        for batch in batches:
            assert batch["workers"] == w
            assert batch["calls"] == record["repetitions_per_batch"]
            assert batch["relative_error_vs_one_worker"] <= 1e-10
            assert batch["maxabs_error_vs_one_worker"] <= 1e-10
            assert batch["spawned_tasks"] == min(w, record["active_output_owner_tasks"])
        seconds = statistics.median(b["seconds_per_call"] for b in batches)
        mib = statistics.median(b["allocated_bytes_per_call"] for b in batches) / 2**20
        cores = statistics.median(b["mean_cpu_cores"] for b in batches)
        rel = max(b["relative_error_vs_one_worker"] for b in batches)
        print(
            f"{w:6d}  {1000 * seconds:7.2f}  {baseline / seconds:7.2f}  "
            f"{mib:8.2f}  {cores:14.2f}  {rel:13.2e}  "
            f"{batches[0]['spawned_tasks']:10d}"
        )
    print("output owner tasks:", record["active_output_owner_tasks"])
    print("connectivity work items:", record["connectivity_work_items"])
    print("source SHA-256:", record["comp_operator_source_sha256"])
    print("probe SHA-256:", record["probe_sha256"])


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_n10_matvec.py receipt.toml")
    main(Path(sys.argv[1]))
