#!/usr/bin/env python3
"""Check the paired N=18 Ising engine receipts without claiming a speedup."""

from pathlib import Path
import tomllib


RESULTS = Path(__file__).resolve().parents[1] / "results"
ARCHIVE_SHA = "f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8"
PINNED_SHA = "2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a"
CHANNEL_SHA = "3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16"
MODEL_SHA = "179566c2964f0c2b9540806a9b476228ef384236dbd13ca075a8ad1e44f27294"
PROBE_SHA = "f9350e8b8ad1835fb263d578bcace4f9831cb264c16ff1a813a51dd0cafd2c9b"


def load(variant, workers, suffix=""):
    path = RESULTS / f"ising_n18_{variant}_t{workers}{suffix}.toml"
    return tomllib.loads(path.read_text())


def recorded_peak(record):
    samples = [stage["vmhwm_kib"] * 1024 for stage in record["stages"].values()]
    samples += [record["matvec_process_hwm_before_bytes"],
                record["matvec_process_hwm_after_bytes"],
                record["process_peak_rss_final_bytes"]]
    return max(samples)


first_host = None
for workers, suffix in ((1, ""), (64, ""), (64, "_reverse")):
    pinned = load("pinned", workers, suffix)
    channel = load("channel", workers, suffix)
    for variant, record, source_sha in (("pinned", pinned, PINNED_SHA),
                                        ("channel", channel, CHANNEL_SHA)):
        assert record["status"] == "complete", variant
        assert record["N"] == 18 and record["h"] == 3.153
        assert record["V0"] == 4.75 and record["V1"] == 1.0
        assert record["dimension"] == 217548 and record["nev"] == 2
        assert record["L"] == 0 and record["ising_parity"] == 1
        assert record["projection"] == "none" and record["energy_shift"] == -1000.0
        assert record["matvec_workers"] == workers
        assert record["julia_threads"] == workers and record["blas_threads"] == 1
        assert record["matvec_repetitions"] == 30
        assert record["julia_version"] == "1.11.7" and record["fuzzified_version"] == "2.0.1"
        assert record["upstream_commit"] == "877d1403f97a7044645af48df5caa8cd0e211a8a"
        assert record["upstream_archive_sha256"] == ARCHIVE_SHA
        assert record["comp_operator_method_source_sha256"] == source_sha
        assert record["model_description_sha256"] == MODEL_SHA
        assert record["probe_vector_sha256"] == PROBE_SHA
        assert abs(record["physical_eigenvalues"][0] + 26.49149552728) < 1e-8
        assert max(record["relative_residuals"]) < 1e-8
        assert recorded_peak(record) < 32 * 2**30
        first_host = first_host or record["host"]
        assert record["host"] == first_host
    assert max(abs(a - b) for a, b in zip(
        pinned["physical_eigenvalues"], channel["physical_eigenvalues"], strict=True
    )) < 1e-8
    print(
        f"workers={workers}{suffix}: physics/provenance OK; matvec ms "
        f"{pinned['matvec_seconds_each'] * 1e3:.3f} -> "
        f"{channel['matvec_seconds_each'] * 1e3:.3f}; allocated MiB "
        f"{pinned['matvec_allocated_bytes_each'] / 2**20:.3f} -> "
        f"{channel['matvec_allocated_bytes_each'] / 2**20:.3f}; "
        f"max recorded HWM GiB {recorded_peak(pinned) / 2**30:.3f} -> "
        f"{recorded_peak(channel) / 2**30:.3f}"
    )
