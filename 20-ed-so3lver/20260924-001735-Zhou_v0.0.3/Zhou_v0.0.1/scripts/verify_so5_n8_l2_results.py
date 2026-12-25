#!/usr/bin/env python3
"""Verify the physically matched N=8 SO(5) L=2 subgroup receipts."""

from hashlib import sha256
from math import sqrt
from pathlib import Path
import tomllib


RESULTS = Path(__file__).resolve().parents[1] / "results"
PREFIX = "so5_n8_l2_s0s0_"
ARCHIVE_SHA = "f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8"
PINNED_SHA = "2ee94acd7296393f94ccdbd619f4a7507186d97b05ae14d1782425e909e0475a"
CHANNEL_SHA = "3f25f710585c78e84f25a047bff0a236e70dc3b6cab784195b7bd597fcb99a16"
MODEL_SHA = "34dcb27275ea5365045b278d048aa3b52d452a35159419a805ec2c26ee6a9c23"
PROBE_SHA = "61085356b2f9e9ce39e2eb5f1fd21aefd83ad5d42de35445c5a119c7ccf52fe8"
BASIS_EXPECTED_SHA = "9d79dcb3ed2f46261bd195356bf53841188bebc245fe4f115401ed6e6c361e76"
BASIS_SHA = sha256((RESULTS / "so5_n8_basis.bin").read_bytes()).hexdigest()
assert BASIS_SHA == BASIS_EXPECTED_SHA


def load(name):
    return tomllib.loads((RESULTS / f"{PREFIX}{name}.toml").read_text())


def norm(values):
    return sqrt(sum(x * x for x in values))


def max_recorded_rss(receipt):
    samples = [sample[key] for sample in receipt["stages"].values()
               for key in ("process_live_rss_bytes", "process_peak_rss_bytes")]
    samples += [sample[key] for sample in receipt["matvec_sweep"].values()
                for key in ("live_rss_before_bytes", "live_rss_after_bytes",
                            "process_hwm_before_bytes", "process_hwm_after_bytes")]
    return max(samples)


basis = load("basis_preflight")
operator = load("operator_preflight")
assert basis["status"] == "basis_preflight_complete"
assert operator["status"] == "operator_preflight_complete"
assert basis["dimension"] == operator["dimension"] == 14700
assert basis["segment_dimensions"] == operator["segment_dimensions"] == [384, 384]
assert basis["segment_basis_output_sha256"] == operator["segment_basis_input_sha256"] == BASIS_SHA
assert operator["composite_operator_pairs"] == 234


def verify_pair(suffix):
    pinned = load("pinned" + suffix)
    channel = load("channel" + suffix)
    for receipt, source_sha in ((pinned, PINNED_SHA), (channel, CHANNEL_SHA)):
        assert receipt["status"] == "complete"
        assert receipt["N"] == 8 and receipt["ne"] == 16
        assert receipt["V0"] == -0.8904 and receipt["two_L"] == 4 and receipt["L"] == 2.0
        assert receipt["segment_spins"] == [0, 0] and receipt["C_character"] == "unprojected"
        assert receipt["dimension"] == 14700 and receipt["composite_channels"] == 301
        assert receipt["nev_requested"] == 16 and receipt["nev_returned"] == 17
        assert len(receipt["energies"]) == len(receipt["relative_residuals"]) == 17
        assert abs(receipt["energies"][0] - 15.8659298326578) < 1e-8
        assert receipt["solve_workers"] == 16 and receipt["sweep_workers"] == [1, 4, 16, 64]
        assert receipt["matvec_repetitions"] == 100
        assert receipt["upstream_archive_sha256"] == ARCHIVE_SHA
        assert receipt["comp_operator_method_source_sha256"] == source_sha
        assert receipt["model_description_sha256"] == MODEL_SHA
        assert receipt["probe_vector_sha256"] == PROBE_SHA
        assert receipt["segment_basis_input_sha256"] == BASIS_SHA
        assert max(receipt["relative_residuals"]) < 1e-8
        assert max_recorded_rss(receipt) < 16 * 2**30
    assert pinned["host"] == channel["host"]
    for key in ("composite_idsec", "composite_ptr_st", "connectivity_colptr",
                "connectivity_rowid", "connectivity_idel"):
        assert pinned[key] == channel[key], key
    assert pinned["nev_returned"] == channel["nev_returned"]
    assert max(abs(x - y) for x, y in zip(pinned["energies"], channel["energies"], strict=True)) < 1e-8
    for workers in (1, 4, 16, 64):
        a = pinned["matvec_sweep"][str(workers)]
        b = channel["matvec_sweep"][str(workers)]
        delta = [x - y for x, y in zip(a["output"], b["output"], strict=True)]
        assert norm(delta) / max(norm(a["output"]), 1e-300) < 1e-10
        assert max(map(abs, delta)) < 1e-10
        assert b["relative_error_vs_reference"] < 1e-10
        assert b["maxabs_error_vs_reference"] < 1e-10
        print(f"{suffix or 'contended'} workers={workers}: physics OK; "
              f"matvec ms {a['seconds_each'] * 1e3:.3f} -> {b['seconds_each'] * 1e3:.3f}; "
              f"allocated MiB {a['allocated_bytes_each'] / 2**20:.3f} -> "
              f"{b['allocated_bytes_each'] / 2**20:.3f}")
    assert channel["owner_diagnostic_status"] == "complete"
    for key in ("owner_diagnostic_original", "owner_diagnostic_priority"):
        assert channel[key]["output_relative_error"] < 1e-10
    if suffix:
        assert pinned["payload_inventory_status"] == channel["payload_inventory_status"] == "complete"
        assert pinned["payload_inventory"] == channel["payload_inventory"]
    print(f"{suffix or 'contended'} maximum observed RSS lower bound GiB: "
          f"{max_recorded_rss(pinned) / 2**30:.3f} -> "
          f"{max_recorded_rss(channel) / 2**30:.3f} (pinned -> channel)")
    inconsistent = [name for name, record in (("pinned", pinned), ("channel", channel))
                    if any(sample["live_rss_after_bytes"] > sample["process_hwm_after_bytes"]
                           for sample in record["matvec_sweep"].values())]
    if inconsistent:
        print(f"{suffix or 'contended'} Sys.maxrss below later VmRSS sample: {inconsistent}")


verify_pair("")
clean_pinned = RESULTS / f"{PREFIX}pinned_clean.toml"
clean_channel = RESULTS / f"{PREFIX}channel_clean.toml"
assert clean_pinned.exists() == clean_channel.exists()
if clean_pinned.exists():
    verify_pair("_clean")
