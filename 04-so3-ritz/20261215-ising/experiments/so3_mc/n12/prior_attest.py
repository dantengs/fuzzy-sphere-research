"""Second, isolated check of the five N=5 verification receipts, no physical input."""
from hashlib import sha256
import json
from pathlib import Path
import re


AUDITOR = "25a429e6e25f8d21fee63b83e6f9f9cb1c23077116a8ddce6dad916cfe61551c"
RECEIPTS = {
    "vmc": "cc77ed92ff898e7213eb771432447a1a8c0bb96c5a3e21ed9e8cd7b070e67524",
    "walk": "04b68623794ac41be1a29db138707a1ad97c9501e6134f71d5a6f99570652633",
    "af04": "03466539e530048588f36446903f9a627828fbf3b091d35f431d437eddff1f9d",
    "af02": "53cf0820037ea9f011289902854d60ac30c62d63583049f85c49844dbd94bddc",
    "ed": "89ada3913cd19f81b814bc23a20d7f6319b93cf41d47c73cc62ddb5a0c32a953",
}
PINS = dict(
    mc="5fb5f0bb35ba53407774a836ca07e26c0d400d0d292e885d6a428ede1f56d462",
    walk="d8a8e8da4b9a93944d3f5fca1387f6885286be59cb1cc304a87ccee99b1db88d",
    ed="2d87417d0ba5d106f3a5413d044f7d7403a78624362623ce6a52f9297166b68c",
)
RAW = {"af04": "fields_n5_400.npz", "af02": "fields_n5_200.npz",
       "vmc": "vmc_n5_0.npz", "walk": "walk_n5.npz"}


def unique(items):
    data = dict(items)
    assert len(data) == len(items)
    return data


def require_hashes(files):
    assert files and all(re.fullmatch(r"[0-9a-f]{64}", v) for v in files.values())


def run(label, source, out):
    assert __debug__ and label in RECEIPTS
    assert {p.name for p in source.iterdir()} == {"audit.json"}
    assert not any(out.iterdir())
    raw = (source/"audit.json").read_bytes()
    doc = json.loads(raw, object_pairs_hook=unique)
    assert doc["auditor"] == AUDITOR and doc["label"] == label
    assert doc["versions"] == ["3.9.25", "2.0.2", "1.13.1", "0.60.0"]
    assert doc["schema"] == "prior/1" and doc["stage"] == "done"
    assert doc["integrity"] == doc["implementation"] == "PASS"
    assert doc["status"] == "VERIFIED_WITHIN_SCOPE" and "private_failure" not in doc
    assert doc["receipt"] == RECEIPTS[label]
    original = doc["snapshot"]
    require_hashes(original)
    pin = sha256("\n".join(f"{k}:{v}" for k, v in sorted(original.items())).encode())
    assert doc["source_pin"] == pin.hexdigest() == PINS.get(label, PINS["mc"])
    files = doc["inputs"]
    require_hashes(files)
    binding = dict(label=label, receipt=RECEIPTS[label], files=files)
    encoded = json.dumps(binding, allow_nan=False, sort_keys=True, separators=(",", ":"))+"\n"
    assert sha256(encoded.encode()).hexdigest() == doc["inventory_pin"]
    checks = ["authenticated archive membership", "inventory and reviewed snapshot"]
    if label == "ed":
        assert set(files) == {"reference.json"}
        checks.extend([
            "original ED solver and residual replay",
            "independent basis, Hamiltonian, SO(5), parity and two rotations",
            "sector spectra, degenerate weights, Ritz roots, paths and gaps",
            "independent coherent-frame transfer 0.04",
            "independent coherent-frame transfer 0.02",
        ])
    else:
        assert set(files) == {RAW[label], "complete.json", "inputs.json",
                              "walk.json" if label == "walk" else "estimates.json"}
        assert doc["archived_bitwise_groups"] == doc["replayed_groups"] == 128
        checks.extend([
            "metadata, raw schema and physical invariants",
            "PCG64DXSM keys and distinct initial states",
            "all raw groups, diagnostics and group zero",
            "original estimator regression",
            ("endpoint diagnostics, flags, paired slopes and jackknife"
             if label in ("af02", "af04") else
             "generalized Ritz pencils, residuals, rank stability, "
             "paired jackknife, omissions and contribution shares"),
        ])
    assert doc["checks"] == checks
    verified = dict(label=label, prior_audit=sha256(raw).hexdigest(), coverage=checks,
                    audited_receipt=RECEIPTS[label], verified=True, scope="proof schema and provenance")
    with (out/"audit.json").open("x", encoding="utf8") as f:
        json.dump(verified, f, allow_nan=False, sort_keys=True)
