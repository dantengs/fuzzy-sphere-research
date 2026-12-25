"""The production afterok dependency is released only after this physics gate."""
import json
from pathlib import Path
import sys

root = Path(sys.argv[1])
summary = json.loads((root / "summary.json").read_text())
controller = json.loads((root / "controller.json").read_text())
assert summary["status"] == controller["status"] == "complete"
assert summary["Norb"] == 4 and summary["accepted_blocks"] == 12 and summary["accepted_transitions"] == 2
ope = summary["raw_ope"]
assert abs(ope["lambda_phi_phi_S_raw"] - .2452215677137) < 1e-10
assert abs(ope["lambda_phi_phi_T2_bootstrap_raw"] - .79561473170694) < 1e-10
receipts = list(root.rglob("*.resources.json"))
assert len(receipts) == 26
for path in receipts:
    r = json.loads(path.read_text())
    assert r["status"] == "complete" and r["cpu_seconds"] > 0 and r["wait4_peak_rss_bytes"] > 0
print("PREFLIGHT_ACCEPTED: 12 blocks, 2 raw OPE transitions, independent N4 values and 26 Linux resource receipts")
