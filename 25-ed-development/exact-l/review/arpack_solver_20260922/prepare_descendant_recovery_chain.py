"""Prepare a separate coordinator config after descendant recovery is submitted."""
import argparse
import hashlib
import json
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("repair_job", type=int)
p.add_argument("checks_job", type=int)
p.add_argument("repair_output")
p.add_argument("small_output")
a = p.parse_args()
root = Path(__file__).resolve().parent
remote = "/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922"
assert a.repair_job > 2734 and a.checks_job > 2734
assert all(x.startswith(remote + "/results/") for x in (a.repair_output, a.small_output))
c = json.loads((root / "conditional_e2e_recovery_config.json").read_text())
c["targets"]["descendant"] = {"directory": a.repair_output, "builder_job": a.repair_job}
c["additional_cold_jobs"] = sorted(set(c["additional_cold_jobs"] + [2721]))
c["resource_evidence"].extend([
    {"kind": "measured_descendant_recovery", "producer_job": a.repair_job,
     "path": a.repair_output + "/telemetry/resources.json"},
    {"kind": "development_N6_descendant_repair_fixture_separate_from_N10_cold_work",
     "producer_job": a.checks_job, "path": a.small_output + "/telemetry/resources.json"},
])
c["recovery_provenance"]["failed_descendant_job"] = 2721
c["recovery_provenance"]["previous_coordinators"] = [2729, 2734]
c["recovery_provenance"]["scope"] = (
    "Previous coordinators absent with no output after failed prerequisites; terminal Slurm states unavailable. "
    "Preserve failed vector2722 and descendant2721, diagnostic and repair costs. Frozen production code unchanged."
)
config_path = root / "conditional_e2e_descendant_recovery_config.json"
script_path = root / "conditional_e2e_descendant_recovery.sbatch"
assert not config_path.exists() and not script_path.exists(), "Refusing to overwrite a prepared coordinator"
config_path.write_text(json.dumps(c, indent=2), encoding="utf-8")
script = (root / "conditional_e2e_recovery.sbatch").read_text()
script = script.replace("afterok:2733:2720:2721", f"afterok:2733:2720:{a.repair_job}")
script = script.replace("conditional_e2e_recovery_config.json", config_path.name)
script_path.write_bytes(script.encode())
for path in (config_path, script_path):
    print(path.name, hashlib.sha256(path.read_bytes()).hexdigest())
print("Prepared only; no jobs submitted.")
