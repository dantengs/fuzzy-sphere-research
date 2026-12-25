"""Prepare an isolated replacement for the dependency-killed coordinator."""
import argparse
import json
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("repair_job", type=int)
p.add_argument("repair_output")
p.add_argument("repair_resources")
p.add_argument("--checks-job", type=int)
a = p.parse_args()
assert a.repair_job > 2729
root = Path(__file__).resolve().parent
remote = "/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922"
assert a.repair_output.startswith(remote + "/results/")
assert a.repair_resources.startswith(a.repair_output + "/")
c = json.loads((root / "conditional_e2e_config.json").read_text())
c["targets"]["vector"] = {"directory": a.repair_output, "builder_job": a.repair_job}
c["additional_cold_jobs"] = [2710, 2722]
c["resource_evidence"].append({"kind": "measured_vector_recovery", "producer_job": a.repair_job, "path": a.repair_resources})
if a.checks_job:
    c["additional_cold_jobs"].append(a.checks_job)
    c["resource_evidence"].extend([
        {"kind": "measured_N10_recovery_diagnostic", "producer_job": a.checks_job,
         "path": remote + "/results/N10_vector_repair_diagnostic_v1/telemetry/resources.json"},
        {"kind": "development_N6_repair_fixture_separate_from_N10_cold_work", "producer_job": a.checks_job,
         "path": remote + "/results/N6_vector_repair_v1/telemetry/resources.json"}])
c["recovery_provenance"] = {"failed_vector_job": 2722, "previous_coordinator": 2729,
    "scope": "Old coordinator absent with no output after failed prerequisite; terminal Slurm state unavailable. Preserve failed build and repair costs; frozen production source unchanged."}
(root / "conditional_e2e_recovery_config.json").write_text(json.dumps(c, indent=2), encoding="utf-8")
script = (root / "conditional_e2e.sbatch").read_text()
script = script.replace("afterok:2727:2720:2721:2722", f"afterok:{a.repair_job}:2720:2721")
script = script.replace("conditional_e2e.py", "conditional_e2e_recovery.py")
script = script.replace("conditional_e2e_config.json", "conditional_e2e_recovery_config.json")
script = script.replace("b033-conditional-e2e", "b033-recovery-e2e")
(root / "conditional_e2e_recovery.sbatch").write_bytes(script.encode("utf-8"))
print("Prepared replacement; not submitted.")
