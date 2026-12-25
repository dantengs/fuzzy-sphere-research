#!/usr/bin/env python3
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[1]
def text(name): return (root / name).read_text(encoding="utf8")
def check(value, message):
    if not value: raise AssertionError(message)

provenance = text("PROVENANCE.tsv")
for line in ("task_id\t3", "shard_id\tn10_pair_05_06", "e0\t13.317396353877907", "expected_basis_dims\t21794580,21770609"):
    check(line in provenance, line)
worker = text("basis_worker_20260906_v3.jl")
for forbidden in ("GetEigensystem", "OpMat(", "Serialization", "full_kk_compute"):
    check(forbidden not in worker, forbidden)
check("cfs.conf" in worker and "cfgr" in worker and "cffac" in worker and "grel" in worker and "grsz" in worker and "SHA.update!" in worker, "stream hash")
check("require_cgroup()" in worker and "INDEPENDENT_REVERIFY_PASS" in worker, "cgroup/reverify")
check('parse(Int,d["task"])==TASK_ID' in worker and 'const E0=13.317396353877907' in text("basis_contract_20260906_v3.jl"), "wrong task/E0 rejected")
check("Set(x.dim for x in rs)==EXPECTED_DIMS" in worker, "wrong dimension rejected")
shells = ["cgroup_guard_20260906_v3.sh", "slurm_cpu1g_probe_20260906_v3.sh", "slurm_single48_basis_20260906_v3.sh", "preflight_submit_20260906_v3.sh", "verify_package_20260906_v3.sh"]
for shell in shells:
    result = subprocess.run(["bash", "-n", str(root / shell)], capture_output=True, text=True)
    # The Windows desktop sandbox can deny the WSL service; retain structural
    # checks in that situation while CI/Linux still enforces bash parsing.
    output = (result.stdout + result.stderr).replace("\x00", "")
    if result.returncode and "E_ACCESSDENIED" not in output:
        raise RuntimeError(output)
guard, probe, single, submit, verify = map(text, shells)
check('"$rel" != /' in guard and "slurmstepd.scope" in guard and "realpath -e" in guard, "cgroup resolver")
check("--kill-at-gib=0" in probe and "srun" in probe and "PROBE_KILL_PROPAGATION_PASS" in probe, "probe")
check("FuzzifiED_jll" in probe and "PROBE_PASS.receipt" in probe and "AuthenticAMD" in probe, "probe runtime receipt")
check("guard.barrier" in single and "module purge" in single and "JULIA_DEPOT_PATH" in single, "single48")
check("env -i" in single and "DQCP_BENCH" not in single, "environment pollution")
check("--export=NONE" in submit and "I_APPROVE_DQCP_N10_HEAVY_BASIS_V3" in submit, "submission")
check("submit-probe" in submit and "submit-basis" in submit and "sacct" in submit and "--dependency" not in submit, "two phase submission")
check("extra/missing package file" in verify and "ancestor symlink" in verify, "tamper")
for forbidden in ("single128", "single256", "dual128"):
    check(forbidden not in "\n".join(text(item) for item in shells), forbidden)
print("PASS: v3 static safety contract")
