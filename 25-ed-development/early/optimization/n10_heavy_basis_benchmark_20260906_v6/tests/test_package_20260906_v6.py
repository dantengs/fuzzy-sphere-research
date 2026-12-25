#!/usr/bin/env python3
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


worker = read("basis_worker_20260906_v6.jl")
guard = read("cgroup_guard_20260906_v6.sh")
probe = read("slurm_cpu1g_probe_20260906_v6.sh")
basis = read("slurm_single48_basis_20260906_v6.sh")
submit = read("preflight_submit_20260906_v6.sh")
manifest = read("generate_manifest_20260906_v6.sh")
verify = read("verify_package_20260906_v6.sh")
inputs = read("verify_fixed_inputs_20260906_v6.sh")
all_text = "\n".join(read(path.name) for path in ROOT.iterdir() if path.is_file())

for forbidden in ("GetEigensystem", "OpMat(", "single128", "single256", "dual128"):
    require(forbidden not in all_text, f"forbidden route: {forbidden}")

require("basis.cffac[config_id]" in worker, "active cffac access missing")
require("update_array_bytes!(ctx, \"cffac\"" not in worker, "inactive cffac backing array hashed")
require("group == -1" in worker and "seen[config_id]" in worker, "active coverage audit missing")
require("EXPECTED_DIM_BY_RY" in worker and "Set(" not in worker, "Ry-specific dimensions not enforced")
require("worker/guard cgroup mismatch" in worker, "worker does not verify its actual cgroup")
require("little-endian" in worker and "reinterpret(UInt8, UInt16[1])" in worker, "endianness gate missing")
require("SHA.SHA2_256_CTX()" in worker and "SHA.sha256_ctx" not in worker, "executable SHA context missing")
require("active_coordinate_self_test" in worker and "inactive coefficient entered digest" in worker, "active digest runtime self-test missing")

for required in ("--pid=", "--pgid=", "--cgroup=", "--limit-bytes="):
    require(required in guard, f"guard option missing: {required}")
require('"/proc/$pid/cgroup"' in guard and 'actual == "$cgroup"' not in guard, "guard source check malformed")
require('[[ "$actual" == "$cgroup" ]]' in guard, "guard does not bind target PID to cgroup")
require("peak > limit_bytes" in guard and "oom_kill != 0" in guard and "oom != 0" in guard and "oom_group_kill != 0" in guard, "peak/OOM enforcement missing")

require("setsid" not in probe and "srun" in probe and "/bin/bash -c" in probe and "payload.pid" in probe and "--limit-bytes=1" in probe, "absolute Slurm payload kill probe missing")
require("PROBE_KILL_PROPAGATION_PASS" in probe and "PROBE_PASS.receipt.tmp" in probe, "atomic probe evidence missing")
require("active_coordinate_self_test()" in probe and "worker_self_test.txt" in probe, "probe does not execute digest self-test")
require("verify_package_20260906_v6.sh" in probe and "verify_fixed_inputs_20260906_v6.sh" in probe, "compute-node verification missing")

require(basis.count("launch_guarded_build build") == 2, "two guarded builds required")
require("--mem=350G" in basis and "guard_limit_bytes=354334801920" in basis, "memory safety margin missing")
require("build1/basis_fingerprint.tsv" in basis and "build2/basis_fingerprint.tsv" in basis, "independent comparison missing")
require("--cpu-bind=cores" in basis and "--mem-bind=local" in basis, "binding contract missing")
require("BENCHMARK_DIAGNOSTIC_COMPLETE" in basis, "diagnostic-only final status missing")
require('kill -0 "$launcher"' in basis and 'kill -0 "$guard"' in basis, "guard liveness watchdog missing")

require("! -name PACKAGE_MANIFEST.sha256" in manifest, "manifest self-inclusion")
require("extra or missing package file" in verify and "realpath -e" in verify, "package exact-set gate missing")
for digest in (
    "269c9ebf35df86b9970c83cc4233a15e589fd94a087143457c07e37672576288",
    "6a247b7b531c86f7c552c3602165e135b7f64cce14933b8d3337c22c38ad13fe",
    "0f885f70accbee4c491c1b162e840dccceb8c6bbcccc9242df146713f913318c",
    "d6588444da12bc6af10c8e39e64ad98a8772e30584f5a7fda08c14b0e21b3076",
):
    require(digest in inputs, f"fixed input digest missing: {digest}")

require("I_APPROVE_DQCP_N10_HEAVY_BASIS_V6" in submit, "submission acknowledgement missing")
require("mktemp -d" in submit and 'fixed_inputs.tsv"' in submit, "preflight output must not pre-exist")
require("scontrol show job -o" in submit and "JobState=COMPLETED" in submit and "ExitCode=0:0" in submit, "completed probe gate missing")
require("cgroup_log_sha256=" in submit and "PROBE_KILL_PROPAGATION_PASS" in submit, "probe payload evidence is not rebound")
require("--dependency" not in submit, "basis must not be prequeued")
require("example-node-384-4" not in re.sub(r"#SBATCH --exclude=example-node-384-4", "", basis), "excluded node leaked into route")

print("PASS: v6 static safety contract")
