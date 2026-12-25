#!/usr/bin/env python3
"""Linux serial solve -> C2-label -> raw-OPE controller. Python >= 3.11.

No ED implementation lives here. Julia children own all large numerical data.
wait4 (never Popen.poll/wait) reaps each child and obtains its actual rusage.
The sampled RSS/HWM guard is not a kernel/cgroup hard memory limit.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import signal
import socket
import subprocess
import sys
import time
import tomllib
import uuid


class AcceptanceError(RuntimeError):
    pass


class StopRequested(RuntimeError):
    pass


def sha_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp." + uuid.uuid4().hex)
    payload = (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    try:
        with temporary.open("xb") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def json_hash(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                    allow_nan=False).encode()).hexdigest()


def below(path, root):
    path = Path(path).resolve()
    if not path.is_relative_to(Path(root).resolve()):
        raise AcceptanceError(f"path escapes intended directory: {path}")
    return path


def finite_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def finite_array(values, name, minimum=1):
    if not isinstance(values, list) or len(values) < minimum or not all(finite_number(v) for v in values):
        raise AcceptanceError(f"invalid/nonfinite {name}")
    return values


def parse_cpu_list(text):
    cpus = set()
    for part in text.strip().split(","):
        if not part:
            continue
        values = part.split("-")
        lo = int(values[0]); hi = int(values[-1])
        if lo < 0 or hi < lo or len(values) > 2:
            raise ValueError("invalid CPU list")
        cpus.update(range(lo, hi + 1))
    return cpus


def choose_physical_cpus(allowed, threads, topology_root=Path("/sys/devices/system/cpu")):
    """Choose one allowed logical CPU from each physical SMT-sibling set."""
    groups = {}
    details = []
    for cpu in sorted(allowed):
        topology = Path(topology_root) / f"cpu{cpu}" / "topology"
        siblings = tuple(sorted(parse_cpu_list((topology / "thread_siblings_list").read_text())))
        if cpu not in siblings:
            raise AcceptanceError(f"invalid topology for CPU {cpu}")
        groups.setdefault(siblings, []).append(cpu)
        details.append({"cpu": cpu, "package": int((topology / "physical_package_id").read_text()),
                        "core": int((topology / "core_id").read_text()), "siblings": list(siblings)})
    if len(groups) < threads:
        raise AcceptanceError(f"only {len(groups)} physical cores in allowed affinity; need {threads}")
    selected = sorted(min(v) for v in groups.values())[:threads]
    if not set(selected) <= set(allowed):
        raise AcceptanceError("attempt to exceed original CPU affinity")
    return selected, {"original_allowed_logical_cpus": sorted(allowed),
                      "available_physical_cores": len(groups), "selected_logical_cpus": selected,
                      "allocated_physical_cores": threads, "topology": details,
                      "policy": "one originally-allowed logical CPU per physical SMT-sibling set"}


def establish_affinity(threads, n, require_epyc9755=False):
    if sys.platform != "linux":
        raise AcceptanceError("production controller requires Linux /proc and os.wait4")
    host = socket.gethostname().split(".")[0]
    if (n == 10 or require_epyc9755) and not re.fullmatch(r"example-node-384-[A-Za-z0-9_-]+", host):
        raise AcceptanceError(f"production N10 requires example-node-384-*; got {host}")
    requested = os.environ.get("SLURM_CPUS_PER_TASK")
    if n == 10 and (not os.environ.get("SLURM_JOB_ID") or requested is None):
        raise AcceptanceError("N10 requires an explicit Slurm job and CPUS_PER_TASK")
    if requested is not None and int(requested) != threads:
        raise AcceptanceError("--threads must equal SLURM_CPUS_PER_TASK physical-core contract")
    original = os.sched_getaffinity(0)
    selected, receipt = choose_physical_cpus(original, threads)
    os.sched_setaffinity(0, selected)
    if os.sched_getaffinity(0) != set(selected):
        raise AcceptanceError("CPU affinity restriction did not take effect")
    receipt.update(host=host, slurm_job_id=os.environ.get("SLURM_JOB_ID"),
                   slurm_cpus_per_task=requested)
    return receipt


def proc_snapshot(pid, proc_root=Path("/proc"), ticks=None, page_size=None):
    ticks = os.sysconf("SC_CLK_TCK") if ticks is None else ticks
    page_size = os.sysconf("SC_PAGE_SIZE") if page_size is None else page_size
    root = Path(proc_root) / str(pid)
    text = (root / "stat").read_text()
    # comm may contain spaces and ')' characters. Everything after its LAST
    # closing parenthesis starts at field3 (state).
    fields = text[text.rfind(")") + 1:].split()
    utime, stime = int(fields[11]) / ticks, int(fields[12]) / ticks
    values = {}
    for line in (root / "status").read_text().splitlines():
        if ":" in line:
            key, value = line.split(":", 1)
            values[key] = value.strip()
    def kb(key, default=0):
        return int(values[key].split()[0]) * 1024 if key in values else default
    rss = kb("VmRSS", int(fields[21]) * page_size)
    return {"rss_bytes": rss, "hwm_bytes": kb("VmHWM", rss),
            "swap_bytes": kb("VmSwap"), "user_cpu_seconds": utime,
            "system_cpu_seconds": stime, "cpu_seconds": utime + stime,
            "starttime_ticks": int(fields[19]), "allowed_cpus": values.get("Cpus_allowed_list", "")}


def run_child(command, *, log_path, telemetry_path, seconds_limit, memory_bytes,
              physical_cores, env=None, interval=1.0, affinity=None):
    """Run exactly one owned child and reap it with wait4, preserving failures."""
    if sys.platform != "linux" or not hasattr(os, "wait4"):
        raise AcceptanceError("run_child resource accounting is Linux-only")
    started = time.monotonic(); samples = []
    result = {"status": "starting", "command": list(map(str, command)),
              "started_unix": time.time(), "wall_limit_seconds": seconds_limit,
              "memory_limit_bytes": memory_bytes, "allocated_physical_cores": physical_cores,
              "memory_guard": "sampled process RSS/HWM; Slurm cgroup is the separate hard limit",
              "samples": samples}
    atomic_json(telemetry_path, result)
    child = None; usage = None; wait_status = None; caught = None
    reason = None; killed = False
    Path(log_path).parent.mkdir(parents=True, exist_ok=True)
    try:
        with Path(log_path).open("wb") as log:
            child = subprocess.Popen(list(map(str, command)), env=env, stdout=log,
                                     stderr=subprocess.STDOUT, start_new_session=True)
            result.update(status="running", pid=child.pid)
            atomic_json(telemetry_path, result)
            while True:
                # Do not call Popen.poll()/wait(): they would consume the wait
                # status and lose the wait4 rusage.
                pid, status, ru = os.wait4(child.pid, os.WNOHANG)
                if pid:
                    wait_status, usage = status, ru
                    break
                elapsed = time.monotonic() - started
                try:
                    sample = proc_snapshot(child.pid)
                    sample["wall_seconds"] = elapsed
                    samples.append(sample)
                    if affinity is not None:
                        actual = parse_cpu_list(sample["allowed_cpus"])
                        if actual and not actual <= set(affinity):
                            reason = "child_affinity_expanded"
                    if max(sample["rss_bytes"], sample["hwm_bytes"]) > memory_bytes:
                        reason = "memory_limit"
                except FileNotFoundError:
                    # Exit raced the /proc read. wait4 will reap on the next turn.
                    pass
                if elapsed > seconds_limit:
                    reason = reason or "wall_limit"
                if reason and not killed:
                    try:
                        os.kill(child.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    killed = True
                if len(samples) <= 1 or len(samples) % 5 == 0 or reason:
                    result.update(status=reason or "running", wall_seconds=elapsed)
                    atomic_json(telemetry_path, result)
                time.sleep(interval)
    except BaseException as exc:
        caught = exc; reason = "interrupted" if isinstance(exc, (KeyboardInterrupt, StopRequested)) else "controller_error"
        if child is not None and usage is None:
            try:
                os.kill(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            _, wait_status, usage = os.wait4(child.pid, 0)
    finally:
        elapsed = time.monotonic() - started
        if child is not None and wait_status is not None:
            child.returncode = os.waitstatus_to_exitcode(wait_status)
        result.update(wall_seconds=elapsed, finished_unix=time.time(),
                      exit_code=None if child is None else child.returncode)
        if usage is not None:
            total_cpu = usage.ru_utime + usage.ru_stime
            peak = int(usage.ru_maxrss) * 1024  # Linux wait4 reports KiB.
            result.update(user_cpu_seconds=usage.ru_utime, system_cpu_seconds=usage.ru_stime,
                          cpu_seconds=total_cpu, average_busy_cores=total_cpu / max(elapsed, 1e-12),
                          allocated_core_utilization_percent=100 * total_cpu / max(elapsed * physical_cores, 1e-12),
                          wait4_peak_rss_bytes=peak, wait4_minor_faults=usage.ru_minflt,
                          wait4_major_faults=usage.ru_majflt)
            # Final HWM check catches a short overshoot missed by sampling.
            if peak > memory_bytes:
                reason = reason or "memory_limit"
        result["status"] = reason or ("complete" if result["exit_code"] == 0 else "failed")
        if caught is not None:
            result["error"] = repr(caught)
        atomic_json(telemetry_path, result)
    if caught is not None:
        raise caught
    return result


def source_snapshot(code_root, project):
    """Hash the local transitive source set; immutable packages via Manifest."""
    code_root, project = Path(code_root).resolve(), Path(project).resolve()
    repo = code_root.parent
    required = [code_root / n for n in ("common.jl", "worker.jl", "ope_worker.jl",
                "observables_222.jl", "cached_rectangular.jl", "serial_controller.py")]
    required += [repo / "o5_v0.0.4" / n for n in
                 ("basis_pruned.jl", "threaded_action.jl", "couplings.toml", "coupling_audit.json")]
    required += [repo / "o5_v0.0.2" / n for n in
                 ("run_so3lver.jl", "basis_222.jl", "model_222.jl", "prepared_action.jl")]
    required += [project / "Project.toml", project / "Manifest.toml"]
    for path in required:
        if not path.is_file():
            raise AcceptanceError(f"required source missing: {path}")
    paths = set(required)
    for path in (project / "vendor").rglob("*"):
        if path.is_file() and (path.suffix == ".jl" or path.name == "Project.toml"):
            paths.add(path)
    return {str(p.resolve()): sha_file(p) for p in sorted(paths)}


def load_plan(plan_path, code_root, threads):
    plan = json.loads(Path(plan_path).read_text(encoding="utf-8"))
    if plan.get("n") not in (4, 10):
        raise AcceptanceError("only the explicit N4 smoke and N10 plans are supported")
    expected = [(L, family) for L in range(4) for family in ("neutral", "vector", "tensor")]
    jobs = plan.get("jobs", [])
    if [(j.get("L"), j.get("family")) for j in jobs] != expected:
        raise AcceptanceError("plan must contain all12 blocks in serial L/family order")
    qnums = {"neutral": (0, 0), "vector": (1, 1), "tensor": (2, 0)}
    for job in jobs:
        n, L, family = plan["n"], job["L"], job["family"]
        if job["id"] != f"n{n}_L{L}_{family}":
            raise AcceptanceError("unexpected block ID")
        cfg_path = below(Path(code_root) / job["config"], code_root)
        cfg = tomllib.loads(cfg_path.read_text(encoding="utf-8"))
        q1, p = qnums[family]
        if (cfg["n"], cfg["L"], cfg["q1"], cfg["q2"], cfg["p"]) != (n, L, q1, 0, p):
            raise AcceptanceError("config quantum numbers disagree with plan")
        if cfg["expected_dimension"] != job["dimension"] or cfg["workers"] != threads or cfg["native_threads"] != threads:
            raise AcceptanceError("dimension/thread contract mismatch")
        for key in ("requested_states", "blocksize", "ncv", "maxiter", "expected_dimension"):
            if not isinstance(cfg[key], int) or isinstance(cfg[key], bool) or cfg[key] < 1:
                raise AcceptanceError(f"invalid config {key}")
        if not isinstance(cfg["guard_states"], int) or cfg["guard_states"] < 0:
            raise AcceptanceError("invalid guard count")
        job["config_path"] = str(cfg_path); job["config_data"] = cfg
        job["config_sha256"] = sha_file(cfg_path)
    return plan


def read_receipt(path):
    path = Path(path)
    if not path.is_file():
        raise AcceptanceError(f"worker receipt missing: {path}")
    side = Path(str(path) + ".sha256")
    if not side.is_file() or side.read_text().strip() != sha_file(path):
        raise AcceptanceError(f"receipt checksum missing/mismatched: {path}")
    return tomllib.loads(path.read_text(encoding="utf-8"))


def validate_receipt(path, *, phase, cfg, point, code_root, threads, artifact_root=None):
    r = read_receipt(path)
    if r.get("status") == "needs_more_states":
        raise AcceptanceError("needs_more_states: increase the measured guard plan manually; no automatic recomputation")
    if r.get("status") != "complete" or r.get("phase") != phase:
        raise AcceptanceError("worker phase did not complete its physical checks")
    if r.get("config") != cfg or r.get("coupling") != point:
        raise AcceptanceError("worker config/coupling mismatch")
    if (r.get("julia_threads"), r.get("blas_threads")) != (threads, 1):
        raise AcceptanceError("worker thread contract mismatch")
    if r.get("julia_version") != "1.11.7" or r.get("fuzzified_version") != "2.0.1":
        raise AcceptanceError("unvalidated Julia/FuzzifiED runtime version")
    sources = r.get("source_sha256", {})
    if not sources:
        raise AcceptanceError("worker omitted source provenance")
    for name, digest in sources.items():
        p = below(Path(code_root) / name, Path(code_root).parent)
        if sha_file(p) != digest:
            raise AcceptanceError(f"worker source provenance mismatch: {name}")
    checks = {"receipt_path": str(Path(path).resolve()), "receipt_sha256": sha_file(path)}
    if phase in ("solve", "label"):
        artifact = below(r["artifact"], artifact_root)
        if not artifact.is_file() or sha_file(artifact) != r.get("artifact_sha256"):
            raise AcceptanceError("state artifact hash mismatch")
        es = finite_array(r.get("energies"), "energies")
        if any(a > b + 1e-12 for a, b in zip(es, es[1:])):
            raise AcceptanceError("energies are not ordered")
        minimum = min(cfg["requested_states"], cfg["expected_dimension"])
        if len(es) < minimum:
            raise AcceptanceError("not enough accepted states")
        if not finite_number(r.get("orthogonality_error")) or r["orthogonality_error"] >= 1e-8:
            raise AcceptanceError("orthogonality gate failed")
        key = "H_residuals" if phase == "solve" else "H_residuals_after_rotation"
        residuals = finite_array(r.get(key), key)
        if len(residuals) != len(es) or min(residuals) < 0 or max(residuals) >= 1e-8:
            raise AcceptanceError("H residual gate failed")
        if phase == "solve" and r.get("dimension") != cfg["expected_dimension"]:
            raise AcceptanceError("basis dimension gate failed")
        if phase == "label":
            cr = finite_array(r.get("C2_residuals"), "C2 residuals")
            c2 = finite_array(r.get("C2"), "C2 eigenvalues")
            if len(cr) != len(es) or len(c2) != len(es) or min(cr) < 0 or max(cr) >= 1e-6:
                raise AcceptanceError("C2 residual gate failed")
            if max(abs(x - round(x)) for x in c2) >= 1e-5 or min(c2) < -1e-5:
                raise AcceptanceError("invalid C2 labels")
            if r.get("closed_window_states") != len(es) or r["closed_window_states"] < minimum:
                raise AcceptanceError("labelled tail not closed")
        checks.update(artifact_path=str(artifact), artifact_sha256=r["artifact_sha256"], states=len(es))
    else:
        reals = finite_array(r.get("amplitudes_real"), "OPE real amplitudes")
        imag = finite_array(r.get("amplitudes_imag"), "OPE imaginary amplitudes")
        if len(reals) != len(imag):
            raise AcceptanceError("complex amplitude lengths differ")
        norm = max(abs(complex(a, b)) for a, b in zip(reals, imag))
        error = r.get("adjoint_amplitude_error")
        if not finite_number(error) or error < 0 or error >= 1e-9 * max(1, norm):
            raise AcceptanceError("rectangular adjoint gate failed")
    return r, checks


def combine_raw_ope(neutral, tensor):
    """Combine only transitions sharing the exact same labelled phi frame."""
    if neutral.get("status") != "complete" or tensor.get("status") != "complete":
        raise AcceptanceError("OPE transitions not accepted")
    if neutral["coupling"] != tensor["coupling"] or neutral["target_frame_sha256"] != tensor["source_frame_sha256"]:
        raise AcceptanceError("OPE normalization uses different coupling or phi frame")
    if neutral["target_index"] != tensor["source_indices"][0]:
        raise AcceptanceError("OPE normalization uses different phi state")
    a = [complex(x, y) for x, y in zip(neutral["amplitudes_real"], neutral["amplitudes_imag"])]
    b = [complex(x, y) for x, y in zip(tensor["amplitudes_real"], tensor["amplitudes_imag"])]
    if len(a) < 2 or len(b) != 1 or not all(math.isfinite(z.real) and math.isfinite(z.imag) for z in a + b):
        raise AcceptanceError("incomplete or nonfinite OPE amplitudes")
    if abs(a[0]) <= 1e-12:
        raise AcceptanceError("vanishing vacuum-vector denominator")
    ls = abs(a[1] / a[0]); lt = abs(b[0] / a[0]) / math.sqrt(2)
    if not finite_number(neutral.get("lambda_phi_phi_S_raw")) or abs(ls - neutral["lambda_phi_phi_S_raw"]) > 1e-12:
        raise AcceptanceError("scalar OPE receipt does not match amplitudes")
    result = {"lambda_phi_phi_S_raw": ls, "lambda_phi_phi_T2_bootstrap_raw": lt,
              "lambda_phi_phi_T2_component_raw": abs(b[0] / a[0]),
              "tensor_bootstrap_factor": 1 / math.sqrt(2), "normalization_magnitude": abs(a[0]),
              "KK_performed": False, "sign_scope": "magnitudes_only"}
    for index, key in ((2, "Sprime_raw_candidate"), (3, "Sprime_raw_partner")):
        if len(a) > index:
            result[key] = {"magnitude": abs(a[index] / a[0]),
                           "energy": neutral["source_energies"][index],
                           "C2": neutral["source_C2"][index], "primary_certified": False}
    if not all(math.isfinite(result[k]) for k in ("lambda_phi_phi_S_raw", "lambda_phi_phi_T2_bootstrap_raw")):
        raise AcceptanceError("nonfinite final OPE")
    return result


class Controller:
    def __init__(self, args):
        self.args = args; self.code = Path(args.code_root).resolve(); self.output = Path(args.output).resolve()
        self.project = Path(args.project).resolve(); self.plan_path = Path(args.plan).resolve()
        self.plan = load_plan(self.plan_path, self.code, args.threads)
        self.point = tomllib.loads((self.code.parent / "o5_v0.0.4/couplings.toml").read_text(encoding="utf-8"))
        if self.point.get("U1") != .197 or self.point.get("h1") != -.0985:
            raise AcceptanceError("couplings differ from the authorized fixed point")
        if self.point.get("audit_sha256") != sha_file(self.code.parent / "o5_v0.0.4/coupling_audit.json"):
            raise AcceptanceError("coupling history audit hash changed")
        self.sources = source_snapshot(self.code, self.project)
        self.identity = {"schema": 1, "plan_sha256": sha_file(self.plan_path), "sources": self.sources,
                         "configs": {j["id"]: j["config_sha256"] for j in self.plan["jobs"]},
                         "threads": args.threads, "coupling": self.point,
                         "julia": str(Path(args.julia).resolve()), "project": str(self.project),
                         "code_root": str(self.code)}
        self.fingerprint = json_hash(self.identity)
        self.run_id = uuid.uuid4().hex
        self.output.mkdir(parents=True, exist_ok=True)
        self.state = {"schema": 1, "run_id": self.run_id, "status": "running", "Norb": self.plan["n"],
                      "fingerprint": self.fingerprint, "phases": [], "started_unix": time.time()}
        self.state_path = self.output / "controller.json"
        # This current-attempt receipt prevents stale success after interruption.
        atomic_json(self.state_path, self.state)
        manifest = self.output / "input_manifest.json"
        if manifest.exists():
            old = json.loads(manifest.read_text())
            if not args.resume or old.get("fingerprint") != self.fingerprint:
                self.state.update(status="failed", error="existing output requires --resume with identical input/source hashes")
                atomic_json(self.state_path, self.state)
                raise AcceptanceError(self.state["error"])
        else:
            atomic_json(manifest, {"fingerprint": self.fingerprint, "identity": self.identity})
        self.affinity = None

    def checkpoint(self):
        self.state["updated_unix"] = time.time(); atomic_json(self.state_path, self.state)

    def check_sources(self):
        if source_snapshot(self.code, self.project) != self.sources:
            raise AcceptanceError("source changed during serial workflow")
        if sha_file(self.plan_path) != self.identity["plan_sha256"]:
            raise AcceptanceError("plan changed during workflow")
        for job in self.plan["jobs"]:
            if sha_file(job["config_path"]) != job["config_sha256"]:
                raise AcceptanceError("config changed during workflow")

    def command(self, script, *arguments):
        return [self.args.julia, "--startup-file=no", "--compiled-modules=no", f"--threads={self.args.threads}",
                f"--project={self.project}", str(self.code / script), *map(str, arguments)]

    def phase(self, *, name, directory, command, report_name, phase, cfg, dependencies):
        self.check_sources(); directory = Path(directory); directory.mkdir(parents=True, exist_ok=True)
        receipt_path = directory / report_name
        controller_path = directory / (Path(report_name).stem + ".controller.json")
        if controller_path.exists():
            old = json.loads(controller_path.read_text())
            if not self.args.resume or old.get("status") != "complete" or not old.get("accepted"):
                raise AcceptanceError(f"unaccepted existing phase {name}; no automatic retry (inspect/repair in a new output root)")
            if old.get("fingerprint") != self.fingerprint or old.get("dependencies") != dependencies:
                raise AcceptanceError(f"resume identity/dependency mismatch: {name}")
            r, proof = validate_receipt(receipt_path, phase=phase, cfg=cfg, point=self.point,
                                        code_root=self.code, threads=self.args.threads, artifact_root=directory)
            if proof != old.get("validation"):
                raise AcceptanceError(f"resume receipt/artifact changed: {name}")
            self.state["phases"].append({"name": name, "status": "reused", "controller_receipt": str(controller_path)})
            self.checkpoint(); return r, proof
        if receipt_path.exists() or (phase in ("solve", "label") and
                                     (directory / ("unlabelled.jls" if phase == "solve" else "labelled.jls")).exists()):
            raise AcceptanceError(f"unmanaged prior output at {name}; refusing overwrite/recomputation")
        record = {"status": "running", "accepted": False, "run_id": self.run_id,
                  "fingerprint": self.fingerprint, "dependencies": dependencies, "name": name}
        atomic_json(controller_path, record)
        self.state["active_phase"] = name; self.checkpoint()
        env = os.environ.copy()
        env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS=str(self.args.threads),
                   JULIA_NUM_THREADS=str(self.args.threads), JULIA_PKG_PRECOMPILE_AUTO="0")
        try:
            telemetry = run_child(command, log_path=directory / (Path(report_name).stem + ".log"),
                telemetry_path=directory / (Path(report_name).stem + ".resources.json"),
                seconds_limit=self.args.seconds_per_phase, memory_bytes=int(self.args.memory_gib * 1024**3),
                physical_cores=self.args.threads, env=env,
                affinity=self.affinity["selected_logical_cpus"])
            record["resources"] = telemetry
            if telemetry["status"] != "complete":
                raise AcceptanceError(f"child failed/resource-limited in {name}: {telemetry['status']}")
            self.check_sources()
            r, proof = validate_receipt(receipt_path, phase=phase, cfg=cfg, point=self.point,
                                        code_root=self.code, threads=self.args.threads, artifact_root=directory)
            record.update(status="complete", accepted=True, validation=proof)
            atomic_json(controller_path, record)
        except BaseException as exc:
            record.update(status="interrupted" if isinstance(exc, (KeyboardInterrupt, StopRequested)) else "failed",
                          error=str(exc), accepted=False)
            atomic_json(controller_path, record); raise
        self.state["phases"].append({"name": name, "status": "complete", "controller_receipt": str(controller_path)})
        self.checkpoint(); return r, proof

    def run(self):
        blocks = {}; ope = {}; block_proofs = {}
        try:
            self.affinity = establish_affinity(self.args.threads, self.plan["n"], self.args.require_epyc9755)
            self.state["affinity"] = self.affinity; self.checkpoint()
            for position, job in enumerate(self.plan["jobs"]):
                directory = self.output / "blocks" / job["id"]
                cfg = job["config_data"]
                dependencies = {"config_sha256": job["config_sha256"]}
                _, solve_proof = self.phase(name=job["id"] + ":solve", directory=directory,
                    command=self.command("worker.jl", "solve", job["config_path"], directory),
                    report_name="solve.toml", phase="solve", cfg=cfg, dependencies=dependencies)
                labelled, proof = self.phase(name=job["id"] + ":label", directory=directory,
                    command=self.command("worker.jl", "label", job["config_path"], directory),
                    report_name="label.toml", phase="label", cfg=cfg,
                    dependencies={**dependencies, "solve": solve_proof})
                blocks[job["id"]] = labelled; block_proofs[job["id"]] = proof
                if position == 2:  # All and only the three L0 families completed.
                    for kind, source_family, target_family in (("neutral_phi", "neutral", "vector"),
                                                              ("phi_tensor", "vector", "tensor")):
                        sj = next(x for x in self.plan["jobs"] if x["L"] == 0 and x["family"] == source_family)
                        tj = next(x for x in self.plan["jobs"] if x["L"] == 0 and x["family"] == target_family)
                        sd = self.output / "blocks" / sj["id"]; td = self.output / "blocks" / tj["id"]
                        result, _ = self.phase(name="ope:" + kind, directory=self.output / "ope",
                            command=self.command("ope_worker.jl", kind, sd, td, self.output / "ope"),
                            report_name=kind + ".toml", phase="ope_" + kind, cfg=sj["config_data"],
                            dependencies={"source": block_proofs[sj["id"]], "target": block_proofs[tj["id"]]})
                        if result.get("source_frame_sha256") != block_proofs[sj["id"]]["artifact_sha256"] or result.get("target_frame_sha256") != block_proofs[tj["id"]]["artifact_sha256"]:
                            raise AcceptanceError("OPE receipt refers to another state frame")
                        ope[kind] = result
            if len(blocks) != 12 or set(ope) != {"neutral_phi", "phi_tensor"}:
                raise AcceptanceError("serial workflow is incomplete")
            final_ope = combine_raw_ope(ope["neutral_phi"], ope["phi_tensor"])
            self.check_sources()
            summary = {"status": "complete", "run_id": self.run_id, "fingerprint": self.fingerprint,
                       "Norb": self.plan["n"], "accepted_blocks": len(blocks), "accepted_transitions": 2,
                       "scope": "12 fixed-L/Cartan/parity low-energy blocks; raw OPE only; not full Hilbert spectrum",
                       "coupling": self.point, "raw_ope": final_ope, "blocks": block_proofs,
                       "resource_policy": "strictly serial fresh Julia processes; no simultaneous H and C2 workers",
                       "KK_performed": False}
            atomic_json(self.output / "summary.json", summary)
            self.state.update(status="complete", active_phase=None, summary_sha256=sha_file(self.output / "summary.json"))
            return summary
        except BaseException as exc:
            self.state.update(status="interrupted" if isinstance(exc, (KeyboardInterrupt, StopRequested)) else "failed", error=str(exc))
            raise
        finally:
            self.state["finished_unix"] = time.time(); self.checkpoint()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("julia", "project", "code-root", "output", "plan"):
        parser.add_argument("--" + flag, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--memory-gib", type=float, required=True)
    parser.add_argument("--seconds-per-phase", type=float, default=21600)
    parser.add_argument("--require-epyc9755", action="store_true")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    if args.threads <= 0 or not math.isfinite(args.memory_gib) or args.memory_gib <= 0 or not math.isfinite(args.seconds_per_phase) or args.seconds_per_phase <= 0:
        parser.error("positive finite resource limits required")
    def stopped(signum, frame):
        raise StopRequested(f"controller received signal {signum}")
    signal.signal(signal.SIGTERM, stopped)
    controller = None
    try:
        controller = Controller(args)
        summary = controller.run()
        print(json.dumps({k: summary[k] for k in ("status", "accepted_blocks", "accepted_transitions", "raw_ope")}))
        return 0
    except (Exception, KeyboardInterrupt) as exc:
        if controller is None:
            # Input validation can fail before run() installs its finalizer.
            # Never leave a previous invocation's complete status authoritative.
            atomic_json(Path(args.output) / "controller.json", {
                "status": "interrupted" if isinstance(exc, (KeyboardInterrupt, StopRequested)) else "failed",
                "run_id": uuid.uuid4().hex, "phase": "input_validation",
                "error": str(exc), "finished_unix": time.time()})
        print(f"SERIAL_CONTROLLER_FAILED: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
