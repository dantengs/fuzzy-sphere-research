"""Offline, single-core Stage-1 multiplet probe. Pass greens_dir lib.so out.json.

Both paths consume the same list of stabilized per-pair Green dictionaries.
Benchmark includes packing, native call, averaging and production-shaped rows.
One-time operator setup and Green generation are outside both timed regions.
"""
import argparse
import ctypes
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_info, threadpool_limits
from dqcp_v2 import cluster_stage1_campaign as campaign, correlators, model, stabilization
from dqcp_v2.propagator import QuadratureStrang2


KEYS = ("density_t2", "density_t1", "G_t2_t1", "H_t1_t2")
WIDTHS = (("phi_perp", 1), ("dphi", 3), ("ddphi", 5), ("current_J", 3),
          ("dJ", 5), ("phi_para", 1), ("tensor_T", 1), ("dT", 3))
TOL = 1e-9


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


class SpinBatch:
    def __init__(self, n, library):
        if n not in (2, 3, 4, 8, 12):
            raise ValueError("Unsupported probe size")
        self.d = d = 2*n
        one, a0, tensors, j = correlators._cached_multiplet_matrices(n)
        if n == 2:  # Fock-space test has no ell=2 channels
            one = tuple((k, dict(one).get(k, (np.zeros_like(j),)*w)) for k,w in WIDTHS[:5])
        if (tuple((name, len(ms)) for name, ms in one + tensors) != WIDTHS[:5] + WIDTHS[6:]
                or not np.array_equal(a0, j)
                or not np.array_equal(j, np.diag(np.tile([1., -1.], n)))):
            raise ValueError("Unsupported production channel definitions")
        ops = np.stack([a for _, mats in one + tensors for a in mats])
        if (ops.shape != (21, d, d) or np.any(ops.imag) or not np.isfinite(ops).all()
                or np.any(np.count_nonzero(ops, axis=1) > 1)
                or np.any(ops*j.diagonal()[None, :, None] != ops*j.diagonal()[None, None, :])):
            raise ValueError("Expected real column-sparse operators commuting with J")
        # G=JX and H_down=J X^dagger: C=JA for every channel.
        ops *= j.diagonal()[None, :, None]
        self.row = np.ascontiguousarray(np.argmax(abs(ops), axis=1), dtype=np.intc)
        self.value = np.ascontiguousarray(ops.real.sum(axis=1), dtype=np.float64)
        self.fn = ctypes.CDLL(str(Path(library).resolve())).spin_probe
        self.fn.argtypes = [ctypes.c_int, ctypes.c_size_t] + [ctypes.c_void_p]*4
        self.fn.restype = ctypes.c_int

    def __call__(self, pairs):
        p, c = len(pairs), len(pairs[0][KEYS[0]])
        data = np.ascontiguousarray(np.stack(
            [np.stack([row[key] for key in KEYS], axis=1) for row in pairs]
        ), dtype=np.complex128)
        if data.shape != (p, c, 4, self.d, self.d) or not np.isfinite(data).all():
            raise ValueError("Invalid spin inputs")
        out = np.empty((p, c, 24), dtype=np.complex128)
        rc = self.fn(self.d, p*c, data.ctypes.data, self.row.ctypes.data,
                     self.value.ctypes.data, out.ctypes.data)
        if rc:
            raise FloatingPointError("spin_probe returned %d" % rc)
        groups = {key: {} for key in ("components", "two_point", "early_one_point", "late_one_point")}
        offset = 0
        for name, width in WIDTHS:
            if self.d == 4 and width == 5:
                offset += width
                continue
            comp = out[:, :, offset:offset+width].copy()
            groups["components"][name] = comp
            groups["two_point"][name] = comp.mean(axis=2)
            for i, which in enumerate(("early_one_point", "late_one_point")):
                groups[which][name] = (out[:, :, 22+i].copy() if name == "phi_para"
                                       else np.zeros((p, c), complex))
            offset += width
        return [dict({key: {name: v[i] for name, v in group.items()} for key, group in groups.items()},
                     normalization="equal M average; one spin-raising component",
                     status="CONDITIONAL_ON_GREEN_INPUT_AND_DUALITY") for i in range(p)]


def check(a, b):
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Invalid paired outputs")
    err = np.abs(a-b)
    scaled = err / np.maximum(1., np.maximum(np.abs(a), np.abs(b)))
    return dict(count=int(a.size), max_abs=float(err.max()), max_scaled=float(scaled.max()),
                passed=bool(np.all(scaled <= TOL)))


def measure(root, library, dest):
    meta = json.loads((root/"timing.json").read_text())
    n = meta["n"]
    ck = root/"checkpoint.npz"
    if digest(ck) != meta["checkpoint_sha256"]:
        raise ValueError("Final checkpoint hash differs from the benchmark")
    with np.load(ck) as z:
        fields = z["final_fields"]
        if z["chain_ids"].tolist() != meta["chain_ids"]:
            raise ValueError("Wrong chain IDs")
    spec = campaign.STAGE1_SPECS[f"N{n}_g1.0"]
    pairs = campaign.build_point_plans(spec)["main"]["pairs"]
    if len(pairs) != meta["pair_count"] or fields.shape[1] != meta["slices"]:
        raise ValueError("Stage-1 measurement plan mismatch")
    prop = QuadratureStrang2(n, 1., spec["dt"], backend="cpp")
    if digest(Path(os.environ["DQCP_V2_LAYER_LIB"])) != meta["library_sha256"]:
        raise ValueError("Propagation library mismatch")
    layers = np.stack([prop.layer(fields[:, i]) for i in range(fields.shape[1])])
    trial = np.stack([model.trial_frames(n)[0]] * len(fields))
    shared = stabilization.unequal_time_greens_qr_many(layers, trial, pairs, interval_qr="cached")
    batch = SpinBatch(n, library)
    paths = dict(python=lambda: [correlators.spin_channels_multiplet(
        n, *(row[key] for key in KEYS)) for row in shared["pairs"]],
        cpp=lambda: batch(shared["pairs"]))
    result = {key: fn() for key, fn in paths.items()}  # warm both paths
    seconds = {key: [] for key in paths}
    for r in range(6):
        for key in (paths if r % 2 == 0 else reversed(paths)):
            start = perf_counter()
            value = paths[key]()
            seconds[key].append(perf_counter()-start)
            result[key] = value
    if any(len(rows) != len(pairs) for rows in result.values()):
        raise ValueError("Missing endpoint rows")
    checks = {}
    for key in ("components", "two_point", "early_one_point", "late_one_point"):
        for name, width in WIDTHS:
            ref, test = [np.stack([row[key][name] for row in result[path]], axis=1) for path in paths]
            if key == "components" and ref.shape != (len(fields), len(pairs), width):
                raise ValueError("Wrong component layout")
            checks[key + "/" + name] = check(ref, test)
    trace = root/"trace.npz"
    if trace.exists():
        if digest(trace) != meta["trace_sha256"]:
            raise ValueError("Trace hash mismatch")
        with np.load(trace) as z:
            for name, _ in WIDTHS:
                value = np.stack([r["two_point"][name] for r in result["cpp"]], axis=1)
                checks["trace/" + name] = check(z["pair_" + name][-1], value)
    report = dict(n=n, chain_ids=meta["chain_ids"], replica=meta["replica"], pair_count=len(pairs),
                  dd_promoted_chains=list(shared["dd_promoted_chains"]),
                  components_per_pair=22, checkpoint_sha256=meta["checkpoint_sha256"],
                  spin_library_sha256=digest(library), job=os.environ.get("SLURM_JOB_ID"),
                  host=os.uname().nodename, cpus=sorted(os.sched_getaffinity(0)), blas=threadpool_info(),
                  seconds=seconds, ratio=median(seconds["python"])/median(seconds["cpp"]),
                  tolerance=TOL, checks=checks, passed=all(v["passed"] for v in checks.values()),
                  max_scaled=max(v["max_scaled"] for v in checks.values()),
                  max_abs=max(v["max_abs"] for v in checks.values()))
    dest.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("multiplet", n, report["ratio"], report["max_scaled"], report["passed"])
    if not report["passed"]:
        raise SystemExit("spin probe failed raw comparison")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("greens_dir", type=Path)
    cli.add_argument("library", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    with threadpool_limits(limits=1):
        measure(args.greens_dir, args.library, args.out)
