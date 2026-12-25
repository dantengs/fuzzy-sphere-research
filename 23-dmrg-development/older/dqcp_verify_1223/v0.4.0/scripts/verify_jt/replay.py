"""Time one read-only replay on a fresh process. No spectra enter the check."""
from collections import Counter
from functools import partial
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

import numpy as np

from fsdmrg import ab, checkpoint, verify_reduced as qr
from fsdmrg.run import op_builders
from fsdmrg.targets import TARGETS_AB
from spin_dmrg import jt_verify, stream_verify
from verify_join import native_advance, native_form


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def select(mode, stats, n):
    if mode == "baseline":
        return qr._columns
    if mode == "stream":
        return partial(jt_verify.columns, append=stream_verify._append)
    if mode == "packed":
        return jt_verify.columns
    offsets = {"cutL": -1, "cut0": 0, "cutR": 1}
    if mode in ("native", "half", "fixed") or mode in offsets:
        native = native_form(stream_verify._form, stats, True, None)
        assemble = None if mode == "native" else native_advance(stats)

        def timed(side, rows, h, group, width, reverse):
            start = perf_counter()
            result = native(side, rows, h, group, width, reverse)
            stats["form_R_s" if reverse else "form_L_s"] += perf_counter()-start
            return result

        if mode in offsets:
            stats["cut"] = n+offsets[mode]
            return partial(jt_verify.columns, append=partial(jt_verify.packed_append, form=timed),
                           assemble=assemble, cut=stats["cut"], timings=stats)
        return partial(jt_verify.columns, append=partial(jt_verify.packed_append, form=native),
                       assemble=assemble)
    raise ValueError("unknown method")


def replay(n, role, mode, output):
    start = perf_counter()
    cpu = process_time()
    require(n in (6, 8, 10) and role in ("current", "stress"), "released J/T runs only")
    root = (Path("public") if n == 10 else Path(".")) / f"N{n}-{role}"
    data, reference = [read(root/f"{key}.json") for key in ("result", "checked")]
    ident, records = data["identity"], data["records"]
    cfg, spec = ident["config"], TARGETS_AB[role]
    sector = [spec[k] for k in ("twos_a", "twos_b", "two_lz")]
    target = (2*n, *sector)
    if n == 10:
        # Only the already published g=0.9437 fifth-generation fingerprints
        # in results_cluster/n10_jt/N10.sha256. No production directory here.
        num, fingerprint = {
            "current": ("44194", "f7428b239b9f026b5e24e393642a556c96ab79075544af12eeb3eed84df1ee2a"),
            "stress": ("44195", "a82a27af5b015e50cefdedcc1ed1b0a07d97eb8d92f97dff0145eacc5968c812")
        }[role]
        source = "215ffcc6e2b4b71ec26cb7fa67efd61c4aafeee4f7a5a01685a46727b255e7bf"
        cp = root/"checkpoints"/"generation_00000005"
        require(cfg["g"] == .9437 and ident["run"] == "open_jt"
                and reference["job"] == num and len(records) == 5
                and list((root/"checkpoints").iterdir()) == [cp]
                and digest(cp/"manifest.json") == fingerprint,
                "unrecognized N10 checkpoint")
    else:
        source = digest(Path("inputs.sha256" if n == 6 else "fixture.sha256"))
    require(ident == reference["identity"] == read(root/"input.json")
            and ident["target"] == role and ident["sector"] == sector
            and ident["source"] == source
            and cfg["N"] == n and cfg["threads"] == int(os.environ["SLURM_CPUS_PER_TASK"])
            and len(records) == len(cfg["dims"])+1 and records[-1]["final"], "identity mismatch")
    src = root/"checkpoints"/f"generation_{len(records):08d}"/"manifest.json"
    stats, result = Counter(), {}
    columns = select(mode, stats, n)
    with TemporaryDirectory(prefix="verify-jt-") as tmp:
        d = ab.make_driver(n, *sector, scratch=tmp, n_threads=cfg["threads"],
                           stack_mem=cfg["stack_gib"] << 30, n_mkl_threads=1)
        ket, progress = checkpoint.restore(d, root/"checkpoints", ident, 1)
        require(progress["records"] == records, "not final checkpoint")
        coeff = records[-1]["coeff"][0][0]
        states = [qr._state(d, ket, "QR0", target)]
        builders = op_builders(n, cfg["g"])
        if mode == "fixed":
            from spin_dmrg import jt_sectors
            builders.update(jt_sectors.builders(n, target))
        ready = perf_counter()
        for key in ("H", "L2", "C2"):
            t0, c0 = perf_counter(), process_time()
            op = qr._raw_mpo(d, key, builders[key])
            t1 = perf_counter()
            x, y = columns(states, target, op, skip_wide=True)
            norm = float(np.linalg.norm(x) * abs(coeff))
            require(abs(norm-1.) < 1e-9, "wrong norm")
            x *= coeff / norm
            y *= coeff / norm
            value = float(np.sum(x*y))
            residual = float(np.linalg.norm(y - value*x))
            result[key] = dict(norm=norm, value=value, residual=residual,
                               total_s=perf_counter()-t0, columns_s=perf_counter()-t1,
                               cpu_s=process_time()-c0,
                               peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            del op, x, y
            print("MEASURED", n, role, mode, key, result[key], flush=True)
    elapsed, used = perf_counter()-start, process_time()-cpu
    measured = reference["measured"]
    diffs = []
    for key, row in result.items():
        diffs.extend([abs(row["value"] - measured[key]),
                      abs(row["value"] - records[-1]["energies" if key == "H" else key][0]),
                      abs(row["residual"] - measured[key+"_residual"])])
        require((row["residual"] <= 1.e-6) == (measured[key+"_residual"] <= 1.e-6),
                "residual threshold crossed")
        if n == 6:
            fock = read(root/"small.json")[key]
            diffs.extend([abs(row["value"] - fock["mean"]),
                          abs(row["residual"] - fock["residual"])])
    record = dict(job=os.environ["SLURM_JOB_ID"], n=n, role=role, mode=mode,
                  fingerprint=digest(src), input_hash=digest(Path(os.environ["BENCH_INPUTS"])),
                  timing_s=elapsed, cpu_s=used, threads=cfg["threads"],
                  affinity=sorted(os.sched_getaffinity(0)), setup_s=ready-start,
                  results=result, stats=stats,
                  peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  max_abs_error=max(diffs), outputs_agree=all(x < 1e-8 for x in diffs))
    print("RESULT", json.dumps(record, allow_nan=False), flush=True)
    with open(output, "x") as f:
        json.dump(record, f, allow_nan=False, indent=2)
    require(record["outputs_agree"], "reference mismatch")


if __name__ == "__main__":
    replay(int(sys.argv[1]), *sys.argv[2:])
