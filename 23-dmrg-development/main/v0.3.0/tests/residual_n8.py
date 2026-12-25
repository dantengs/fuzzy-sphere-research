"""Read only the two released NUMA controls. Never update a parent checkpoint."""
import json
import os
import re
import resource
import shutil
import sys
import tempfile
import time
from importlib.metadata import version
from pathlib import Path

import numpy as np

from fsdmrg import ab, checkpoint, paired, verify_reduced as qr
from fsdmrg.run import atomic_json
from perf_run import physical_cores
from residual_spaces import CUTS, analyze

# result.json, generation 2 and generation 3 manifest digests, respectively.
PARENTS = {
    "43856": ("704ca8465920f85002789696c182fa143029e32c7b0daa4c176eae4d343cc314",
              "bb52b940fe48609031317efee82d394cc916f5f0ee5d8a565dc463dec897f152",
              "0d4b569ebb12f4e8c1daddc109fe44e450c79f6b8ec008358d562cdde984afe7"),
    "43862": ("142623aefdcd262ebb37d02e4cb044eece2a86d970e5ba1f88e1cb61c9a2a53d",
              "45949daa86aa425cb93ced4911ed82199e77d5b4729fbfea99dcabd8c6908bf3",
              "e239ca6bd22f4137e4493ec7c28f365b99c435027b736e377933833b4493126c"),
}


def read_copy(job, gen, tmp):
    parent = Path("../numa03") / f"open-{job}-core32"
    source = parent / "checkpoints" / f"generation_{gen:08d}"
    sha = PARENTS[job]
    if (checkpoint._digest(parent/"result.json") != sha[0]
            or checkpoint._digest(source/"manifest.json") != sha[gen-1]
            or any(f.is_symlink() for f in source.iterdir())):
        raise ValueError("wrong open checkpoint")
    src = json.loads((parent/"result.json").read_text())
    cfg = src["config"]
    if (src["freeze_id"] != "open-performance" or src["target"] != "pair" or cfg["N"] != 8
            or src["resumed"] or version("block2") != "0.5.4"):
        raise ValueError("expected open N8 pair")
    identity = {k: src[k] for k in ("version","freeze_id","target","config","sector","seed")}
    cp = tmp/"input"
    shutil.copytree(source, cp/source.name)
    scratch = tmp/"scratch"
    scratch.mkdir()
    d = ab.make_driver(8, *src["sector"], scratch=str(scratch), n_threads=cfg["threads"],
                       stack_mem=cfg["stack_gib"] << 30, n_mkl_threads=cfg["n_mkl_threads"])
    ket, progress = checkpoint.restore(d, cp, identity, 2)
    if progress["records"] != src["records"][:gen] or ket.center != 0 or ket.dot != 2:
        raise ValueError("incorrect generation or gauge")
    return src, d, ket, parent


def saved_right(ket):
    # Final sweep moves right to left. Convert right charge to prefix irrep.
    ket.info.load_mutable()
    ranks = {}
    for c in CUTS:
        side = ket.info.right_dims[c]
        ranks[c] = {}
        for j in range(side.n):
            n, a, b, z = qr._label(side.quanta[j])
            ranks[c][16-n, a, b, -z] = int(side.n_states[j])
        if sum(ranks[c].values()) != side.n_states_total or not ranks[c]:
            raise ValueError("right sector dimensions missing")
    return ranks


def split(d, ket):
    kets = [d.split_mps(ket, i, tag=f"R{i}") for i in (0, 1)]
    for k in kets:
        d.adjust_mps(k, dot=1)
    return kets


def projections(d, ket, src, keys, out):
    ranks = saved_right(ket)
    rec, cfg = src["records"][-1], src["config"]
    states = [qr._state(d, k, f"QR{i}", (16, 0, 0, 0)) for i, k in enumerate(split(d, ket))]
    builders = paired.op_builders(8, cfg["g"])
    builders["aux"] = lambda: (builders["H"]() + builders["L2"]().scaled(8.)
                              + builders["C2"]().scaled(8.))
    reports = {}
    for key in keys:
        then = time.monotonic()
        mpo = qr._raw_mpo(d, key, builders[key])
        r = analyze(states, mpo, np.asarray(rec["coeff"]), ranks)
        r["seconds"] = time.monotonic()-then
        for i, ref in enumerate(rec["checks"]):
            mean = (ref["energy"] + 8*(ref["L2"]+ref["C2"]) if key == "aux"
                    else ref["energy" if key == "H" else key])
            if abs(r["mean"][i]-mean) > 1e-10:
                raise ValueError("expectation differs from original Fock validation")
            if key != "aux":
                a, b = ref[key+"_residual"], r["residual"][i]
                if abs(a-b) > 1e-10 or (a > 1e-6) != (b > 1e-6):
                    raise ValueError("residual differs from original Fock validation")
        print(key, r["residual"], r["seconds"], flush=True)
        atomic_json(str(out/(key+".json")), r)
        reports[key] = r
        del mpo
    return reports


def trajectory(d, ket, src, parent, out):
    from residual_replay import run
    local = run(d, ket, src, out)
    original = re.findall(r"Site\s*=\s*(\d+)-.*?Ndav\s*=\s*(\d+).*?Error\s*=\s*(\S+)",
                          (parent/"full.log").read_text())
    rows = [v for v in original[-30:] if 6 <= int(v[0]) <= 8]
    if len(rows) != 6:
        raise ValueError("missing original reference counts")
    for item, (site, ndav, dw) in zip(local["bonds"], rows):
        if item["bond"] != int(site):
            raise ValueError("mismatched replay bond")
        item.update(original_ndav=int(ndav), original_discarded=float(dw))
    atomic_json(str(out/"local.json"), local)
    # Recompute the physical Ritz rotation. The reconstructed path may differ
    # from its parent even for identical controls; never transfer a pass flag.
    builders = paired.op_builders(8, src["config"]["g"])
    ops = {k: ab.build_mpo(d, builders[k](), name=k) for k in ("H", "C2", "L2")}
    ops["G"] = d.get_identity_mpo()
    rec = paired.measure(d, ket, ops, 8, src["config"]["g"], False, src["config"]["penalties"], False)
    # use fresh tags for the validation copies
    kets = [d.split_mps(ket, i, tag=f"V{i}") for i in (0, 1)]
    for k in kets:
        d.adjust_mps(k, dot=1)
    checks = qr.verify(d, kets, rec["coeff"], 8, src["config"]["g"], False, skip_wide=True)
    if not local["local_ok"]:
        raise ValueError("native/replay local checks failed")
    return dict(local=local, final=checks, energies=rec["energies"],
                parent_checks=src["records"][-1]["checks"])


def main(job, mode):
    start = time.monotonic()
    if job not in PARENTS or mode not in ("H", "labels", "aux", "replay", "sector2", "sector3"):
        raise ValueError("only released N8 diagnostics")
    gen = 2 if mode in ("replay", "sector2") else 3
    slurm = os.environ["SLURM_JOB_ID"]
    out = Path(f"res-{slurm}-{job}-{mode}")
    out.mkdir()
    report = dict(source=job, sha256=PARENTS[job], generation=gen, mode=mode, job=slurm,
                  host=os.environ["SLURMD_NODENAME"], cores=physical_cores(32),
                  inputs=checkpoint._digest(Path("inputs.sha256")))
    with tempfile.TemporaryDirectory(prefix="res-"+slurm+"-", dir="/tmp") as work:
        src, d, ket, parent = read_copy(job, gen, Path(work))
        print("verified", job, gen, mode, flush=True)
        if mode == "replay":
            report.update(trajectory(d, ket, src, parent, out))
        elif mode.startswith("sector"):
            from residual_sector import check
            ranks = saved_right(ket)
            report["sector"] = check(d, split(d, ket), src["records"][gen-1],
                                     src["config"]["g"], ranks)
        else:
            report.update(projections(d, ket, src, ("L2", "C2") if mode=="labels" else (mode,), out))
    report.update(peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  seconds=time.monotonic()-start)
    atomic_json(str(out/"report.json"), report)
    print("complete", out, report["peak_kib"], report["seconds"], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
