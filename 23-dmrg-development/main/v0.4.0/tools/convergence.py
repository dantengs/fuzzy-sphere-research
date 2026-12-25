"""Public a11 fixed-cap convergence diagnostic. Original generations stay read-only."""
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
from types import SimpleNamespace

from cost_replay import report
from env_batch.benchmark import Batch
from perf_pair import spec_for
from spin_dmrg import expand, run, sweep
from verify_join import install


def diagnostic(n, generation, stage):
    archive, _, spec, old = spec_for(n, "batch")
    cfg = spec["config"]
    last = old["sweeps"]
    if generation not in (last-4, last-2, last+2) or len(set(old["caps"])) != 1:
        raise ValueError("expected two prior round trips or one extension")
    folder = Path(__file__).resolve().parent/("trend-"+os.environ["SLURM_JOB_ID"])
    args = SimpleNamespace(folder=folder, mode="resume", generation=generation,
                           cap=old["caps"][-1], count=2, **cfg)
    if stage == "prepare":
        report("trend", generation=generation, source_job=old["jobs"][-1],
               script=sha256(Path(__file__).read_bytes()).hexdigest(), **spec)
        folder.mkdir(mode=0o700)
        (folder/"checkpoints").mkdir()
        shutil.copyfile(archive.parent/"config.json", folder/"config.json")
        name = f"generation_{min(last,generation):08d}"
        shutil.copytree(archive/name, folder/"checkpoints"/name)
        if generation > last:
            if run.identity(args) != cfg:
                raise ValueError("continuation identity mismatch")
            batch = Batch()
            expand.grow = sweep.grow = batch.grow
            run.scan(args)
    elif stage == "verify":
        stats = Counter()
        if n>=8:
            install("native", stats)
        run.validate(args)
        result = json.loads((folder/f"verified-{os.environ['SLURM_JOB_ID']}.json").read_bytes())
        if (result["sweeps"]!=generation or result["caps"]!=[args.cap]*generation
                or result["verification"]["streamed"] != (n>=8)
                or (n>=8 and min(stats["L_products"],stats["R_products"])<=0)):
            raise ArithmeticError("incomplete diagnostic")
        report("assembly", **stats)
        compare = runpy.run_path("tests/baseline.py")["compare"]
        metrics = compare(result, "/work/example/dqcp_dmrg/v0.4.0/verify-dev-01")
        # History on continuation spans a11 and this process, with a restore in between.
        # Timings are diagnostics, not a new uninterrupted speed comparison.
        metrics.pop("cold_scan_ratio_if_comparable")
        report("baseline", **metrics)
    else:
        raise ValueError(stage)


if __name__ == "__main__":
    if len(sys.argv)==3:
        for stage in ("prepare","verify"):
            subprocess.run([sys.executable,"-Bu",__file__,*sys.argv[1:],stage],check=True)
    else:
        diagnostic(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
