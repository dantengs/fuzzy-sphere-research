"""Vary only the projection worker count. Leave Slurm, BLAS and Davidson fixed."""
from hashlib import sha256
import os
from pathlib import Path
import sys
from time import perf_counter, process_time

import cost_replay as replay
from env_batch.benchmark import Batch
from spin_dmrg import expand, sweep


def profile(n, workers):
    if (n not in (6,10) or workers not in (1,2,4,8,16)
            or workers>int(os.environ["SLURM_CPUS_PER_TASK"])):
        raise ValueError("unsupported size or projection worker count")
    folder = Path(__file__).resolve().parent
    replay.report("scaling", workers=workers, hashes={
        path:sha256((folder/path).read_bytes()).hexdigest() for path in
        ("thread_profile.py","env_batch/benchmark.py","env_batch/project.so","cost_replay.py")})
    before = replay.profile_sweep

    def measured(run, reference, detail):
        batch = Batch()
        batch.threads = workers
        original = batch.flush
        cpu = wall = 0.

        def flush():
            nonlocal cpu, wall
            start = perf_counter()
            tick = process_time()
            original()
            cpu += process_time()-tick
            wall += perf_counter()-start

        batch.flush = flush
        sweep.grow = expand.grow = batch.grow
        before(run,reference,detail)
        parts = [replay.times[k] for k in ("physical_grow","rect_grow","aux_grow")]
        if not batch.tiles or not wall:
            raise ArithmeticError("missing projections")
        replay.report("scaling_result", workers=workers, batches=batch.batches,
                      tiles=batch.tiles, large=batch.large, flush_wall=wall,
                      flush_cpu=cpu, env_cpu=sum(t["cpu"] for t in parts),
                      env_wall=sum(t["wall"] for t in parts), peak_kib=sweep.peak())

    replay.profile_sweep = measured
    sys.argv = [str(folder/"cost_replay.py"),str(n),"sweep"]
    replay.main()


if __name__=="__main__":
    profile(*map(int,sys.argv[1:]))
