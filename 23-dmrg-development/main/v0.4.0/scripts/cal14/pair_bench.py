"""Time the original pair worker and boundary readout on one recovered checkpoint."""
from collections import Counter
import os
from pathlib import Path
import sys
from time import perf_counter, process_time

from policy import digest, need, read, save
from pin import siblings


def run(tag,role):
    folder = Path(tag)
    cfg = read(folder/"plan.json")
    cpu = {int(x) for x in os.environ["DQCP_PINNED"].split(",")}
    need(role=="pair" and cfg["round_limit"]==1 and cfg["readout"]=="boundary"
         and cfg["proof_sha"]==digest(cfg["proof"]) and cfg["pair_threads"]==len(cpu)
         and len({siblings(c) for c in cpu})==len(cpu), "wrong run")
    import boundary
    from env_batch.benchmark import Batch
    from spin_dmrg import sweep, expand
    import solve14
    need(Path(solve14.__file__).resolve()==Path("probe/solve14.py").resolve(),"incorrect worker")
    if "extension" in cfg:
        need(cfg["extension"]==digest("speed/extension/bundle.sha256") and cfg["cache_mib"]==96
             and Path(sweep.__file__).resolve().parent==Path("speed/extension/overlay").resolve(),
             "wrong overlay")
    else:
        need(Path(sweep.__file__).resolve().parent==Path("spin_dmrg").resolve(),"unexpected overlay")
    # The same inclusive stage timing convention as tools/env_profile/pair.py.
    stats = Counter()
    history = []
    binding = []
    def audit():
        tasks = {}
        for p in Path("/proc/self/task").iterdir():
            try:
                mask = os.sched_getaffinity(int(p.name))
            except ProcessLookupError:
                continue
            need(mask<=cpu, "thread outside pinned physical cores")
            tasks[str(p.name)] = sorted(mask)
        binding.append(tasks)

    def measure(owner,key,label):
        fn = getattr(owner,key)
        def timed(*args,**kw):
            wall,proc = perf_counter(),process_time()
            result = fn(*args,**kw)
            stats[label+"_s"] += perf_counter()-wall
            stats[label+"_cpu"] += process_time()-proc
            stats[label+"_calls"] += 1
            if label=="sweep":
                audit()
                history.append(dict(stats))
            return result
        setattr(owner,key,timed)

    for owner,key,label in [(sweep.Sweeps,"sweep","sweep"),(Batch,"grow","grow"),
                            (sweep,"solve","solve"),(sweep,"prepare","setup"),
                            (sweep,"directions","pre"),(sweep,"select","truncate"),
                            (expand,"select","preselect"),(expand,"image","image"),
                            (boundary,"measure","measure"),(boundary,"on_transfer","transfer")]:
        measure(owner,key,label)
    audit()
    solve14.solve(tag,role)
    need(len(history)==2 and stats["solve_calls"]==2*(cfg["N"]-1),"incomplete two-sweep profile")
    save(folder/role/"profile.json",dict(cpu=sorted(cpu),siblings=[siblings(i) for i in sorted(cpu)],
            threads=binding,stats=dict(stats),cumulative=history,job=os.environ["SLURM_JOB_ID"],
            source=digest("profile.sha256"),plan=digest(folder/"plan.json")))
    print("PROFILE",tag,dict(stats),flush=True)


if __name__=="__main__":
    run(*sys.argv[1:])
