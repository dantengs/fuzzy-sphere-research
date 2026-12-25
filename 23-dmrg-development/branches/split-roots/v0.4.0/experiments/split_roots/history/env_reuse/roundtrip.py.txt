"""Measure two sweeps of the released a11 pair, from a read-only copy.

All phases run in fresh processes. Reuse the original checkpoint checks,
native verifier and numerical gates in tools/perf_pair.py.
"""
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter, process_time

CASES = ("batch","views","both","linked","local")


def run(n,case,stage):
    import perf_pair
    from env_batch import benchmark
    from spin_dmrg import sweep,fastenv
    from views import Views
    work = Path.cwd()
    path = work/f"N{n}-{os.environ['SLURM_JOB_ID']}-{case}"
    os.chdir(work/"public")
    initial = perf_pair.spec_for
    counters = Counter()
    reports = {}
    output = perf_pair.report

    def report(key,**msg):
        output(key,**msg)
        if key=="detail":
            reports.setdefault(key,[]).append(msg)
        else:
            reports[key] = msg

    def spec_for(N,mode):
        archive,_,spec,old = initial(N,mode)
        expected = {6:(6,.957361),10:(4,.9437)}
        if (spec["initial_generation"],spec["config"]["g"])!=expected[N]:
            raise ValueError("unexpected a11 snapshot")
        spec.update(experiment=case,
                    code=sha256((work/"inputs.sha256").read_bytes()).hexdigest(),
                    archive=sha256((work/"public.sha256").read_bytes()).hexdigest())
        return archive,path,spec,old

    class Trial(sweep.Sweeps):
        def __init__(self,*a,**kw):
            super().__init__(*a,**kw,share_environment=case in ("both","linked","local"),
                             share_tables=case in ("linked","local"),local_only=case=="local")

        def sweep(self,cap):
            row = super().sweep(cap)
            stats = {}
            if self.shared is not None:
                for k in ("skipped","calls","fallbacks","shared_bytes","total_bytes",
                          "max_defect","seconds","local_labels","inherited_labels"):
                    stats[k] = getattr(self.shared,k)
            stats["linked"] = sum(getattr(fastenv._CACHE[h],"hits",0) for h in self.models)
            stats["coeff_bytes"] = sum(item[-1][0] for h in self.models
                                       for item in fastenv._CACHE[h].values())
            report("detail",direction=row["direction"],elapsed=row["elapsed"],
                   peak_kib=row["peak_kib"],growth=dict(counters),sharing=stats,
                   actions=sum(r["napply"] for r in row["records"]),
                   aux=[r["aux"] for r in row["records"]])
            return row

    class Profile(benchmark.Batch if case=="batch" else Views):
        def grow(self,*args,**kw):
            name = ("rect" if kw.get("inputs") is not None
                    else "aux" if args[1].penalty else "physical")
            t,c = perf_counter(),process_time()
            block = super().grow(*args,**kw)
            counters[name+"_s"] += perf_counter()-t
            counters[name+"_cpu"] += process_time()-c
            counters[name+"_calls"] += 1
            if kw.get("local_only"):
                counters["local_calls"] += 1
            counters["tiles"],counters["large"] = self.tiles,self.large
            counters["batches"] = self.batches
            return block

        def flush(self):
            if not self.items:
                return
            t,c = perf_counter(),process_time()
            super().flush()
            counters["flush_s"] += perf_counter()-t
            counters["flush_cpu"] += process_time()-c

    perf_pair.spec_for = spec_for
    perf_pair.report = report
    sweep.Sweeps = Trial
    benchmark.Batch = Profile
    perf_pair.run(n,"batch",stage)
    if stage=="solve":
        last = reports["detail"][-1]
        if len(reports["detail"])!=2 or not last["growth"]["tiles"]:
            raise ArithmeticError("incomplete scan")
        if case in ("both","linked","local") and (last["sharing"]["skipped"]!=2
                or not last["sharing"]["shared_bytes"]):
            raise ArithmeticError("no shared operators")
        if case in ("linked","local") and not last["sharing"]["linked"]:
            raise ArithmeticError("no shared coefficients")
        if case=="local" and last["growth"]["local_calls"]!=2*n:
            raise ArithmeticError("wrong number of temporary blocks")
    with (path/(stage+".json")).open("x") as out:
        json.dump(reports,out,allow_nan=False,indent=2)


def compare(n,cases):
    if len(cases)<2 or len(set(cases))!=len(cases):
        raise ValueError("expected distinct variants")
    if "local" in cases:
        if set(cases)!={"local","linked"}:
            raise ValueError("isolate direction pruning against linked")
        control = "linked"
    else:
        if "batch" not in cases:
            raise ValueError("missing batch reference")
        control = "batch"
    records = {}
    job = os.environ["SLURM_JOB_ID"]
    for case in cases:
        data = records[case] = {}
        folder = Path(f"N{n}-{job}-{case}")
        for stage in ("solve","verify"):
            t = perf_counter()
            subprocess.run([sys.executable,"-Bu",__file__,str(n),case,stage],check=True)
            data[stage+"_process_s"] = perf_counter()-t
            data.update(json.loads((folder/(stage+".json")).read_bytes()))
        print("WALL",case,data["solve_process_s"],data["verify_process_s"],flush=True)
    first = records[control]
    for case,data in records.items():
        if case==control:
            continue
        errors = {k:max(abs(u[k]-v[k]) for u,v in
                        zip(first["physics"]["checks"],data["physics"]["checks"]))
                  for k in first["physics"]["checks"][0]}
        aux = max(abs(x-y) for l,r in zip(first["detail"],data["detail"])
                  for a,b in zip(l["aux"],r["aux"]) for x,y in zip(a,b))
        print("DIRECT",case,json.dumps(dict(aux=aux,**errors),allow_nan=False),flush=True)
        if aux>1e-8 or max(errors.values())>1e-8:
            raise ArithmeticError("direct comparison failed")
        if case in ("views","local") and (aux or any(errors.values())):
            raise ArithmeticError("the path-only change should be identical")
        if case=="local":
            for a,b in zip(first["detail"],data["detail"]):
                if (a["actions"]!=b["actions"] or b["growth"]["tiles"]>=a["growth"]["tiles"]):
                    raise ArithmeticError("expected fewer projections at fixed application count")
    print("PASS",n,cases,flush=True)


if __name__=="__main__":
    n = int(sys.argv[1])
    if n not in (6,10):
        raise ValueError(n)
    if sys.argv[-1] in ("solve","verify"):
        if len(sys.argv)!=4 or sys.argv[2] not in CASES:
            raise ValueError(sys.argv)
        run(n,*sys.argv[2:])
    else:
        if any(k not in CASES for k in sys.argv[2:]):
            raise ValueError(sys.argv)
        compare(n,sys.argv[2:])
