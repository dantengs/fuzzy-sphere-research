"""Validate frozen worker receipts and summarize first-passage costs without solving."""
from argparse import ArgumentParser
from csv import DictReader, DictWriter
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]/"results_cluster"
BASE = ROOT/"spin5_t"
NODE = "example-node-384-0"


def require(condition, text):
    if not condition:
        raise ValueError(text)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def receipts(path, directory, *, complete=False):
    seen = set()
    for line in path.read_text().splitlines():
        h,name = line.split("  ",1)
        rel = Path(name)
        require(not rel.is_absolute() and ".." not in rel.parts and rel not in seen,name)
        require(digest(directory/rel)==h,f"changed {name}")
        seen.add(rel)
    if complete:
        require(seen=={p.relative_to(directory) for p in directory.rglob("*")
                       if p.is_file() and p!=path},f"incomplete {path}")


def references():
    ref = {}
    for n in (6,8):
        # Same-coupling, independent high-bond DMRG runs, checked via AB paths.
        old = read(ROOT/f"small_convergence/run03/N{n}-stress-1/checked.json")
        r, spec = old["measured"],old["identity"]
        require(spec["target"]=="stress" and spec["sector"]==[0,0,4]
                and spec["config"]["N"]==n and abs(r["L2"]-6.)<1.e-8
                and abs(r["C2"])<1.e-8 and r["H_residual"]<1.e-8,"DMRG reference")
        ref[n] = spec["config"]["g"],r["H"]
    for r in DictReader((ROOT/"n10_jt/levels.csv").read_text().splitlines()):
        if r["state"]=="T_munu":
            ref[10] = float(r["g"]),float(r["E_ed"])
    # Archived TOML includes a same-g slope only for N=10.
    doc = (ROOT/"calibration_speed/points/ed/reference.toml").read_text()
    first = doc.split("[[points]]")[1]
    g = float(re.search(r"^g = (.*)$",first,re.M)[1])
    state = first.split("[points.states.stress]")[1].split("[points.")[0]
    e = float(re.search(r"^    E = (.*)$",state,re.M)[1])
    require(g==ref[10][0] and abs(e-ref[10][1])<1.e-12,"wrong slope reference")
    return ref,float(re.search(r"^    dE = (.*)$",state,re.M)[1])


def physical(log, cores):
    line, = [line for line in log.read_text().splitlines() if line.startswith("PHYSICAL_CORES ")]
    p = json.loads(line.split(" ",1)[1])
    require(p["host"].split(".")[0]==NODE and p["task"]==cores==len(set(p["cpus"]))
            and set(p["cpus"])<=set(p["allowed"]) and len(set(p["siblings"]))==cores,
            "wrong physical core count")
    for cpu,siblings in zip(p["cpus"],p["siblings"]):
        require(set(map(int,siblings.split(",")))&set(p["cpus"])=={cpu},"SMT overlap")
    return p["cpus"]


def status(base,j,name,n,cores,mem,*,stage="solve"):
    logs = base/"logs"
    worker = read(logs/f"{j}-{stage}.json")
    require((worker["job"],worker["node"],worker["cores"])==(j,NODE,cores),"identity")
    status = dict(v.split("=",1) for v in (logs/f"{j}.final").read_text().split() if "=" in v)
    failed = base.name=="trial-01"
    require(status["JobState"]==("FAILED" if failed else "COMPLETED")
            and status["ExitCode"]==("1:0" if failed else "0:0")
            and status["NodeList"]==NODE and int(status["CPUs/Task"])==cores
            and status["JobId"]==j and status["JobName"]==name
            and status["MinMemoryNode"]==str(mem)+"G"
            and worker["returncode"]==int(failed),f"bad Slurm record {j}")
    cpus = physical(logs/f"{name}-{j}.out",cores)
    return worker,cpus,failed

def round_rows(base,j,cores,algo,n,worker,ref,slope_ref):
    folder = base/f"trial-{j}"
    receipts(folder/"derived.sha256",base)
    doc = read(folder/"result.json")
    ident = doc["identity"]
    settings = ident["settings"]
    require(ident["source"]==digest(base/"inputs.sha256") and settings["N"]==ident["N"]==n
            and ident["threads"]==cores and ident["nroots"]==1 and ident["sector"]==[0,0,4]
            and ident["seed"]==1200702+n*10000+102 and settings["algo"]==algo
            and ident["penalty_C2"]==(8. if algo=="ab" else 0.),"solver identity")
    g,e = ref[n]
    require(g==ident["g"] and len(doc["rows"])==len(settings["caps"]),"wrong reference point")
    if settings["audit"]:
        test = read(folder/"audit.json")
        require(max(abs(test["H"]-test["edge_H"]),abs(test["L2"]-test["edge_L2"]),
                    abs(test["C2"]),abs(test["restored"]-doc["rows"][-1]["E"]))<1.e-8,
                "independent audit")
    if algo=="spin":
        sweeps = read(folder/"sweeps.json")
        require(len(sweeps)==2*len(doc["rows"]) and all(
            len(s["records"])==n-1 and
            all(r["method"] in ("scalar","block2-olsen") for r in s["records"])
            for s in sweeps),"unexpected solver")
    total_dmrg = total_measure = total_cp = 0.
    prev = {}
    for i,r in enumerate(doc["rows"]):
        require(r==read(folder/("step-%02d.json"%i)) and r["sweeps"]==2*(i+1)
                and r["M"]==settings["caps"][i] and r["index"]==i,"incomplete round")
        require(abs(r["norm"]-1.)<1.e-8 and r["L2"]>=6.-1.e-8 and r["C2"]>=-1.e-8,
                "outside physical sector")
        total_dmrg += r["dmrg_s"]
        total_measure += r["measure_s"]
        total_cp += r["checkpoint_s"]
        wall = r["end"]-worker["start"]
        overhead = wall-r["elapsed"]
        require(-0.01<=overhead<wall<=worker["elapsed"]+.01,"clock discrepancy")
        err = r["E"]-e
        same = r["M"]==prev.get("M")
        strict = abs(err)<=2.e-4 and abs(r["L2"]-6)<=2.e-3 and abs(r["C2"])<=2.e-4
        loose = abs(err)<=5.e-4 and abs(r["L2"]-6)<=.01 and abs(r["C2"])<=.01
        stable = same and abs(r["E"]-prev["E"])<=5.e-5
        modes = dict(loose=loose,strict=strict,strict_repeat=strict and stable)
        yield dict(run=base.relative_to(BASE).as_posix(),job=j,N=n,g=g,method=algo,threads=cores,
                   sweeps=r["sweeps"],cap=r["M"],actual=r["actual"],extra=settings["extra"],
                   E=r["E"],error=err,L2=r["L2"],C2=r["C2"],slope=r.get("slope",""),
                   slope_error=r["slope"]-slope_ref if n==10 else "",
                   **{k+"_drift":r[k]-prev[k] if same and k in r else ""
                      for k in ("E","L2","C2","slope")},**modes,
                   wall_s=wall,launch_setup_s=overhead+doc["setup"],dmrg_s=total_dmrg,
                   measure_s=total_measure,checkpoint_s=total_cp,peak_GiB=r["peak_kib"]/2**20,
                   core_s=wall*cores,cpu_s=r.get("cpu_s",""),final_wall_s=worker["elapsed"],
                   final_cpu_s=worker["cpu_s"],final_peak_GiB=worker["peak_kib"]/2**20)
        prev = r

def all_rows(active):
    ref,slope_ref = references()
    seen = set()
    groups = sorted(BASE.glob("trial-*"))
    repeated = sorted(BASE.glob("repeat-*"))
    for outer in groups+repeated:
        receipts(outer/"receipts.sha256",outer,complete=True)
    for outer in repeated:
        groups.extend([outer/"ab",outer/"spin"])
        for tag,original in (("ab","trial-03"),("spin","trial-04")):
            require(digest(outer/tag/"inputs.sha256")==digest(BASE/original/"inputs.sha256"),
                    "sequential replay changed source")
    allocations = {}
    for base in groups:
        for gate in base.glob("passed-*.sha256"):
            receipts(gate,base)
        for line in (base/"submissions").read_text().splitlines():
            _,j,name,n,algo,mem,cores,*argv = line.split()
            cores,n,mem = int(cores),int(n),int(mem)
            require((base,j) not in seen and n in ref,"unexpected submission")
            seen.add((base,j))
            worker,cpus,failed = status(base,j,name,n,cores,mem)
            require(worker["command"][2:]==[str(n),algo,*argv],"changed arguments")
            if base.parent in repeated:
                original = "trial-03" if algo=="ab" else "trial-04"
                source = "44655" if algo=="ab" else "44670"
                roots = (BASE/original/("trial-"+source),base/("trial-"+j))
                a,b = (read(x/"result.json")["identity"] for x in roots)
                require(a==b,"replay parameters differ from the first measurement")
                if algo=="ab":
                    allocations[j] = cpus,worker["finish"]
                else:
                    require(allocations[j][0]==cpus and allocations[j][1]<worker["start"],
                            "repeat must use exactly the same cores in sequence")
            active.append((worker["start"],worker["finish"],cpus,mem))
            if not failed:
                yield from round_rows(base,j,cores,algo,n,worker,ref,slope_ref)


def checks(active):
    for base in sorted(BASE.glob("checks-*")):
        receipts(base/"receipts.sha256",base,complete=True)
        for gate in base.glob("passed-*.sha256"):
            receipts(gate,base)
        for line in (base/"submissions").read_text().splitlines():
            _,j,name,n,algo,mem,cores,*args = line.split()
            cores,n,mem = int(cores),int(n),int(mem)
            if algo=="tensor":
                worker,cpus,failed = status(base,j,name,n,cores,mem,stage="tensor")
                receipts(base/f"trial-{j}/derived.sha256",base)
                require(not failed and "Ran 5 tests" in (base/f"logs/{name}-{j}.out").read_text(),
                        "incomplete tensor tests")
                active.append((worker["start"],worker["finish"],cpus,mem))
                continue
            src,old = args
            worker,cpus,failed = status(base,j,name,n,cores,mem,stage="check")
            require(not failed and algo=="check" and
                    worker["command"][2:]==[str(n),algo,src,old],"changed check")
            active.append((worker["start"],worker["finish"],cpus,mem))
            folder = base/("trial-"+j)
            receipts(folder/"derived.sha256",base)
            test = read(folder/"check.json")
            a = read(BASE/src/("trial-"+old)/"result.json")
            row = a["rows"][-1]
            spec = a["identity"]
            spin = spec["settings"]["algo"]=="spin"
            require(test["input_job"]==old and test["source"]==src and test["worker_job"]==j
                    and test["round"]==row and test["N"]==n==spec["N"]
                    and test["target"]==[2*n,0,0,-4 if spin else 4]
                    and test["reflected"]==spin and test["generation"]==len(a["rows"]),
                    "wrong state or magnetic projection")
            y = test["measured"]
            err = dict(E=y["H"]-row["E"],L2=y["L2"]-row["L2"],C2=y["C2"]-row["C2"],
                       slope=-y["P"]-row["slope"])
            require(err==test["difference"] and max(map(abs,err.values()))<1.e-8 and
                    all(abs(y[k+"_norm"]-1.)<1.e-8 for k in ("H","C2","L2","P")),
                    "inconsistent physical measurement")
            yield dict(run=src,job=old,check_job=j,N=n,method=test["method"],g=spec["g"],
                       cap=row["M"],sweeps=row["sweeps"],reflected=spin,manifest=test["manifest"],
                       E=y["H"],L2=y["L2"],C2=y["C2"],slope=-y["P"],
                       **{k+"_diff":v for k,v in err.items()},
                       **{k+"_residual":y[k+"_residual"] for k in ("H","L2","C2")},
                       cores=cores,wall_s=worker["elapsed"],cpu_s=worker["cpu_s"],
                       peak_GiB=worker["peak_kib"]/2**20)


def edge_support():
    root = BASE/"support-01"
    receipts(root/"receipts.sha256",root,complete=True)
    sectors = {}
    for row in DictReader((root/"sectors.tsv").read_text().splitlines(),delimiter="\t"):
        j,g,k,*q = map(int,row.values())
        sectors.setdefault((j,g,k),set()).add(tuple(q))
    for n,a,b,cut in ((6,44634,44638,5),(8,44640,44642,6)):
        labels = sectors[b,max(g for j,g,k in sectors if j==b),cut]
        for job,g,k in sorted(sectors):
            if job in (a,b) and k==cut:
                actual = sectors[job,g,k]
                yield dict(N=n,job=job,generation=g,cut=k,sector_count=len(actual),
                           comparison_job=b,reference_count=len(labels),
                           missing=sorted(labels-actual),new=sorted(actual-labels))


def central(rows):
    for r in rows:
        if r["metric"]!="last" or r["method"]!="spin" or r["N"]!=10:
            continue
        a = read(BASE/r["run"]/("trial-"+r["job"])/"sweeps.json")
        for part in ("all","central"):
            def records(s):
                return [v for v in s["records"] if part=="all" or v["k"]==5]
            pick = [v for s in a for v in records(s)]
            yield dict(run=r["run"],job=r["job"],part=part,
                       max_dimension=max(v["size"] for v in pick),
                       max_after_first=max(v["size"] for s in a[1:] for v in records(s)),
                       **{k:sum(v[k] for v in pick) for k in ("env","setup","solve","time","napply")})


def comparison(first,verified):
    check = {(r["run"],r["job"]):r for r in verified}
    for spin in first:
        if spin["method"]!="spin" or not spin["slope"] or spin["metric"] not in ("strict","last"):
            continue
        src = "trial-03" if spin["run"].startswith("trial-") else spin["run"].split("/")[0]+"/ab"
        baseline, = [r for r in first if r["run"]==src and r["method"]=="ab"
                     and r["N"]==spin["N"] and r["metric"]==spin["metric"]]
        require(spin["strict"] and baseline["strict"] and spin["g"]==baseline["g"] and
                spin["threads"]==baseline["threads"], "not a precision-matched pair")
        p = dict(N=spin["N"],g=spin["g"],metric=spin["metric"],spin=spin["job"],
                 ab=baseline["job"],center=bool(spin["extra"]),threads=spin["threads"],
                 spin_s=spin["wall_s"],ab_s=baseline["wall_s"],
                 speed=baseline["wall_s"]/spin["wall_s"],
                 spin_peak=spin["peak_GiB"],ab_peak=baseline["peak_GiB"],
                 **{k+"_diff":spin[k]-baseline[k] for k in ("E","L2","C2","slope")})
        qa = [check.get((r["run"],r["job"])) for r in (spin,baseline)]
        if spin["metric"]=="last" and all(qa):
            # N=6 also recorded a further rightward sweep after the timed end.
            times = [r["wall_s" if spin["N"]==6 else "final_wall_s"]+q["wall_s"]
                     for r,q in zip((spin,baseline),qa)]
            peaks = [max(r["peak_GiB"],q["peak_GiB"]) for r,q in zip((spin,baseline),qa)]
            p.update(qa_spin_s=times[0],qa_ab_s=times[1],qa_speed=times[1]/times[0],
                     qa_spin_peak=peaks[0],qa_ab_peak=peaks[1])
        yield p


def validate_resources(active):
    for start,_,_,_ in active:
        jobs = [(cpus,mem) for a,b,cpus,mem in active if a<=start<b]
        cores = [x for cpus,mem in jobs for x in cpus]
        require(len(set(cores))==len(cores)<=64 and sum(mem for cpus,mem in jobs)<=88,
                "overlapping cores or memory limit")


def table(result, rows, write):
    out = StringIO()
    fields = dict.fromkeys(k for r in rows for k in r)
    writer = DictWriter(out,fieldnames=fields,lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    data = out.getvalue().encode()
    if write:
        result.write_bytes(data)
    require(result.read_bytes()==data,f"stale table {result}")
    print(result.name,len(rows),digest(result))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="write deterministic summary tables")
    args = parser.parse_args()
    active = []
    rows = list(all_rows(active))
    verified = list(checks(active))
    validate_resources(active)
    if verified:
        table(BASE/"checks.csv",verified,args.write)
    table(BASE/"rounds.csv",rows,args.write)
    first = []
    for run,job in dict.fromkeys((r["run"],r["job"]) for r in rows):
        group = [r for r in rows if r["job"]==job and r["run"]==run]
        for metric in ("loose","strict","strict_repeat","last"):
            r = group[-1] if metric=="last" else next((r for r in group if r[metric]),None)
            if r:
                first.append(dict(metric=metric,**r))
    table(BASE/"first.csv",first,args.write)
    table(BASE/"support.csv",list(edge_support()),args.write)
    table(BASE/"central.csv",list(central(first)),args.write)
    table(BASE/"comparison.csv",list(comparison(first,verified)),args.write)


if __name__=="__main__":
    main()
