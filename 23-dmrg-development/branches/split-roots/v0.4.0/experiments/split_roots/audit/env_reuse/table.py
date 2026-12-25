"""Render completed trial receipts as CSV without any solver or state files."""
import argparse
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import sys


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def read(file):
    return json.loads(file.read_bytes())


def compare(folder,reference,replay):
    """Recompute direct differences from raw records, independently of the log."""
    def collect(path):
        n,job,mode = path.name.split("-")
        if replay:
            data = read(path/"solve.json")
            cfg = data["trial"]
            schedule = [row["direction"] for row in data["detail"]]
            aux = [row for sweep in data["detail"] for row in sweep["aux"]]
            checks = read(path/"verify.json")["physics"]["checks"]
        else:
            cfg = read(path/"config.json")
            data = read(path/"summary.json")
            raw = read(path/f"verified-{job}.json")
            schedule = raw["caps"]
            aux,checks = data["aux"],data["checks"]
            if (checks!=raw["checks"] or any(raw[k]!=v for k,v in cfg.items()) or
                    len(schedule)!=raw["sweeps"] or raw["jobs"]!=[job]*len(schedule)):
                raise ValueError(f"inconsistent cold records: {path}")
        if (cfg.pop("experiment")!=mode or len(checks)!=2 or len(aux)!=(int(n[1:])-1)*len(schedule)
                or any(len(v)!=2 for v in aux) or not checks[0]["energy"]<checks[1]["energy"]):
            raise ValueError(f"incomplete pair: {path}")
        return cfg,schedule,aux,checks

    a,b = collect(folder),collect(reference)
    if a[:2]!=b[:2] or any(u.keys()!=v.keys() for u,v in zip(a[3],b[3])):
        raise ValueError(f"incompatible configs or check fields: {folder}")
    def error(x,y):
        d = abs(x-y)
        if not math.isfinite(d):
            raise ValueError(f"nonfinite difference: {folder}")
        return d
    diff = {key:max(error(u[key],v[key]) for u,v in zip(a[3],b[3])) for key in a[3][0]}
    return dict(sweeps=len(a[1]),delta_energy=diff["energy"],delta_checks=max(diff.values()),
                delta_aux=max(error(x,y) for u,v in zip(a[2],b[2]) for x,y in zip(u,v)))


def verify_receipts(root,name):
    for line in (root/name).read_text().splitlines():
        h,path = line.split("  ",1)
        if digest(root/path)!=h:
            raise ValueError(f"checksum mismatch: {path}")


def rows(root,reference="batch"):
    verify_receipts(root,"receipts.sha256")
    if (root/"replay.sha256").exists():
        verify_receipts(root,"replay.sha256")
    version = (root/"commit").read_text().strip()
    source = digest(root/"inputs.sha256")
    for folder in sorted(root.glob("N*-*-*")):
        size,job,mode = folder.name.split("-")
        n = int(size[1:])
        final = (root/"logs"/(job+".final")).read_text()
        if "JobState=COMPLETED " not in final:
            continue  # partial stages are only described in the failure log
        output = (root/"logs"/f"env-{job}.out").read_text().splitlines()
        if not output[-1].startswith("FINISHED ") or not any(t.startswith("PASS ") for t in output):
            raise ValueError(f"incomplete job: {job}")
        replay = (folder/"solve.json").exists()
        direct = compare(folder,root/f"{size}-{job}-{reference}",replay)
        if not replay:
            data = read(folder/"summary.json")
            cfg = read(folder/"config.json")
            if cfg["source"]!=source or not data["strict"] or data["mode"]!=mode:
                raise ValueError(folder)
            calls,sharing = data["growth"],data["reuse"]
            verify = data["verification"]
            init,pair = data["init_s"],data["last_pair_s"]
            scan,peak = data["sweep_s"],data["peak_kib"]
            wall = sum(data["timings"].values())
            verify_s,checks = verify["wall_s"],data["checks"]
            start,actions = 0,data["actions"]
            err = max(data["ed_error"])
            local = data["max_local"]
            if abs(scan+init-data["dmrg_s"])>1e-8:
                raise ValueError("inconsistent cold timings")
        else:
            solve,check = read(folder/"solve.json"),read(folder/"verify.json")
            meta = solve["trial"]
            cfg = meta["config"]
            if (meta["code"]!=source or meta["experiment"]!=mode or meta["job"]!=job or
                    meta["archive"]!=digest(root/"public.sha256") or check["replay_passed"]["N"]!=n):
                raise ValueError(folder)
            last = solve["detail"][-1]
            calls,sharing = last["growth"],last["sharing"]
            pair = scan = solve["pair"]["pair_s"]
            init,peak = solve["pair"]["init"],solve["pair"]["peak_kib"]
            start,actions = meta["initial_generation"],solve["pair"]["calls"]
            verify = check["physics"]
            verify_s,checks = verify["elapsed"],verify["checks"]
            line, = [s for s in output if s.startswith(f"WALL {mode} ")]
            wall = sum(map(float,line.split()[2:]))
            err = ""
            local = solve["pair"]["worst_local"]
        if n!=cfg["N"] or len(checks)!=2:
            raise ValueError("mismatched roots")
        t = calls["aux_s"]+calls["rect_s"]+sharing.get("seconds",calls["physical_s"])
        yield dict(revision=version[:7],job=job,N=n,mode=mode,g=cfg["g"],threads=cfg["threads"],
                   start=start,init_s=init,scans_s=scan,last_pair_s=pair,dmrg_s=init+scan,
                   verify_s=verify_s,process_wall_s=wall,solve_kib=peak,verify_kib=verify["peak_kib"],
                   env_s=t,aux_s=calls["aux_s"],rect_s=calls["rect_s"],
                   physical_s=sharing.get("seconds",calls["physical_s"]),
                   flush_s=calls.get("flush_s",""),tiles=sharing.get("tiles",calls.get("tiles","")),
                   actions=actions,cache_estimate=sharing.get("coeff_bytes",""),
                   cumulative_shared_bytes=sharing.get("shared_bytes",""),
                   cumulative_physical_bytes=sharing.get("total_bytes",""),
                   rejected_labels=sharing.get("local_labels",""),
                   dependent_labels=sharing.get("inherited_labels",""),
                   E0=checks[0]["energy"],ES=checks[1]["energy"],ed_error=err,
                   max_local=local,**direct,
                   max_full_residual=max(v for c in checks for k,v in c.items() if k.endswith("_residual")))


def replay_history(folder,solve):
    history = []
    for i,detail in enumerate(solve["detail"],1):
        path = folder/f"generation_{i:08d}"
        file = path/"manifest.json"
        if digest(file)!=(path/"COMPLETE").read_text():
            raise ValueError(f"bad manifest digest: {file}")
        doc = read(file)
        if (doc["generation"]!=path.name or doc["identity"]!=solve["trial"] or
                len(doc["history"])!=i or doc["history"][:-1]!=history):
            raise ValueError(f"inconsistent checkpoint: {file}")
        history = doc["history"]
        row = history[-1]
        if (detail["direction"]!=row["direction"] or detail["elapsed"]!=row["elapsed"]
                or detail["aux"]!=[r["aux"] for r in row["records"]]
                or detail["actions"]!=sum(r["napply"] for r in row["records"])):
            raise ValueError(f"records disagree: {file}")
    return history


def sweeps(root,control="batch"):
    """Per-direction costs from the two-generation replay records only."""
    for line in rows(root,control):
        if line["start"]==0:
            continue
        n,job,mode = line["N"],line["job"],line["mode"]
        prefix = f"N{n}-{job}-"
        folder,reference = root/(prefix+mode),root/(prefix+control)
        solve = read(folder/"solve.json")
        pair = replay_history(folder,solve)
        original = replay_history(reference,read(reference/"solve.json"))
        previous = {}
        for i,(detail,row,ref) in enumerate(zip(solve["detail"],pair,original),1):
            data,base = row["records"],ref["records"]
            order = list(range(1,n))
            if row["direction"]=="left":
                order.reverse()
            if (row["cap"]!=ref["cap"] or [r["k"] for r in data]!=order
                    or [r["k"] for r in base]!=order):
                raise ValueError(f"cut or cap mismatch: {folder}")
            current = detail["growth"]
            d = {k:v-previous.get(k,0) for k,v in current.items()}
            previous = current
            # CPU time is available inside grow and flush, not in the alias checks.
            other = sum(d[k+"_s"] for k in ("aux","rect","physical"))-d["flush_s"]
            cpu = sum(d[k+"_cpu"] for k in ("aux","rect","physical"))-d["flush_cpu"]
            if any(len(a.get("loss",()))!=len(b.get("loss",())) for a,b in zip(data,base)):
                raise ValueError(f"missing truncation history: {folder}")
            loss = max(abs(x-y) for a,b in zip(data,base)
                       for x,y in zip(a.get("loss",()),b.get("loss",())))
            yield dict(job=job,N=n,mode=mode,original_sweep=line["start"]+i,cap=row["cap"],
                       direction=row["direction"],elapsed=row["elapsed"],actions=detail["actions"],
                       max_action_delta=max(abs(a["napply"]-b["napply"]) for a,b in zip(data,base)),
                       changed_dimensions=sum(a["size"]!=b["size"] for a,b in zip(data,base)),
                       max_loss_delta=loss,solve_s=sum(r["solve"] for r in data),
                       setup_s=sum(r["setup"] for r in data),tiles=d["tiles"],large=d["large"],
                       flush_s=d["flush_s"],flush_cpu_s=d["flush_cpu"],
                       other_grow_s=other,other_grow_cpu_s=cpu)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sweeps",action="store_true")
    parser.add_argument("--reference",choices=("batch","linked"),default="batch")
    parser.add_argument("roots",nargs="+",type=Path)
    args = parser.parse_args()
    render = sweeps if args.sweeps else rows
    records = [r for root in args.roots for r in render(root,args.reference)]
    if not records:
        sys.exit("no completed records")
    table = csv.DictWriter(sys.stdout,list(records[0]),lineterminator="\n")
    table.writeheader()
    table.writerows(records)
