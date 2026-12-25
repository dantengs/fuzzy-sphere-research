"""Read saved J receipts only. No physics package or solver is imported."""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re

# Public same-coupling records at ec670f4, listed in docs/Spin5守恒流实测.md.
REFERENCE = {6:(.957361,11.093550010042414,"DMRG44192"),
             8:(.8903705662882018,14.846345139898547,"DMRG44234"),
             10:(.9437,16.565310379798593,"archived_levels_J_mu")}
ROOT = Path(__file__).resolve().parents[2]/"results_cluster"/"spin5_j"


def read(path):
    return json.loads(path.read_bytes())


def require(valid, detail):
    if not valid:
        raise ValueError(detail)


def slurm(base, job):
    s = (base/"logs"/(job+".final")).read_text()
    fields = dict(re.findall(r"(?:^| )([\w/]+)=([^ ]*)",s))
    require(fields["JobId"]==job and fields["NodeList"]=="example-node-384-0",job)
    h,m,t = (int(i) for i in fields["RunTime"].split(":"))
    seconds = t+60*(m+60*h)
    cores = int(fields["CPUs/Task"])
    log = (base/"logs"/(fields["JobName"]+"-"+job+".out")).read_bytes().decode()
    pins = [json.loads(p) for p in re.findall(r"^PHYSICAL_CORES (.*)$",log,re.M)]
    require(pins and all(len(set(p["siblings"]))==len(set(p["cpus"]))==cores
                         and p["host"].split(".")[0]==fields["NodeList"] for p in pins),job)
    require(fields["JobState"]=="COMPLETED" and fields["ExitCode"]=="0:0"
            and f"DONE {job}" in log,job)
    return seconds, cores, pins


def measure(base, job, hashes):
    home = base/"runs"/job
    seconds, cores, pins = slurm(base,job)
    if (home/"terminal.json").is_file():
        payload = read(home/"terminal.json")
        require(all(max(r["errors"])<1.e-11 for rows in payload.values() for r in rows)
                and any(r["width"]==2 for r in payload["J"]),job)
        return None
    check = read(home/"check.json")
    c, m = check["identity"], check["measured"]
    solve = read(base/"runs"/c["job"]/"solve.json")
    replay = c["job"]!=job
    require(c==solve["identity"] and cores==c["threads"] and c["sector"]==[2,0,2]
            and c["nroots"]==1 and c["source"] in hashes and check.get("measured_by",job)==job
            and check.get("verifier",c["source"]) in hashes,job)
    if replay:
        require(m["replay_error"]<1.e-8,job)
    else:
        require(len(pins)==2 and all(p["cpus"]==c["pinned"] for p in pins),job)
        folder = home/"checkpoints"/"generation_00000001"
        manifest = (folder/"manifest.json").read_bytes()
        require(sha256(manifest).hexdigest()==(folder/"COMPLETE").read_text(),job)
        cp = json.loads(manifest)
        history = cp["history"] if "history" in cp else cp["progress"]["history"]
        require(cp["identity"]==c and history==solve["history"] and cp["generation"]==folder.name,job)
    n, spin = c["N"], c["method"]=="spin"
    g, ref, provenance = REFERENCE[n]
    require(c["g"]==g,job)
    errors = [m[k]-v for k,v in (("H",ref),("L2",2.),("C2",3.))]
    limits = (1.e-7,)*3 if n==6 else (2.e-4,2.e-3,2.e-4)
    norm = max(abs(m[k+"_norm"]-1) for k in ("H","L2","C2"))
    h = solve["history"]
    require(norm<1.e-8 and abs(m["energy_change"]-(m["H"]-h[-1]["aux"][0]))<1.e-12,job)
    if spin:
        require(abs(m["energy_change"])<1.e-7 and m["C2_residual"]<1.e-7,job)
    # AB stages are grouped. "direction" is the first sweep's direction,
    # so the last direction must include the parity of the stage length.
    drift = None
    if "physical" in h[-1]:
        end = len(c["caps"])
        require(abs(m["H"]-h[-1]["physical"])<1.e-7,job)
        points = {s["last_sweep"]:s for s in h if "physical" in s}
        if end-2 in points and points[end-2]["cap"]==points[end]["cap"]:
            for i in (end-2,end):
                require((points[i]["direction"]=="right")==bool(points[i]["sweeps"]%2), job)
            drift = points[end]["physical"]-points[end-2]["physical"]
    full_s = m.get("total_s",m["verify_s"])
    peak = m.get("total_kib",m["peak_kib"])
    cpu = m.get("total_cpu",m["cpu_s"])
    cost = {}
    if not replay:
        full_s += solve["with_checkpoint_s"]
        peak = max(peak,solve["with_checkpoint_kib"])
        cpu += solve["cpu_s"]
        cost = dict(setup_s=solve["setup_s"],solve_s=solve["solve_s"],
                    save_s=solve["with_checkpoint_s"]-solve["solve_s"],
                    solve_kib=solve["with_checkpoint_kib"],solve_cpu=solve["cpu_s"],
                    mean_solve_cores=solve["cpu_s"]/solve["solve_s"])
        if spin:
            records = [r for s in h for r in s["records"]]
            require(all(r["method"] in ("block2-olsen","scalar") for r in records),job)
            center = [r for r in records if r["k"]==n//2]
            updates = [r for r in records if r["expansion"]]
            expected = center[1:] if c["extra"] else []
            require(updates==expected and len(center)==len(c["caps"]),job)
            cost.update(env_s=sum(r["env"] for r in records),
                        plan_s=sum(r["setup"] for r in records),
                        local_s=sum(r["solve"] for r in records),
                        max_size=max(r["size"] for r in records),
                        napply=sum(r["napply"] for r in records),
                        center_s=sum(r["time"] for r in center),
                        center_env_s=sum(r["env"] for r in center),
                        center_solver_s=sum(r["solve"] for r in center),
                        center_last_size=center[-1]["size"],
                        center_last_napply=center[-1]["napply"],
                        center_extra_updates=len(updates))
    require(min(errors[1:])>=-1.e-8,"unexpected lower label than allowed by the sector")
    # Numerical proxy for the exact positive gap bound in the J sector.
    # No interval arithmetic here. Clip only roundoff below the exact floor.
    wrong_label = max(errors[1],0.)/4 + max(errors[2],0.)/3
    stats = check.get("stats",{})
    assembly = {side+"_"+key:stats.get(side+"_"+key)
                for side in ("L","R") for key in ("products","distinct","flops")}
    assembly["fallback"] = stats.get("fallback",0) if stats else None
    return dict(job=job,source_job=c["job"],kind="replay" if replay else "solve",N=n,g=g,
                method=c["method"],extra=c["extra"],seed=c["seed"],
                caps="/".join(map(str,c["caps"])),cores=cores,
                reference=provenance,passes=int(all(abs(x)<=y for x,y in zip(errors,limits))),
                H=m["H"],dE=errors[0],physical_drift=drift,H_minus_aux=m["energy_change"],
                slope=m.get("slope"),L2=m["L2"],C2=m["C2"],max_norm_error=norm,
                label_bound_estimate=wrong_label,
                H_residual=m["H_residual"],L2_residual=m["L2_residual"],C2_residual=m["C2_residual"],
                **cost,verify_s=m["verify_s"],slope_s=m.get("slope_s"),
                verify_kib=m.get("total_kib",m["peak_kib"]),timed_s=full_s,
                peak_gib=peak/2**20,process_cpu_h=cpu/3600,
                slurm_s=seconds,physical_core_h=seconds*cores/3600,**assembly)


def render(base):
    for line in (base/"receipts.sha256").read_text().splitlines():
        digest, path = line.split("  ",1)
        require(sha256((base/path).read_bytes()).hexdigest()==digest,path)
    hashes = {sha256(p.read_bytes()).hexdigest() for p in base.glob("???????.sha256")}
    jobs = (base/"submissions").read_text().splitlines()
    require(len(set(jobs))==len(jobs),"duplicate submission")
    rows = [r for j in jobs if (r:=measure(base,j,hashes)) is not None]
    out = io.StringIO()
    cols = list(dict.fromkeys(k for row in rows for k in row))
    writer = csv.DictWriter(out,fieldnames=cols,lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode()


def centers(base, content):
    """Read per-sweep workload and times at the only cut being compressed."""
    out = io.StringIO()
    writer = csv.writer(out,lineterminator="\n")
    writer.writerow(["N","job","extra","sweep","M","direction","size","paths","napply",
                     "environment_including_expansion_s","assembly_s","local_s","center_s","other_cuts_s",
                     "center_aux","physical","left_added","right_added","support_loss_max",
                     "residual_weight_fraction"])
    controls = {}
    for row in csv.DictReader(io.StringIO(content.decode())):
        if row["kind"]!="solve" or not row["slope"] or row["method"]!="spin":
            continue
        job,n,extra = row["job"],int(row["N"]),int(row["extra"])
        data = read(base/"runs"/job/"solve.json")
        for stage in data["history"]:
            mid, = [r for r in stage["records"] if r["k"]==n//2]
            a = mid["expansion"]
            added_l = added_r = loss = ratio = None
            if a:
                added_l,added_r = (a[k]["added"] for k in ("left","right"))
                loss = max(a[k]["loss"][0] for k in ("left","right"))
                require(loss<=1.e-18 and max(added_l,added_r)<=extra,job)
                norm = a["norm"][0]
                ratio = a["joint_weight"][0]/norm**2 if norm else None
                require(ratio is None or 0<=ratio<1+1.e-8,job)
            if stage["last_sweep"]==1:
                # The first, uncompressed sweep must share its numerical
                # problem with the full run. Restrict comparisons to this
                # seed, cap and target, while timing may change with load.
                key = n,row["caps"],row["seed"],row["g"]
                old = controls.setdefault(key,stage)
                require(abs(old["physical"]-stage["physical"])<1.e-8 and
                        [r["size"] for r in old["records"]]==[r["size"] for r in stage["records"]],job)
            writer.writerow([n,job,extra,stage["last_sweep"],stage["cap"],stage["direction"],
                mid["size"],mid["npaths"],mid["napply"],mid["env"],mid["setup"],mid["solve"],
                mid["time"],stage["wall"]-mid["time"],mid["aux"][0],stage["physical"],
                added_l,added_r,loss,ratio])
    return out.getvalue().encode()


def compare(content):
    """Candidate minus comparator, grouped only for the fixed cold schedules."""
    groups = {}
    out = io.StringIO()
    writer = csv.writer(out,lineterminator="\n")
    writer.writerow(["N","g","candidate","comparator","both_pass","dH","dSlope",
                     "solve_ratio","timed_ratio","slurm_ratio","peak_ratio","cpu_ratio"])
    for row in csv.DictReader(io.StringIO(content.decode())):
        if row["kind"]!="solve" or not row["slope"]:
            continue
        key = "center" if int(row["extra"]) else row["method"]
        group = groups.setdefault(row["N"],{})
        require(key not in group,"ambiguous cold benchmark")
        group[key] = row
    for n,group in groups.items():
        for a,b in (("spin","ab"),("center","ab"),("center","spin")):
            if a not in group or b not in group:
                continue
            u,v = group[a],group[b]
            require(all(u[k]==v[k] for k in ("g","cores","seed","reference")),n)
            if b=="spin":
                require(u["caps"]==v["caps"],n)
            writer.writerow([n,u["g"],u["job"],v["job"],min(u["passes"],v["passes"]),
                             *(float(u[k])-float(v[k]) for k in ("H","slope")),
                             *(float(u[k])/float(v[k]) for k in
                               ("solve_s","timed_s","slurm_s","peak_gib","process_cpu_h"))])
    return out.getvalue().encode()


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base",type=Path,default=ROOT)
    parser.add_argument("--generate",action="store_true",help="write new summary and comparison CSVs")
    args = parser.parse_args()
    content = render(args.base)
    outputs = {args.base/"summary.csv":content,args.base/"comparisons.csv":compare(content),
               args.base/"centers.csv":centers(args.base,content)}
    if args.generate:
        require(not any(p.exists() for p in outputs),"refusing to replace an existing table")
    for csv_file,table in outputs.items():
        if args.generate:
            with csv_file.open("xb") as f:
                f.write(table)
        require(csv_file.read_bytes()==table,"summary differs from receipts")
    print(f"{len(content.splitlines())-1} measurements checked")
