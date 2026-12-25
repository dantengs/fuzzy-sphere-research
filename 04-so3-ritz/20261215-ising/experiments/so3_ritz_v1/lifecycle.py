"""Keep single-use submit semantics and preserve IDs after interrupted submissions."""
import re
import time
from campaign import d, NAME, SCRATCH, PARENT, require, snapshot, check_gate, digest


def recover(step):
    """Use only this stage's durable Slurm receipt list and exact working directory."""
    folder = SCRATCH / step
    expected = set(d.read(folder/"source.json")["jobs"])
    require(all(re.fullmatch(NAME,k) for k in expected))
    root = PARENT+"/"+step
    ids = {}
    lines = d.ssh("cd "+root+"; if test -f submitted.ids; then cat submitted.ids; fi")
    for row in lines.splitlines():
        k, number = row.split()
        require(k in expected and k not in ids and number.isdigit())
        ids[k] = number
    # Also cover a disconnect between sbatch returning and writing submitted.ids.
    active = d.ssh('squeue -h -u "$USER" -o "%A|%j|%Z"')
    for row in active.splitlines():
        fields = row.split("|")
        if len(fields) != 3 or fields[2]!=root:
            continue
        num, job, _ = fields
        require(job.startswith("so3_") and job[4:] in expected and num.isdigit())
        require(ids.setdefault(job[4:],num)==num)
    require(len(set(ids.values())) == len(ids))
    for k, num in ids.items():
        print("RECOVERED", k, num, flush=True)
    partial = folder / "recovered_ids.json"
    if not partial.exists():
        d.write(partial, ids)
    # A partial batch cannot be certified or submitted again. Its original jobs
    # remain individually trackable. Never fabricate a durable Slurm receipt.
    require(set(ids) == expected and len(lines.splitlines()) == len(ids))
    path = folder / "ids.json"
    if not path.exists():
        d.write(path, ids)
    require(d.read(path)==ids)


def monitor(step):
    folder = SCRATCH/step
    spec = d.read(folder/"source.json")
    ids = d.read(folder/"ids.json")
    require(set(ids)==set(spec["jobs"]) and all(v.isdigit() for v in ids.values()))
    root = PARENT+"/"+step
    remote = "cd "+root+"; "
    latest, absent = {}, {}
    while True:
        jobs = d.poll(folder,remote,spec)
        for k,v in jobs.items():
            if latest.get(k)!=v["state"]:
                print(k,v["id"],v["state"],v["reason"],v["node"],v["elapsed"],flush=True)
            latest[k] = v["state"]
        pending = {v:k for k,v in ids.items() if jobs.get(k,{}).get("state") not in d.FINAL}
        if not pending:
            require(all(v["state"]=="COMPLETED" for v in jobs.values()))
            return
        # scontrol may forget short jobs. Don't wait forever or silently mark a
        # missing ID complete. Preserve accounting metadata for manual recovery.
        active = set(d.ssh("squeue -h -u \"$USER\" -o %A").split())
        for n in pending:
            absent[n] = 0 if n in active else absent.get(n,0)+1
            if absent[n] >= 3:
                path = folder/("accounting_"+n+".json")
                info = d.ssh("sacct -XnP -j "+n+" -o JobIDRaw,State,ExitCode,Elapsed || true")
                if not path.exists():
                    d.write(path, dict(id=n,stage=step,accounting=info.splitlines()))
                raise RuntimeError("missing live job metadata")
        time.sleep(5)


def operation(action, step):
    require(re.fullmatch(NAME,step))
    if action == "recover":
        return recover(step)
    if action == "monitor":
        return monitor(step)
    if action == "submit":
        folder = SCRATCH/step
        require(not (folder/"ids.json").exists())
        info = d.read(folder/"source.json")
        objects,_ = snapshot(step,info["commit"])
        require(info["stage"]==step and digest(objects["manifest.json"])==info["manifest"])
        require(objects["manifest.json"]==(folder/"manifest.json").read_bytes())
        require(d.read(folder/"pins.json")==d.read(folder/"tested.json"))
        check_gate(step)
        try:
            d.main(action,step)
        except Exception:
            recover(step)
        return
    d.main(action,step)
