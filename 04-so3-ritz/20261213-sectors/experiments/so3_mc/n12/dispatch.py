"""Local lifecycle manager. Only whitelisted source and ciphertext traverse SSH."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import tarfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SCRATCH = ROOT/"scratch"/"so3_n12"
TARGET = "ResearchCluster"
PARENT = "/nfs/work/researcher/dqcp_so3_n12_20261213.Kvq9VNAm"
SSH = ["-o", "BatchMode=yes", "-o", "ConnectTimeout=15"]
ENGINE = "/usr/bin/python3 -I -B -S experiments/so3_mc/n12/engine.py"
HEX = r"[a-f0-9]{64}"
FINAL = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
         "PREEMPTED", "BOOT_FAIL", "DEADLINE", "REVOKED"}


def require(ok):
    if not ok:
        raise ValueError("invalid provenance or job state")


def sha(b):
    return sha256(b).hexdigest()


def run(cmd):
    r = subprocess.run(cmd, cwd=ROOT, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL)
    if r.returncode:
        raise RuntimeError("external command failed: "+Path(cmd[0]).name+" "+str(r.returncode))
    return r.stdout.decode("utf8").strip()


def ssh(cmd):
    return run(["ssh", *SSH, TARGET, "set -eu; umask 077; "+cmd])


def write(path, obj):
    with path.open("x", encoding="utf8", newline="\n") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)
        f.write("\n")


def read(path):
    return json.loads(path.read_bytes())


def prepare(step, folder):
    spec = json.loads(run([sys.executable, "-I", "-B", str(HERE/"bundle.py"), step]))
    dest = PARENT+"/"+step
    write(folder/"source.json", spec)
    ssh("mkdir "+dest)
    run(["scp", *SSH, str(folder/"input.tar"), TARGET+":"+dest+"/input.tar"])
    pins = json.loads(ssh("cd "+dest+"; echo '"+spec["source_tar"]+"  input.tar' | sha256sum -c --status -; "
                          "tar -xf input.tar; bash -n experiments/so3_mc/n12/batch.sh; "
                          "ulimit -c 0; ulimit -v 1572864; timeout 90s nice -n 19 "+
                          ENGINE+" prepare "+spec["manifest"]))
    require(set(pins) == set(spec["jobs"]) and all(re.fullmatch(HEX, h) for h in pins.values()))
    write(folder/"pins.json", pins)
    print("FROZEN", step, spec["commit"], spec["manifest"], "jobs", len(pins))


def send(folder, remote, spec, action):
    pins = read(folder/"pins.json")
    require(set(pins) == set(spec["jobs"]) and all(re.fullmatch(HEX, h) for h in pins.values()))
    args = " ".join(k+"="+p for k, p in pins.items())
    result = ssh(remote+ENGINE+" "+action+" "+spec["manifest"]+" "+args)
    if action == "test":
        require(result.splitlines() == [k+" REQUEST_OK" for k in sorted(pins)])
        write(folder/"tested.json", pins)
        print("REQUESTS_OK", len(pins))
    else:
        ids = dict(s.split() for s in result.splitlines())
        require(set(ids) == set(pins) and all(n.isdigit() for n in ids.values()))
        require(len(set(ids.values())) == len(pins))
        write(folder/"ids.json", ids)
        print("SUBMITTED", ids)


def poll(folder, remote, spec):
    ids = read(folder/"ids.json")
    require(set(ids) == set(spec["jobs"]) and all(n.isdigit() for n in ids.values()))
    latest = folder/"status.json"
    jobs = read(latest) if latest.exists() else {}
    pending = {n: k for k, n in ids.items() if jobs.get(k, {}).get("state") not in FINAL}
    if pending:
        lines = ssh(remote+"for i in "+" ".join(pending)+
                    "; do scontrol show job -o $i 2>/dev/null || true; done")
        for line in lines.splitlines():
            fields = dict(kv.split("=", 1) for kv in line.split() if "=" in kv)
            if fields.get("JobId") not in pending:
                continue
            n = fields["JobId"]
            label = pending[n]
            require(fields["WorkDir"] == PARENT+"/"+folder.name and fields["JobName"] == "so3_"+label)
            jobs[label] = dict(id=int(n), state=fields["JobState"], reason=fields["Reason"],
                               node=fields["NodeList"], elapsed=fields["RunTime"],
                               start=fields["StartTime"], end=fields["EndTime"],
                               exit_code=fields["ExitCode"], cpus=fields["NumCPUs"],
                               cpus_per_task=fields["CPUs/Task"], partition=fields["Partition"])
        tmp = folder/"latest.tmp"
        tmp.write_text(json.dumps(jobs, indent=2)+"\n", encoding="utf8")
        tmp.replace(latest)
    return jobs


def monitor(folder, remote, spec, wait):
    prev = {}
    while True:
        jobs = poll(folder, remote, spec)
        for k, v in jobs.items():
            state = v["state"]
            if prev.get(k) != state:
                print(k, v["id"], state, v["reason"], v["node"], v["elapsed"], flush=True)
            prev[k] = state
        if not wait or (len(jobs) == len(spec["jobs"]) and all(v["state"] in FINAL for v in jobs.values())):
            return
        time.sleep(12)


def check_tar(path, record, manifest):
    with tarfile.open(path, "r:") as ar:
        names = {"manifest.json", "submitted.ids", "tested.json"}
        for label in record["jobs"]:
            names.update("scratch/so3_blind/"+label+"/"+p for p in
                         ("freeze.json", "receipt.json", "sealed.bin", "VERIFIED"))
        members = ar.getmembers()
        require(len(members) == len(names) and {m.name for m in members} == names)
        require(all(m.isfile() and m.size < 500_000_000 for m in members))

        def block(k):
            with ar.extractfile(k) as f:
                return f.read()

        require(sha(block("manifest.json")) == record["manifest"])
        require(json.loads(block("manifest.json")) == manifest)
        require(sorted(s.split() for s in block("submitted.ids").decode("ascii").splitlines()) ==
                sorted([k, str(v["id"])] for k, v in record["jobs"].items()))
        require(json.loads(block("tested.json")) == {k: v["freeze"] for k, v in record["jobs"].items()})
        for k, v in record["jobs"].items():
            base = "scratch/so3_blind/"+k+"/"
            lock = block(base+"freeze.json")
            rec = block(base+"receipt.json")
            require(v["freeze"] == sha(lock) and v["receipt"] == sha(rec))
            require(block(base+"VERIFIED") == (v["receipt"]+"\n").encode())
            require(json.loads(rec) == dict(status="SEALED", freeze=v["freeze"],
                                           artifact=sha(block(base+"sealed.bin"))))
            meta = json.loads(lock)
            require(meta["label"] == k and meta["commit"] == record["commit"] and
                    meta["manifest"] == record["manifest"] and meta["job"] == manifest["jobs"][k])
            for key in ("python", "packages"):
                require(record.setdefault(key, meta[key]) == meta[key])
    require(sha(path.read_bytes()) == record["archive"])


def collect(folder, remote, spec, manifest):
    jobs = poll(folder, remote, spec)
    pins = read(folder/"pins.json")
    require(set(jobs) == set(pins) and all(j["state"] == "COMPLETED" and
            j["exit_code"] == "0:0" and j["cpus_per_task"] == "1" for j in jobs.values()))
    dest = PARENT+"/"+folder.name
    recs = ssh(remote+"for lab in "+" ".join(jobs)+"; do echo $lab $(sha256sum "
               "scratch/so3_blind/$lab/receipt.json | cut -d' ' -f1); done")
    receipts = dict(s.split() for s in recs.splitlines())
    require(set(receipts) == set(jobs) and all(re.fullmatch(HEX, h) for h in receipts.values()))
    receipt_file = folder/"receipts.json"
    if not receipt_file.exists():
        write(receipt_file, receipts)
    require(receipts == read(receipt_file))
    check, names = [], ["manifest.json", "submitted.ids", "tested.json"]
    for k, h in receipts.items():
        jobs[k].update(freeze=pins[k], receipt=h)
        names.extend("scratch/so3_blind/"+k+"/"+p for p in
                     ("freeze.json", "receipt.json", "sealed.bin", "VERIFIED"))
        require(re.fullmatch(r"[a-zA-Z0-9.-]+", jobs[k]["node"]))
        check.append("timeout 60s nice -n 19 "+ENGINE+" verify "+spec["manifest"]+" "+k+" "+h+" "+str(jobs[k]["id"])+" "+jobs[k]["node"])
    out = ssh(remote+"ulimit -c 0; ulimit -v 1572864; "+"; ".join(check))
    require(out.splitlines() == ["VERIFIED "+k for k in receipts])
    arc = ssh(remote+"if ! test -f sealed.tar; then set -C; tar -cf - "+" ".join(names)+
              " > sealed.tar; fi; sha256sum sealed.tar").split()[0]
    require(re.fullmatch(HEX, arc))
    local = folder/"sealed.tar"
    if not local.exists():
        run(["scp", *SSH, TARGET+":"+dest+"/sealed.tar", str(local)])
    record = dict(spec, jobs=jobs, timezone="Asia/Shanghai", cluster=TARGET, directory=dest, archive=arc)
    check_tar(local, record, manifest)
    write(HERE/"records"/(folder.name+".json"), record)
    print("VERIFIED", len(jobs), "CIPHERTEXT", arc, flush=True)


def main(action, step):
    require(re.fullmatch("[a-z][a-z0-9_]{0,30}", step))
    folder = SCRATCH/step
    if action == "prepare":
        return prepare(step, folder)
    remote = "cd "+PARENT+"/"+step+"; "
    spec = read(folder/"source.json")
    manifest = read(folder/"manifest.json")
    require(spec["stage"] == step and sha((folder/"manifest.json").read_bytes()) == spec["manifest"])
    require(all(re.fullmatch("[a-z][a-z0-9_]{0,30}", k) for k in spec["jobs"]))
    if action in ("test", "submit"):
        return send(folder, remote, spec, action)
    if action in ("status", "monitor"):
        return monitor(folder, remote, spec, action == "monitor")
    if action == "collect":
        (HERE/"records").mkdir(exist_ok=True)
        return collect(folder, remote, spec, manifest)
    if action == "verify":
        check_tar(folder/"sealed.tar", read(HERE/"records"/(step+".json")), manifest)
        print("ARCHIVE_OK", step)
    else:
        raise ValueError("unknown action")


if __name__ == "__main__":
    main(*sys.argv[1:])
