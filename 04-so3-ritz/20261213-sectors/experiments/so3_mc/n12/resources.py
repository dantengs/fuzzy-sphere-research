"""Read only authenticated runtime counters from measured N12 jobs, no estimates."""
from pathlib import Path
import json
from hashlib import sha256
import re
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B, without optimization")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dispatch as cluster


REMOTE = r"""
import io, json, pathlib, sys, zipfile
from hashlib import sha256
if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
    raise RuntimeError("unsafe remote interpreter")
root = pathlib.Path.cwd()
assert root.resolve() == pathlib.Path(record["directory"])
manifest = (root/"manifest.json").read_bytes()
assert sha256(manifest).hexdigest() == record["manifest"]
doc = json.loads(manifest)
for p,h in doc["supervisor"].items():
    assert sha256((root/p).read_bytes()).hexdigest() == h
sys.path.insert(0, str(root/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(record["manifest"]) == doc
assert doc["commit"] == record["commit"] and set(doc["jobs"]) == set(record["jobs"])
table = {}
for name, info in record["jobs"].items():
    folder = engine.STORE / name
    job = doc["jobs"][name]
    assert info["state"] == "COMPLETED" and info["exit_code"] == "0:0"
    assert engine.freeze(doc, record["manifest"], name) == (folder/"freeze.json").read_bytes()
    archive = engine.payload(folder, info["receipt"], info["freeze"])
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        assert z.namelist().count("runtime.json") == 1
        raw = z.read("runtime.json")
    del archive
    r = json.loads(raw)
    assert r["job"] == str(info["id"]) and r["returncode"] == 0 and r["threads"] == 1
    assert r["node"].split(".")[0] == info["node"].split(".")[0]
    assert r["task"] == sha256(engine.task_bytes(name, job)).hexdigest()
    assert r["freeze"] == info["freeze"]
    m = r["metrics"]
    libs = sorted((x["internal_api"], x["version"], x["hash"], x["num_threads"])
                  for x in m["blas"] if x["user_api"] == "blas")
    assert libs and all(x[3] == 1 for x in libs)
    assert m["numba_threads"] == 1
    table[name] = dict(slurm=info["id"], node=info["node"], elapsed=info["elapsed"],
                       runtime_hash=sha256(raw).hexdigest(), peak_kib=m["peak_kib"],
                       cpu_model=m["cpu"], u_sec=m["user_seconds"], s_sec=m["system_seconds"],
                       blas=libs, numba_threads=1)
print(json.dumps(table, allow_nan=False))
"""


def metrics(stage):
    assert stage in {"direct1","direct_review1","controls_direct2","controls_direct_review2"}
    record = cluster.read(HERE/"records"/(stage+".json"))
    base = record["directory"]
    assert base == cluster.PARENT+"/"+stage and re.fullmatch(r"/nfs/work/researcher/[A-Za-z0-9_./]+",base)
    manifest = (cluster.SCRATCH/stage/"manifest.json").read_bytes()
    cluster.require(sha256(manifest).hexdigest() == record["manifest"])
    jobs = json.loads(manifest)["jobs"]
    cluster.require(set(jobs) == set(record["jobs"]))
    command = ("set -eu; umask 077; cd "+base+"; ulimit -c 0; ulimit -v 1572864; "
               "timeout 45s nice -n 19 /usr/bin/python3 -I -B -S -")
    proc = subprocess.run(["ssh", *cluster.SSH, cluster.TARGET, command], cwd=cluster.ROOT,
                          input=("record = "+repr(record)+"\n"+REMOTE).encode(),
                          stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, timeout=60)
    assert proc.returncode == 0
    table = json.loads(proc.stdout)
    assert set(table) == set(record["jobs"])
    for name, row in table.items():
        orig = record["jobs"][name]
        assert set(row) == {"slurm","node","elapsed","runtime_hash","peak_kib","cpu_model",
                            "u_sec","s_sec","blas","numba_threads"}
        assert row["slurm"] == orig["id"] and row["node"] == orig["node"]
        assert row["elapsed"] == orig["elapsed"] and row["numba_threads"] == 1
        assert re.fullmatch(cluster.HEX, row["runtime_hash"])
        limit_gib = jobs[name]["mem_gib"]
        cluster.require(type(limit_gib) is int and limit_gib == (6 if stage == "direct_review1" else 4))
        cluster.require(type(row["peak_kib"]) is int and 0 < row["peak_kib"] <= limit_gib*1024**2)
        assert row["u_sec"] >= 0 and row["s_sec"] >= 0
        assert row["blas"] and all(n == 1 and re.fullmatch(cluster.HEX,h)
                                   for _, _, h, n in row["blas"])
    return table


def paired(production, review):
    assert set(production) == set(review)
    for k in production:
        for field in ("node", "cpu_model", "numba_threads", "blas"):
            assert production[k][field] == review[k][field]


def main(dest):
    values = {s: metrics(s) for s in ("controls_direct2", "controls_direct_review2",
                                      "direct1", "direct_review1")}
    paired(values["controls_direct2"], values["controls_direct_review2"])
    paired(values["direct1"], values["direct_review1"])
    if dest.exists():
        assert cluster.read(dest) == values
    else:
        cluster.write(dest, values)


if __name__ == "__main__":
    try:
        main(HERE/"resources.json")
    except BaseException:
        sys.exit("RESOURCE VERIFICATION BLOCKED")
    print("RUNTIME RECORDS VERIFIED")
