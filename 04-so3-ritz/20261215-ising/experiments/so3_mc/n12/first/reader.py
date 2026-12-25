"""Compare the two sealed N12 trial-space calculations for the user only."""
import csv
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import zipfile

if not (__debug__ and sys.dont_write_bytecode and sys.flags.isolated):
    raise RuntimeError("use python -I -B")

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from first.bundle import d, git, PARENT, SCRATCH, require
from first.check_table import verify
from delivery import authorization

CHANNELS = {
    "vac2":"真空 2列","J2":"J 2列","phi2":"φ 2列","S2":"S 两根差",
    "T1":"T 1列","vac1":"真空 1列","J1":"J 1列","phi1":"φ 1列"}
STATUS = {"MISSING":"缺根","UNRESOLVED":"未分辨","TRIAL_ONLY":"试探空间内通过"}

REMOTE = r"""
import io,json,sys,zipfile
from pathlib import Path
from hashlib import sha256
def sha(b):
    return sha256(b).hexdigest()
assert __debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode
root = Path.cwd()
assert root.resolve() == Path(rec["directory"]) and root.name == "first_large1"
raw = (root/"manifest.json").read_bytes()
assert sha(raw) == rec["manifest"]
doc = json.loads(raw)
assert doc["commit"] == rec["commit"] and set(doc["jobs"]) == {"first12"}
job = doc["jobs"]["first12"]
assert job["entry"] == "first_sum" and job["scope"]=="solver" and not job["inputs"]
for p,h in doc["supervisor"].items():
    assert sha((root/p).read_bytes()) == h
sys.path.insert(0,str(root/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(rec["manifest"]) == doc
info = rec["jobs"]["first12"]
assert info["state"]=="COMPLETED" and info["exit_code"]=="0:0"
folder = engine.STORE/"first12"
assert engine.freeze(doc,rec["manifest"],"first12") == (folder/"freeze.json").read_bytes()
payload = engine.payload(folder,info["receipt"],info["freeze"])
with zipfile.ZipFile(io.BytesIO(payload)) as z:
    engine.validate_outputs(z,job["expect"],str(info["id"]),info["node"],
                            info["freeze"],sha(engine.task_bytes("first12",job)))
    summary = z.read("data/summary.json")
    assert sha(summary) == pin and json.loads(summary)["n"] == 12
    sys.stdout.buffer.write(summary)
"""


def pinned(path):
    data = path.read_bytes()
    key = path.relative_to(d.ROOT).as_posix()
    require(data == git("cat-file","blob","HEAD:"+key))
    return data


def source():
    rec = json.loads(pinned(HERE/"records"/"first_large1.json"))
    proof = json.loads(pinned(HERE/"proofs"/"large.json"))
    require(rec["directory"] == PARENT+"/first_large1" and proof["verified"] is True)
    require(set(proof["pairs"]) == {"first12"})
    require(d.sha(pinned(HERE/"proof.py")) == proof["verifier"])
    for name,h in proof["records"].items():
        require(d.sha(pinned(HERE/"records"/(name+".json"))) == h)
    for name,h in proof["numerical_sources"].items():
        require(d.sha(pinned(d.ROOT/name)) == h)
    require(d.run([sys.executable,"-I","-B",str(HERE/"offline.py"),"all"])=="FIRST ARCHIVE VERIFIED 6 JOBS")
    require(d.run([sys.executable,"-I","-B",str(HERE/"proof.py"),"large"])=="FIRST-LAYER EVIDENCE VERIFIED")
    guard = proof["pairs"]["first12"]
    require(guard["source"]["receipt"] == rec["jobs"]["first12"]["receipt"])
    recipe = "rec="+repr(rec)+"\npin="+repr(guard["summary"])+"\n"+REMOTE
    command = ("set -eu; umask 077; cd "+PARENT+"/first_large1"+
               "; ulimit -c 0; ulimit -v 1572864; timeout 45s nice -n 19 /usr/bin/python3 -I -B -S -")
    r = subprocess.run(["ssh",*d.SSH,d.TARGET,command],cwd=d.ROOT,input=recipe.encode(),
                       capture_output=True,check=True,timeout=60)
    require(d.sha(r.stdout)==guard["summary"])
    first = json.loads(r.stdout)
    require(first["raw_sha256"]==guard["raw"])
    return first,guard


def decimal(x):
    if x is None:
        return "—"
    require(type(x) is float and math.isfinite(x))
    return format(x,".9g") if x else "0"


def tabulate(first,direct):
    lines = [
        "# N=12 试探空间能量的交叉核对",
        "",
        "g = 1，能量单位为 V₀。真空行给出能量，其他行给出相对同列数真空的差。"
        "S 是标量空间的有序根间距。通道名只标明试探态，不能据此认定物理激发。",
        "",
        "| 通道 | 确定性求和 | A | A 检查 | B | B 检查 | 联合检查 |",
        "|---|---:|---:|---|---:|---|---|"]
    buf = io.StringIO(newline="")
    w = csv.writer(buf)
    w.writerow("key deterministic a a_se a_status a_flags b b_se b_status b_flags joint joint_flags".split())
    for key,label in CHANNELS.items():
        if key.startswith("vac"):
            values = first["roots"][key]
            ref = values[0] if values else None
        else:
            ref = first["offsets"][key]
        row = direct["estimates"][key]
        exact = [key,ref]
        pretty = [label,decimal(ref)]
        for job in ("dmain","drep"):
            p = row[job]
            absent = p["status"] == "MISSING"
            x,se = (None,None) if absent else (p["value"],p["se"])
            exact.extend([x,se,p["status"],"|".join(p["flags"])])
            cell = decimal(x)
            if not absent and row["sampled"]:
                cell += " ± "+decimal(se)
            pretty.extend([cell,STATUS[p["status"]]])
        w.writerow(exact+[row["status"],"|".join(row["flags"])])
        lines.append("| "+" | ".join(pretty+[STATUS[row["status"]]])+" |")
    lines.extend([
        "",
        "- 确定性求和保留全部相容右行，只枚举有贡献的左行。它只消除当前列数下的抽样误差，"
        "仍有浮点误差、试探空间截断和有限尺寸误差。没有计算高阶残差。",
        "- A、B 为原蒙卡的两次独立抽样，± 表示一个整群删一标准误。保留原始状态，"
        "不会用确定性结果替换缺根或修改标记。横杠表示没有该估计。",
        "- 末三行来自确定性核心，A 与 B 的一致性不提供独立统计证据。"
        "请配合原报告查看秩、符号、贡献集中度与残差，避免把试探空间内通过当成谱学认证。",
        "",
        "[下载逐项原始精度和全部检查标记](comparison.csv)",""])
    csv_data = buf.getvalue().encode("utf-8-sig")
    md = "\n".join(lines).encode("utf8")
    require(verify(first,direct,csv_data,md) is True)
    return {"comparison.csv":csv_data,"comparison.md":md}


def publish(ticket):
    require(re.fullmatch(r"n12_first[1-9][0-9]*",ticket))
    guard = authorization()
    record = json.loads(pinned(HERE.parent/"delivery_record.json"))
    require(record["verified"] is True and re.fullmatch("n12_[a-z0-9_]+",record["ticket"]))
    require(record["lock"]==d.sha(pinned(HERE.parent/"publication.json")))
    scripts = {p:d.sha(pinned(HERE/p)) for p in ("reader.py","check_table.py","bundle.py","proof.py","offline.py")}
    origin = d.SCRATCH/"delivery"/record["ticket"]
    require(origin.resolve()==origin)
    supplied = {}
    require(set(record["files"]) == set(("index.html signals.pdf signals.json overview.png amplitudes.png "
                "variational.png slopes.csv amplitudes.csv variational.csv residuals.csv screens.csv "
                "provenance.json checksums.json").split()))
    for name,pin in record["files"].items():
        require((origin/name).resolve()==origin/name)
        b = (origin/name).read_bytes()
        require(d.sha(b)==pin)
        supplied["mc/"+name] = b
    direct = json.loads(supplied["mc/signals.json"])["direct"]
    require(d.sha(json.dumps(direct,sort_keys=True,allow_nan=False).encode())==guard["direct"]["display_sha256"])
    first,proof = source()
    tables = tabulate(first,direct)
    where = SCRATCH/"reader"
    private = where/(".pending_"+ticket)
    final = where/ticket
    log = HERE/"reader_record.json"
    require(not log.exists() and not private.exists() and not final.exists())
    require(where.resolve()==where and where.is_relative_to(d.ROOT))
    where.mkdir(exist_ok=True,mode=0o700)
    private.mkdir(mode=0o700)
    try:
        for name,data in tables.items():
            (private/name).write_bytes(data)
        meta = dict(first=proof,mc=record["display_manifest"],scripts=scripts,
                    tables={n:d.sha(data) for n,data in tables.items()})
        d.write(private/"sources.json",meta)
        contents = {**supplied,**tables,"sources.json":(private/"sources.json").read_bytes()}
        archive = private/"n12_comparison.zip"
        with zipfile.ZipFile(archive,"x",compression=zipfile.ZIP_DEFLATED) as z:
            for n,b in contents.items():
                z.writestr(n,b)
        with zipfile.ZipFile(archive) as z:
            require(z.testzip() is None and z.namelist()==list(contents))
            require(all(z.read(n)==b for n,b in contents.items()))
            require(verify(first,direct,z.read("comparison.csv"),z.read("comparison.md")) is True)
        require(all((private/n).read_bytes()==b for n,b in tables.items()))
        receipt = dict(ticket=ticket,verified=True,metadata=meta,
                       files={p.name:d.sha(p.read_bytes()) for p in private.iterdir()})
        private.rename(final)
        d.write(log,receipt)
    except BaseException:
        if private.exists():
            (private/"QUARANTINED").touch(exist_ok=True)
        raise


if __name__ == "__main__":
    try:
        require(len(sys.argv)==3 and sys.argv[1]=="--final12")
        publish(sys.argv[2])
    except BaseException:
        sys.exit("COMPARISON BLOCKED")
    print("VERIFIED N12 COMPARISON PACKAGE")
