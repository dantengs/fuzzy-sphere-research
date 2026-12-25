"""Read only the named public receipts. No imports from any DMRG repository."""
import csv
from datetime import datetime
from hashlib import sha256
import json
from math import isclose
from pathlib import Path

import io
import subprocess
import tarfile
import tempfile

MAIN = Path(__file__).resolve().parents[2]
PUB = MAIN / "results_cluster"
# Preserve the exact states used in the original experiments, independent of moving branches.
SOURCES = {
    "split-roots": ("21060b05ecf58fd194a2d88985425a021341b7ae", ("split_roots", "env_reuse")),
    "spin5-t": ("8db7ff3abfe1dd49e7ad35083ad0bfd90ef7f7f0", ("spin5_t",)),
    "spin5-j": ("770c94798879f6142c9d5fd0871b0e877bc44dd2", ("spin5_j",)),
}


def unpack(dest):
    base = Path("v0.4.0/results_cluster")
    for tag, (commit, folders) in SOURCES.items():
        wanted = [(base / f).as_posix() for f in folders]
        try:
            data = subprocess.check_output(
                ["git", "-C", str(MAIN.parent), "archive", "--format=tar", commit, "--", *wanted])
        except subprocess.CalledProcessError as ex:
            raise RuntimeError(f"Check archive/20261223/{tag} and fetch the archive tags") from ex
        with tarfile.open(fileobj=io.BytesIO(data)) as tf:
            for member in tf:
                if member.isdir():
                    continue
                rel = Path(member.name).relative_to(base)
                out = (dest / rel).resolve()
                need(member.isfile() and rel.parts[0] in folders and out.is_relative_to(dest)
                     and not out.exists(), member.name)
                out.parent.mkdir(parents=True, exist_ok=True)
                out.write_bytes(tf.extractfile(member).read())


def need(ok, what):
    if not ok:
        raise ValueError(what)


def read(path):
    return json.loads(path.read_bytes())


def table(path):
    return list(csv.DictReader(path.read_text(encoding="utf-8-sig").splitlines()))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def receipts(base):
    seen = set()
    for line in (base / "receipts.sha256").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        target = (base / name).resolve()
        need(target.is_relative_to(base.resolve()) and target not in seen and digest(target) == expected, name)
        seen.add(target)
    return len(seen)


def split(SPLIT):
    bounds = []
    for stage, job, modes in (("s1",44646,("pair","vacuum","S")), ("s2",44658,("pair","percut"))):
        base = SPLIT / stage
        path = base / f"split-{job}-16"
        stat = dict(s.split("=",1) for s in (base/f"logs/{job}.final").read_text().split() if "=" in s)
        need(stat["JobState"] == "COMPLETED" and stat["ExitCode"] == "0:0" and stat["CPUs/Task"]=="16", job)
        need(stat["NodeList"]=="example-node-384-0", job)
        bounds.append([datetime.fromisoformat(stat[k]) for k in ("StartTime","EndTime")])
        timing, obs = {}, {}
        for mode in modes:
            d = path / mode
            cfg, val, clock = [read(d/f"{k}.json") for k in ("config","result","cost")]
            nr = 1 if mode in ("vacuum","S") else 2
            need((cfg["N"],cfg["g"],cfg["cap"],cfg["native_roots"],cfg["threads"],cfg["seed"]) ==
                 (10,1.050370622536859,3000,nr,16,1300702), mode)
            need({m[0] for m in val["affinity"] if len(m)==1}==set(cfg["cpus"]), mode)
            hist = []
            for n in range(1,9):
                g = d/f"checkpoints/generation_{n:08}"
                p = g/"manifest.json"
                rec = read(p)
                need(digest(p)==(g/"COMPLETE").read_text().strip() and rec["identity"]==cfg and
                     rec["history"][:-1]==hist and rec["rev"]==bool(n%2),p)
                hist = rec["history"]
                need([r["k"] for r in hist[-1]["records"]]==list(range(1,10))[::1 if n%2 else -1],p)
            cuts = [r for s in hist for r in s["records"]]
            need(all(len(r["residual"])==nr and max(r["residual"])<=1e-9 for r in cuts), mode)
            for i, r in enumerate(val["readouts"],1):
                need(i*2==r["step"] and max(r["norm_error"], r["overlap"])<1e-9 and
                     max(abs(e+8*l-a) for e,l,a in zip(r["energy"],r["L2"],hist[2*i-1]["aux"]))<1e-8,mode)
            need(len(val["readouts"])==4, mode)
            stats = [clock["wall_s"],clock["cpu_s"],val["init_s"],sum(r["measure_s"] for r in val["readouts"]),
                     sum(r["env"] for r in cuts),sum(r["solve"] for r in cuts),sum(r["napply"] for r in cuts)]
            timing[mode] = stats
            obs[mode] = val["readouts"][-1]
            if mode=="S":
                print("S max |lagrange| on last sweep", max(abs(r["lagrange"]) for r in hist[-1]["records"]))
        rest = [sum(x) for x in zip(*(timing[k] for k in modes[1:]))]
        delta = {k:max(abs(x-y) for x,y in zip(obs["pair"][k],sum((obs[m][k] for m in modes[1:]),[])))
                 for k in ("energy","slope","L2")}
        print(job, "pair / variant [wall,cpu,init,measure,environment,solve,actions]",
              *[[round(i,4) for i in row] for row in (timing["pair"],rest)],delta)
    print("split jobs same-node overlap s", (min(b[1] for b in bounds)-max(b[0] for b in bounds)).total_seconds())
    rec = read(SPLIT/"s3/split-44697-1/result.json")[-1]
    need((rec["n"],rec["M"],rec["steps"])==(10,3000,8), "overlap identity")
    for file,h in rec["manifests"].items():
        p = (SPLIT/"s3"/file).resolve()
        need(p.is_relative_to(SPLIT.resolve()) and digest(p)==h, file)
    for k,m in rec["overlap"].items():
        print("overlap",k,min(abs(m[i][i]) for i in range(2)),max(abs(m[i][1-i]) for i in range(2)))


def environment(ENV):
    for stage,job,modes in (("a6",44376,("batch","linked")), ("a9",44420,("linked","local"))):
        folder = ENV/"env_reuse"/stage
        text = (folder/f"logs/env-{job}.out").read_text(encoding="utf-8")
        prev = None
        for m in modes:
            d = folder/f"N10-{job}-{m}"
            r = read(d/"solve.json")
            checks = read(d/"verify.json")["physics"]["checks"]
            need(r["trial"]["experiment"]==m and r["trial"]["initial_generation"]==4 and
                 r["trial"]["config"]["g"]==.9437 and r["pair"]["worst_local"]<=1e-9,m)
            wall, = [sum(map(float,line.split()[2:])) for line in text.splitlines() if line.startswith("WALL "+m+" ")]
            err = max(abs(a[k]-b[k]) for a,b in zip(checks,prev or checks) for k in a)
            print("environment",job,m,"sweeps, wall, max observable difference",
                  sum(s["elapsed"] for s in r["detail"]),wall,err)
            prev = checks


def jt(J, T):
    jval, tval = {}, {}
    for job in (44672,44671,44702):
        d = J/f"runs/{job}"
        r,c = read(d/"solve.json"),read(d/"check.json")
        need(r["identity"]==c["identity"] and c["identity"]["g"]==.9437,job)
        p = d/"checkpoints/generation_00000001/manifest.json"
        need(read(p)["identity"]==r["identity"] and digest(p)==(p.parent/"COMPLETE").read_text().strip(),job)
        q = c["measured"]
        need(abs(q["H"]-r["history"][-1]["physical"])<1e-7,job)
        need(abs(q["H"]-16.565310379798593)<=2e-4 and abs(q["L2"]-2)<=2e-3 and abs(q["C2"]-3)<=2e-4,job)
        hist = r["history"]
        need(hist[-1]["cap"]==hist[-2]["cap"] and hist[-1]["last_sweep"]%2==1,job)
        if job!=44672:
            cuts = [r for s in hist for r in s["records"]]
            mid = [r for r in cuts if r["k"]==5]
            need([r for r in cuts if r["expansion"]]==(mid[1:] if job==44702 else []),job)
            print("J center env, local solve / all env, local solve",job,
                  *[sum(r[k] for r in rows) for rows in (mid,cuts) for k in ("env","solve")])
        by_step={s["last_sweep"]:s for s in hist}
        print("J same-direction drift",job,hist[-1]["physical"]-by_step[hist[-1]["last_sweep"]-2]["physical"])
        jval[job]=q["H"]
        print("J",job,"solve+save, timed, max GiB, residual",r["with_checkpoint_s"],
              r["with_checkpoint_s"]+q["total_s"],max(r["with_checkpoint_kib"],q["total_kib"])/2**20,q["H_residual"])
    for version in (1,2):
        times = []
        for tag,job,src in (("ab",44704,"repeat-01/ab"),("spin",44705,"repeat-01/spin")):
            old=44693
            if version==1:
                job,old,src=(44691,44655,"trial-03") if tag=="ab" else (44692,44670,"trial-04")
            d = T/f"checks-0{version}"
            run = read(T/src/f"trial-{old}/result.json")
            c = read(d/f"trial-{job}/check.json")
            need(c["round"]==run["rows"][-1] and c["source"]==src and run["identity"]["g"]==.9437,job)
            q = c["measured"]
            need(max(abs(c["round"][k]-v) for k,v in (("E",q["H"]),("slope",-q["P"]),("L2",q["L2"]),("C2",q["C2"])))<1e-8,job)
            need(abs(q["H"]-18.189263577010202)<=2e-4 and abs(q["L2"]-6)<=2e-3 and abs(q["C2"])<=2e-4,job)
            a,b=read(T/src/f"logs/{old}-solve.json"),read(d/f"logs/{job}-check.json")
            need(a["cores"]==32 and b["cores"]==16 and a["returncode"]==b["returncode"]==0, job)
            times.append((a["elapsed"],a["elapsed"]+b["elapsed"]))
            print("T",job,"solve, timed, max GiB, residual",*times[-1],max(a["peak_kib"],b["peak_kib"])/2**20,q["H_residual"])
            if version==2:
                tval[job]=q["H"]
                if tag=="spin":
                    print("T environment, sweep",*[sum(r[k] for r in run["rows"]) for k in ("env","dmrg_s")])
        print("T speedup solve / with check",*[a/b for a,b in zip(*times)])
    return jval,tval


def scaling(jval,tval):
    rows = {r["state"]:r for r in table(PUB/"n10_jt/levels.csv")}
    need(all(float(r["g"])==.9437 and int(r["N"])==10 for r in rows.values()),"same g only")
    q,s = [float(rows[k]["E_dmrg"]) for k in ("vacuum","S")]
    q0,s0,j0,t0 = [float(rows[k]["E_ed"]) for k in ("vacuum","S","J_mu","T_munu")]
    r0,ds0=2*(t0-q0)/(j0-q0)-3,2*(s0-q0)/(j0-q0)
    for jid,j in jval.items():
        for tid,t in tval.items():
            D=j-q
            F=q-3*j+2*t
            R=F/D
            ds=2*(s-q)/D
            terms=[(1+r0)*(q-q0)/D,-(3+r0)*(j-j0)/D,2*(t-t0)/D]
            need(isclose(sum(terms),R-r0,rel_tol=0,abs_tol=2e-14), "ratio normalization")
            print("diagnostic only",jid,tid,"R, R-Rref, sum_abs, DeltaS-DeltaSref",R,R-r0,sum(map(abs,terms)),ds-ds0)
    p = PUB/"calibration_n10/dmrg"
    cp=read(p/"confirmation.json")
    for file,h in cp["files"].items():
        path=(MAIN/"scripts/calibration" if file=="match.py" else p)/file
        need(path.resolve().is_relative_to(MAIN.resolve()) and digest(path)==h,file)
    need(cp["final"]["g"]==read(p/"proposal.json")["root"],"wrong root")
    for key in ("final","early","pretail","wider"):
        v=cp[key]
        q,j,t,s=[v["energy"][k] for k in ("vacuum","current","stress","S")]
        need(max(abs((q-3*j+2*t)/(j-q)-v["R"]),abs(2*(s-q)/(j-q)-v["Delta_S"]))<1e-12,key)
        print("calibration",key,v["g"],v["R"],v["Delta_S"])
    b=read(PUB/"fastg/raw/n10/b/report.json")
    ready = all(r["stable"] and r["drift"] is not None and r["sweeps"]>=4 and
                0<=r["drift"]<=r["budget"] for r in b["rows"])
    print("historical B accepted, pair drift, now stable",b["accepted"],b["rows"][0]["drift"],ready)
    jobs=table(PUB/"calibration_n10/jobs.csv")
    stages=table(PUB/"calibration_n10/stages.csv")
    for channel in ("current","stress","pair"):
        ids={r["job"] for r in jobs if r["name"] in {f"g10-{a}-{channel}" for a in ("lo","hi","confirm")}}
        need(len(ids)==3,channel)
        items=[r for r in stages if r["job"] in ids]
        print("three cold points, sum of worker seconds", channel,
              {k:round(sum(float(r["elapsed"]) for r in items if r["stage"].startswith(k)),3) for k in ("solve","verify","read")})


def regression_receipt():
    """Compare files to the public N=6 run, without a Git command or solver."""
    archive = MAIN.parent/"qa/n6/receipts/pre02-44713.tar.gz"
    need(digest(archive)=="ae3b5ce42e3803380c08b29e47d317af2eb07aca620a1d8c7eff2119a0c3ea6c","QA receipt")
    with tarfile.open(archive) as tf:
        def data(name):
            return tf.extractfile(name).read()
        rev=json.loads(data("revision.json"))
        need(rev["sha"]=="7d81baeb1df786645fdc7c6615828abc5cb3fdd8","wrong N6 base")
        checks=[s.split("  ",1) for s in data("staged.sha256").decode().splitlines() if "  v0." in s]
        need(len(checks)==rev["solver_files"]==49,"incomplete N6 source manifest")
        changed=[]
        for h,name in checks:
            path=(MAIN.parent/name).resolve()
            need(path.is_relative_to(MAIN.parent.resolve()),name)
            if not path.is_file() or h!=digest(path):
                changed.append(name)
        print("N6 pre02 solver sources",len(checks),"changed since 7d81bae",changed)
        ref=json.loads(data("qa/n6/reference.json"))["states"]
        diffs={k:0.0 for k in ("energy","slope","L2","C2")}
        for key,original in ref.items():
            run=json.loads(data(key+"/result.json"))
            end=run["rows"][-1]
            need(end["drift"] is not None and end["stable"] and original["g"]==end["g"],key)
            for k in diffs:
                need(len(end[k])==len(original[k]),key)
                diffs[k]=max(diffs[k],*(abs(a-b) for a,b in zip(end[k],original[k])))
        need(len(ref)==6 and max(diffs.values())<1e-8,"N6 benchmark")
        print("N6 pre02 maximum deviations",diffs)


def review(folder):
    unpack(folder)
    split_dir = folder / "split_roots"
    j, t = folder / "spin5_j", folder / "spin5_t"
    groups = [split_dir/k for k in ("s1", "s2", "s3")]
    groups += [folder/"env_reuse"/k for k in ("a6", "a9")] + [j]
    groups += [t/x for x in ("checks-01", "checks-02", "repeat-01", "support-01",
                              "trial-01", "trial-02", "trial-03", "trial-04")]
    count = sum(map(receipts, groups))
    need(count == 1289, "changed archive receipt count")
    print("verified receipt entries", count)
    split(split_dir)
    environment(folder)
    scaling(*jt(j, t))


if __name__ == "__main__":
    regression_receipt()
    with tempfile.TemporaryDirectory(prefix="dmrg-review-") as tmp:
        review(Path(tmp).resolve())
