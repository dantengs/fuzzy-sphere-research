"""Replay the approved predecessor via one Slurm step, never on the login node."""
from pathlib import Path
import json
import subprocess
import sys

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"filtered"
sys.path[:0] = [str(OLD),str(HERE)]
import check_order as f
from large import command


def check():
    tag = "fl_check1"
    assert f.HERE == OLD and f.d.PARENT == f.PARENT and f.d.HERE == OLD
    f.check(tag,live=False)
    settings = f.d.read(OLD/"plan.json")["stages"][tag]
    primary,fixed = f.offline(settings["source"])
    review,other = f.offline(tag)
    assert fixed == other
    ids = [job["id"] for rec in (primary,review) for job in rec["jobs"].values()]
    assert len(set(ids)) == len(ids)
    proof = f.d.read(OLD/"proofs"/(tag+".json"))
    label, = settings["jobs"]
    cases = settings["jobs"][label]["cases"]
    args = dict(primary=primary,review=review,legacy={},cases=cases,
                checks=cases["checks"],publish=False,wanted={})
    ordered = dict(label=label,expected=proof["jobs"][label]["sha256"],
                   sizes=cases["sizes"],calibration=proof["calibration"])

    def bind(settings):
        return "".join(k+"="+repr(v)+"\n" for k,v in settings.items())

    code = ("import os\nassert os.environ['SLURM_CPUS_PER_TASK']=='1'\n"
            +bind(args)+f.REMOTE+"\n"+bind(ordered)+f.CHECK)
    run = subprocess.run(["ssh",*f.d.SSH,f.d.TARGET,command(review["directory"])],
                         input=code.encode(),capture_output=True,cwd=f.ROOT,check=True)
    packet,status = run.stdout.splitlines()
    assert status == b"ORDERED VERIFIED"
    report = json.loads(packet)
    assert set(report)=={"jobs","calibration","verified"} and report["verified"] is True
    assert set(report["jobs"]) == set(primary["jobs"]) | set(review["jobs"])
    for name,job in {**primary["jobs"],**review["jobs"]}.items():
        obj=report["jobs"][name]
        assert obj["receipt"]==job["receipt"]
        assert 0<obj["peak_kib"]<=12*1024**2 and 0<=obj["cpu_seconds"]<3800
    report.update(stage=tag,sources=fixed,records={
        r["stage"]:f.digest((OLD/"records"/(r["stage"]+".json")).read_bytes())
        for r in (primary,review)})
    assert report == proof
    print("ORDER REPLAY VERIFIED",tag)


if __name__=="__main__":
    try:
        check()
    except BaseException:
        sys.exit("EXTENSION PREDECESSOR BLOCKED")
