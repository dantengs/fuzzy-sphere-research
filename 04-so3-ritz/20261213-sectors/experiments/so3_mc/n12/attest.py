"""Authenticate nonphysical proof fields. No numerical measurements leave the remote machine."""
from pathlib import Path
from hashlib import sha256
import json
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dispatch as d


# Each older stage is verified in its own immutable launcher environment.
# No solver or verifier runs here. Only the control receipts and verification
# metadata are read. The terminal reports are covered by a separate release.
REMOTE = r"""
import io, json, pathlib, sys, zipfile
from hashlib import sha256
def h(data):
    return sha256(data).hexdigest()

def pairs(items):
    obj = dict(items)
    assert len(obj) == len(items)
    return obj

root = pathlib.Path.cwd()
assert not sys.flags.optimize and sys.flags.isolated and sys.flags.no_site
assert root.resolve() == pathlib.Path(record["directory"])
doc = (root/"manifest.json").read_bytes()
assert h(doc) == record["manifest"]
doc = json.loads(doc)
assert doc["stage"] == record["stage"] and doc["commit"] == record["commit"]
for p, code in doc["supervisor"].items():
    assert h((root/p).read_bytes()) == code
sys.path.insert(0,str(root/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(record["manifest"]) == doc
assert set(doc["jobs"]) == set(record["jobs"])
out = {}
for label, job in doc["jobs"].items():
    info = record["jobs"][label]
    target = engine.STORE/label
    assert info["state"] == "COMPLETED" and info["exit_code"] == "0:0"
    assert engine.freeze(doc,record["manifest"],label) == (target/"freeze.json").read_bytes()
    data = engine.payload(target, info["receipt"], info["freeze"])
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        rt = json.loads(z.read("runtime.json"),object_pairs_hook=pairs)
        assert rt["job"] == str(info["id"]) and rt["returncode"] == 0
        assert rt["threads"] == 1 and rt["node"].split(".")[0] == info["node"]
        assert rt["freeze"] == info["freeze"]
        assert rt["task"] == h(engine.task_bytes(label,job))
        audit = z.read("data/audit.json")
        obj = json.loads(audit,object_pairs_hook=pairs)
        fields = dict(receipt=info["receipt"],audit=h(audit),runtime=h(z.read("runtime.json")))
        entry = job["entry"]
        if "raw.npz" in job["expect"]:
            raw = z.read("data/raw.npz")
            fields["raw"] = h(raw)
            with zipfile.ZipFile(io.BytesIO(raw)) as archive:
                files = archive.namelist()
                assert len(files) == len(set(files)) and files
                assert all(n.endswith(".npy") and "/" not in n for n in files)
                arr = {k:h(archive.read(k)) for k in sorted(files)}
                fields["arrays"] = len(files)
                fields["array_digest"] = h(json.dumps(arr,sort_keys=True).encode())
            del raw
        if entry == "control":
            assert obj["job"] == label and obj["passed"] is obj["complete"] is True
            assert all(c["passed"] is True for c in obj["checks"].values())
            assert len(obj["checks"]) == (45 if label=="cs12" else 57 if label.startswith("cs")
                                          else 37 if label=="cl12" else 15)
            fields["inventory"] = h(json.dumps(sorted(obj["checks"])).encode())
        elif entry == "direct_control":
            assert obj["label"] == label and obj["status"] == "COMPLETE"
            assert obj["raw"]["sha256"] == fields["raw"]
            assert not obj["nonfinite"] and not obj["failed_checks"]
            assert obj["moment_accepts_short_strata"] is False and obj["finished_all_stages"] is True
            fields["inventory"] = h(json.dumps(sorted(obj["checks"])).encode())
        elif entry in ("direct_fixture","join_fixture"):
            assert obj["label"] == label and obj["status"] == "COMPLETE"
            assert obj["physical_data"] is obj["production_replay"] is False
            assert obj["synthetic_only"] is True and obj["raw_sha256"] == fields["raw"]
            if entry == "join_fixture":
                assert sorted(arr) == ["rejected.npy","routing.npy","signed.npy","states.npy"]
                assert len(obj["paths"]) == len(set(obj["paths"])) == 125
                fields["array_sha256"] = arr
            else:
                assert len(obj["checks"]) == 51
        else:
            assert set(job["inputs"]) == {label}
            original = parents[label]
            assert job["inputs"][label]["receipt"] == original["receipt"]
            fields["parent"] = original["receipt"]
            if entry in ("check_control","check_direct_control"):
                assert obj.get("job",obj.get("label")) == label
                assert obj["status"] == ("verified" if entry=="check_control" else "VERIFIED")
                assert obj["raw_sha256"] == original["raw"]
                assert obj["report_sha256"] == original["audit"]
                assert h(json.dumps(sorted(obj["checks"])).encode()) == original["inventory"]
            elif entry in ("sector_independent","boundary_independent"):
                assert obj["job"] == label and obj["complete"] is obj["passed"] is True
                assert obj["stage"] == "finished"
                if entry == "sector_independent":
                    assert obj["report_consistent"] and obj["operands_passed"] and obj["guards_passed"]
                    assert len(obj["operands"]) == obj["expected_fields"] == original["arrays"]
                else:
                    assert obj["reconstructed_arrays"] == original["arrays"]
                    assert obj["sha256"] == {"audit.json":original["audit"],"raw.npz":original["raw"]}
                    assert obj["failures"] == []
            elif entry in ("check_fixture","check_join_fixture"):
                assert obj["label"] == label and obj["status"] == "PASS"
                assert obj["physical_data"] is False and obj["synthetic_only"] is True
                assert obj["checker_sha256"] == job["files"]["experiments/so3_mc/n12/"+entry+".py"]
                assert obj["fixture_audit_sha256"] == original["audit"]
                assert obj["fixture_raw_sha256"] == original["raw"]
                if entry == "check_fixture":
                    assert obj["checks_recomputed"] == 51 and obj["arrays_verified"] == original["arrays"]
                else:
                    assert obj["verified"] is True
                    assert [obj[k] for k in ("paths","associations","cases","rejections")] == [125,218,252,8]
            else:
                raise ValueError("not a control")
        fields["verified"] = True
        out[label] = fields
print(json.dumps(out,allow_nan=False))
"""

STAGES = {
    "controls1": ("controls_review1", "controls_independent1"),
    "controls_direct1": ("controls_direct_review1",),
    "controls_direct2": ("controls_direct_review2",),
    "controls_fixture1": ("controls_fixture_review1",),
    "controls_join1": ("controls_join_review1",),
}


def proof(stage, parents):
    rec = d.read(HERE/"records"/(stage+".json"))
    base = d.PARENT+"/"+stage
    d.require(base == rec["directory"] and rec["stage"] == stage)
    cmd = ("set -eu; umask 077; cd "+base+
           "; ulimit -c 0; ulimit -v 786432; timeout 30s nice -n 19 /usr/bin/python3 -I -B -S -")
    preamble = "record="+repr(rec)+"\nparents="+repr(parents)+"\n"
    proc = subprocess.run(["ssh", *d.SSH, d.TARGET, cmd], cwd=d.ROOT, capture_output=True,
                          input=(preamble+REMOTE).encode(), timeout=50)
    d.require(proc.returncode == 0)
    rows = json.loads(proc.stdout)
    d.require(set(rows) == set(rec["jobs"]))
    for k, row in rows.items():
        d.require(row["receipt"] == rec["jobs"][k]["receipt"] and row["verified"] is True)
        for key, value in row.items():
            if key in ("audit","receipt","runtime","raw","inventory","parent","array_digest"):
                d.require(re.fullmatch(d.HEX,value))
            elif key == "arrays":
                d.require(type(value) is int and 0 < value <= 4096)
            elif key == "array_sha256":
                d.require(set(value) == {"rejected.npy","routing.npy","signed.npy","states.npy"})
                d.require(all(re.fullmatch(d.HEX,v) for v in value.values()))
            else:
                d.require(key == "verified")
    return rows


if __name__ == "__main__":
    phase = "init"
    try:
        d.require(sys.flags.isolated and __debug__)
        results = {}
        for phase, reviews in STAGES.items():
            primary = proof(phase,{})
            results[phase] = primary
            for phase in reviews:
                results[phase] = proof(phase,primary)
        results = dict(script=sha256(Path(__file__).read_bytes()).hexdigest(),stages=results)
        d.write(HERE/"control_proofs.json", results)
    except BaseException:
        sys.exit("PROOF CHECK BLOCKED "+phase)
    print("CONTROL PROOFS AUTHENTICATED")
