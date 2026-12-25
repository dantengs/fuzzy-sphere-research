"""Deliver only the approved N12 signals. Never copy keys or print measured values."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys

if (not __debug__ or not sys.flags.isolated or not sys.dont_write_bytecode
        or not sys.flags.ignore_environment):
    raise RuntimeError("unauthorized interpreter")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
import dispatch
import render

# Executed in memory over SSH, reading the sealed, terminal aggregation only.
# It has no command-line switch for a sampling, control or N=5 directory.
EXPORT = r"""
import io, sys, json, zipfile
from pathlib import Path
from hashlib import sha256
def sha(b):
    return sha256(b).hexdigest()
base = Path.cwd()
if not __debug__ or not sys.flags.isolated or not sys.flags.no_site:
    raise RuntimeError("unapproved interpreter")
assert base.resolve() == Path(record["directory"])
assert name in ("af", "direct") and label == name+"join"
assert record["stage"] == name+"_join1"
assert base.name == record["stage"]
manifest = (base/"manifest.json").read_bytes()
assert sha(manifest) == record["manifest"]
doc = json.loads(manifest)
assert doc["commit"] == record["commit"] and set(doc["jobs"]) == {label}
job = doc["jobs"][label]
assert job["scope"] == "report" and job["entry"] == name+"_join"
for p,h in doc["supervisor"].items():
    assert sha((base/p).read_bytes()) == h
sys.path.insert(0, str(base/"experiments"/"so3_mc"/"n12"))
import engine
assert engine.meta(record["manifest"]) == doc
run = record["jobs"][label]
assert run["state"] == "COMPLETED" and run["exit_code"] == "0:0"
folder = engine.STORE/label
assert engine.freeze(doc, record["manifest"], label) == (folder/"freeze.json").read_bytes()
assert sha((folder/"freeze.json").read_bytes()) == run["freeze"]
engine.verify_result(folder, run["receipt"], str(run["id"]), run["node"])
data = engine.payload(folder, run["receipt"], run["freeze"])
with zipfile.ZipFile(io.BytesIO(data)) as z:
    assert set(z.namelist()) == {"worker.log", "runtime.json", "data/audit.json", "data/"+name+".json"}
    check = json.loads(z.read("data/audit.json"))
    obj = z.read("data/"+name+".json")
    assert check["verified"] is True and sha(obj) == check["sha256"]
    assert set(check["streams"]) == set(names)
    assert set(job["inputs"]) == set(names).union("proof_"+s for s in names)
    for key in job["inputs"]:
        assert job["inputs"][key]["receipt"] == required[key]
    # Phase one is digest-only. Presentation reads only the matching terminal bytes.
    display = json.loads(obj)
    if name == "direct":
        for item in display["estimates"].values():
            for k in names:
                item[k].pop("delete", None)
    display_hash = sha(json.dumps(display, sort_keys=True, allow_nan=False).encode())
    if commit_only:
        print(sha(obj)+" "+display_hash)
    else:
        if sha(obj) != approved_full or display_hash != approved_display:
            raise ValueError("unapproved summary")
        sys.stdout.buffer.write(obj)
"""


def unique(items):
    result = dict(items)
    assert len(result) == len(items)
    return result


def extract(name, origin, reviewer, labels, *, commit_only=False):
    if name not in ("af", "direct") or origin != name+"1" or reviewer != name+"_review1":
        raise ValueError("release scope")
    stage = name+"_join1"
    directory = HERE/"records"
    remote = dispatch.PARENT+"/"+stage
    record = dispatch.read(directory/(stage+".json"))
    assert record["directory"] == remote and re.fullmatch(r"/nfs/work/researcher/[A-Za-z0-9_./]+", remote)
    dispatch.check_tar(dispatch.SCRATCH/stage/"sealed.tar", record,
                       dispatch.read(dispatch.SCRATCH/stage/"manifest.json"))
    pins = {}
    for step, prefix in ((origin, ""), (reviewer, "proof_")):
        info = dispatch.read(directory/(step+".json"))
        dispatch.check_tar(dispatch.SCRATCH/step/"sealed.tar", info,
                           dispatch.read(dispatch.SCRATCH/step/"manifest.json"))
        assert set(info["jobs"]) == set(labels)
        for k in labels:
            assert info["jobs"][k]["state"] == "COMPLETED"
            pins[prefix+k] = info["jobs"][k]["receipt"]
    settings = dict(name=name, label=name+"join", names=labels, required=pins, record=record)
    settings["commit_only"] = commit_only
    if not commit_only:
        approval = authorization()[name]
        if approval["joined_receipt"] != record["jobs"][name+"join"]["receipt"]:
            raise ValueError("changed receipt")
        settings.update(approved_full=approval["full_summary_sha256"],
                        approved_display=approval["display_sha256"])
    preamble = "\n".join(k+" = "+repr(v) for k,v in settings.items())+"\n"
    command = ("set -eu; umask 077; cd "+remote+
               "; ulimit -c 0; ulimit -v 1572864; timeout 30s nice -n 19 /usr/bin/python3 -I -B -S -")
    result = subprocess.run(["ssh", *dispatch.SSH, dispatch.TARGET, command], cwd=ROOT,
                            input=(preamble+EXPORT).encode("utf8"), stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL, timeout=60)
    if result.returncode != 0:
        raise RuntimeError("masked extraction")
    if commit_only:
        hashes = result.stdout.decode("ascii").split()
        if len(hashes) != 2 or not all(re.fullmatch(dispatch.HEX, x) for x in hashes):
            raise ValueError("digest only")
        return dict(origin=origin, review=reviewer, joined_receipt=record["jobs"][name+"join"]["receipt"],
                    full_summary_sha256=hashes[0], display_sha256=hashes[1])
    return json.loads(result.stdout, object_pairs_hook=unique), dict(terminal_stage=stage, receipt=record["jobs"][name+"join"]["receipt"],
                                          full_summary_sha256=sha256(result.stdout).hexdigest(),
                                          inputs=pins)


PROTECTED = ("delivery.py","render.py","display_af.py","display_direct.py","display_checks.py",
             "dispatch.py","verify_display.py","verify_supplement.py","accept.py",
             "proof_chain.py","proof_chain.json","presentation.json","inventory.json",
             "terminal_check.py","terminal_guard.py","terminal_check.json","audit_campaign.py",
             "inventory.py","campaign_check.py","campaign_check.json","resources.py","resources.json",
             "attest.py","control_proofs.json","local_audit.json","offline_check.py",
             "records/direct1.json","records/direct_review1.json","records/direct_join1.json",
             "records/af1.json","records/af_review1.json","records/af_join1.json",
             "presentation_evidence3.json","production_fixture.py","layout_fixture.py","test_presentation.py")
JOB_LABELS = {"af":["af04a","af04b","af02a","af02b"], "direct":["dmain","drep"]}


def check_review(scripts):
    proof = dispatch.read(HERE/"terminal_check.json")
    audited = dispatch.read(HERE/"proof_chain.json")
    material = {k:proof[k] for k in ("scripts_and_inputs","terminal","scope")}
    expected = {"terminal_guard.py","terminal_check.py","proof_chain.json","dispatch.py",
                "campaign_check.json","records/direct1.json","records/direct_review1.json",
                "records/direct_join1.json"}
    if (proof["verified"] is not True or proof["terminal"] != audited["direct"]["terminal"]["directjoin"]
            or proof["verification_commitment"] != sha256(json.dumps(material,sort_keys=True).encode()).hexdigest()
            or set(proof["scripts_and_inputs"]) != expected
            or not all(scripts[k] == h for k,h in proof["scripts_and_inputs"].items())):
        raise ValueError("independent review pin mismatch")
    samples = dispatch.read(HERE/"presentation_evidence3.json")
    if (samples["synthetic"] is not True or len(samples["positive"]) != 4
            or len(samples["swapped_and_rehashed"]) != 21
            or not all(scripts[k] == v for k,v in samples["dependencies"].items())):
        raise ValueError("fixture verification mismatch")
    for k,h in dispatch.read(HERE/"campaign_check.json")["pins"].items():
        if scripts[k] != h:
            raise ValueError("inventory pin mismatch")


def authorization():
    path = HERE/"publication.json"
    source = json.loads(path.read_bytes(), object_pairs_hook=unique)
    if source["scope"] != "only_final_n12_signals" or set(source["scripts"]) != set(PROTECTED):
        raise ValueError("unknown scope")
    for name in PROTECTED:
        if sha256((HERE/name).read_bytes()).hexdigest() != source["scripts"][name]:
            raise ValueError("unauthorized source")
    check_review(source["scripts"])
    frozen = subprocess.check_output(["git","--no-replace-objects","-C",str(ROOT),
                                     "cat-file","blob","HEAD:"+path.relative_to(ROOT).as_posix()],
                                     stderr=subprocess.DEVNULL)
    if path.read_bytes() != frozen:
        raise ValueError("unsigned working copy")
    return source


def lock():
    source = dict(scope="only_final_n12_signals",
                  scripts={k:sha256((HERE/k).read_bytes()).hexdigest() for k in PROTECTED},
                  caption="N=12，g = 1，初次小统计量试算。作业号及审查清单见同目录的来源记录。")
    check_review(source["scripts"])
    for name, labels in JOB_LABELS.items():
        rec = dispatch.read(HERE/"records"/(name+"1.json"))
        source[name] = extract(name,name+"1",name+"_review1",labels,commit_only=True)
        source[name]["jobs"] = {k:rec["jobs"][k]["id"] for k in labels}
        audited = dispatch.read(HERE/"proof_chain.json")[name]
        joined = audited["terminal"][name+"join"]
        if (audited["verified"] is not True or joined["receipt"] != source[name]["joined_receipt"]
                or joined["aggregate"] != source[name]["full_summary_sha256"]):
            raise ValueError("review proof mismatch")
    source["caption"] = ("辅助场作业 " + "、".join(map(str,source["af"]["jobs"].values()))
                         +"。直接求谱作业 " + "、".join(map(str,source["direct"]["jobs"].values()))
                         +"。两份终审结果均按封存摘要校验，完整标记和不确定度见数表。")
    dispatch.write(HERE/"publication.json",source)


def paths(ticket):
    if not re.fullmatch(r"n12_[a-z0-9_]+", ticket):
        raise ValueError("invalid ticket")
    base = dispatch.SCRATCH/"delivery"
    staging = base/(".pending_"+ticket)
    final = base/ticket
    for path in (dispatch.SCRATCH, base, staging, final):
        if path.resolve() != path or path.is_symlink() or not path.is_relative_to(ROOT):
            raise ValueError("staging escape")
    return staging, final


def deliver(ticket):
    source = authorization()
    staging, final = paths(ticket)
    if staging.exists() or final.exists():
        raise FileExistsError("ticket already used")
    staging.parent.mkdir(mode=0o700,exist_ok=True)
    staging.mkdir(mode=0o700)
    public = staging/"payload"
    signals, proofs = {}, {}
    for name, labels in JOB_LABELS.items():
        cfg = source[name]
        obj, proof = extract(name, cfg["origin"], cfg["review"], labels)
        assert proof["receipt"] == cfg["joined_receipt"]
        if name == "direct":
            assert obj["pooled"] is False
            for item in obj["estimates"].values():
                for k in labels:
                    item[k].pop("delete", None)
        proof["display_sha256"] = sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()
        if not all(proof[k] == cfg[k] for k in ("display_sha256","full_summary_sha256")):
            raise ValueError("terminal pin mismatch")
        signals[name] = obj
        proofs[name] = proof
    try:
        render.deliver(signals, public, source["caption"], proofs=proofs)
        (staging/"RENDERED").touch(exist_ok=False)
    except BaseException:
        (staging/"QUARANTINED").touch(exist_ok=False)
        raise
    return public


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--lock-digests-only"]:
            lock()
        elif len(sys.argv) == 3 and sys.argv[1] == "--final-n12-signals":
            deliver(sys.argv[2])
        else:
            raise ValueError("not authorized")
    except BaseException:
        sys.exit("DELIVERY BLOCKED")
    print("DIGESTS LOCKED" if len(sys.argv)==2 else "PRIVATE RENDER COMPLETE")
