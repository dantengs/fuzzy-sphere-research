"""Build an isolated source archive for the deterministic first-layer checks.

Use the already reviewed launcher and worker, with a distinct scratch tree and
no access to earlier results. Only the verifier receives its producer's data.
"""
import io
import json
from pathlib import Path
import sys
import tarfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import dispatch as d
from bundle import git, n5, encode, digest, require, link, WORK, NEW, LIB

ANCHOR = "1d28934941fddd16ebf40869f2861412fdd4084b"
PARENT = "/nfs/work/researcher/dqcp_so3_n12_first_20261213.1NUsTUJl"
SCRATCH = d.ROOT/"scratch"/"so3_first"
GROUPS = {
    "first_small1": (("first3","first4"),None),
    "first_small_review1": (("first3","first4"),"first_small1"),
    "first_large1": (("first12",),None),
    "first_large_review1": (("first12",),"first_large1"),
}


SMALL_COMMIT = "d6ad5947c9286676b0699b3c949481d8174fbe08"


def prerequisite(source, originals):
    path = NEW+"first/proofs/small.json"
    blob = source(path)
    require(blob == git("cat-file","blob",SMALL_COMMIT+":"+path))
    proof = json.loads(blob)
    require(proof["verified"] is True and set(proof["pairs"]) == {"first3","first4"})
    expected = {NEW+"direct.py",NEW+"direct.json",WORK+"states.py",
                NEW+"first/first_sum.py",NEW+"first/first_verify.py",NEW+"first/protocol.md"}
    require(set(proof["numerical_sources"]) == expected)
    require(all(originals[k] == h for k,h in proof["numerical_sources"].items()))
    require(digest(source(NEW+"first/proof.py")) == proof["verifier"])
    require(set(proof["records"]) == {"first_small1","first_small_review1"})
    for k,h in proof["records"].items():
        require(digest(source(NEW+"first/records/"+k+".json")) == h)
    # Rebuild every worker object, the effective allowlists and the ciphertext
    # receipts. Reauthenticate the paired small-system verdicts on the cluster.
    source(NEW+"first/offline.py")
    require(d.run([sys.executable,"-B","-I",str(HERE/"offline.py"),"small"])
            == "FIRST ARCHIVE VERIFIED 4 JOBS")
    require(d.run([sys.executable,"-B","-I",str(HERE/"proof.py"),"small"])
            == "FIRST-LAYER EVIDENCE VERIFIED")


def build(stage):
    require(git("branch","--show-current").strip() == b"codex/fuzzy-sphere-so3-mc")
    commit = git("rev-parse","HEAD").decode().strip()
    git("merge-base","--is-ancestor",ANCHOR,commit)
    originals = {}

    def source(path):
        data = git("cat-file","blob",commit+":"+path)
        require(data == (d.ROOT/path).read_bytes())
        if not path.startswith(NEW+"first/"):
            require(data == git("cat-file","blob",ANCHOR+":"+path))
        originals[path] = digest(data)
        return data

    labels, prior = GROUPS[stage]
    entry = "first_verify" if prior else "first_sum"
    supervisor = {k:source(k) for k in (WORK+"blind.py",NEW+"engine.py", NEW+"batch.sh")}
    for file in ("bundle.py","dispatch.py","first/bundle.py","first/first_verify.py",
                 "first/first_sum.py","first/protocol.md"):
        source(NEW+file)
    for k in ("run.py","native.py"):
        source(WORK+"scale/"+k)
    # The nested source file is deliberately installed at the root of the
    # worker's n12/ import path, without any additional executable entries.
    files = {LIB+"__init__.py": b"", LIB+"native.py":source(WORK+"scale/native.py"),
             WORK+"states.py":n5.compat(source(WORK+"states.py")),
             NEW+"direct.py":source(NEW+"direct.py"),NEW+"direct.json":source(NEW+"direct.json"),
             NEW+entry+".py":source(NEW+"first/"+entry+".py")}
    if prior:
        files = {k:v for k,v in files.items()
                 if k in (NEW+"direct.json",NEW+"first_verify.py")}
    if stage.startswith("first_large"):
        git("merge-base","--is-ancestor",SMALL_COMMIT,commit)
        prerequisite(source,originals)
    if prior:
        rec = json.loads(source(NEW+"first/records/"+prior+".json"))
        require(rec["directory"] == PARENT+"/"+prior and set(rec["jobs"]) == set(labels))
        previous = (SCRATCH/prior/"manifest.json").read_bytes()
        require(digest(previous) == rec["manifest"])
        pins = json.loads(previous)["git"]
        require(all(pins[k] == h for k,h in originals.items() if "/records/" not in k))
    jobs = {}
    for label in labels:
        inputs = {label:link(rec,label)} if prior else {}
        jobs[label] = dict(entry=entry, scope="review" if prior else "solver", reference=False,
                           files={p:digest(b) for p,b in files.items()}, inputs=inputs,
                           interface="single" if prior else "none", minutes=12 if prior else 10,
                           mem_gib=6 if prior else 4, nodes=None,
                           expect=["audit.json"] if prior else ["raw.npz","summary.json"])
    doc = encode(dict(format="so3-cluster/1",stage=stage,commit=commit,base=ANCHOR,
                      jobs=jobs,supervisor={p:digest(v) for p,v in supervisor.items()},git=originals))
    target = SCRATCH/stage
    target.mkdir(parents=True,exist_ok=False)
    payload = {"manifest.json":doc,**supervisor}
    payload.update({"objects/"+digest(b):b for b in files.values()})
    with tarfile.open(target/"input.tar","x") as archive:
        for name,data in sorted(payload.items()):
            item = tarfile.TarInfo(name)
            item.mode,item.size = 0o600,len(data)
            archive.addfile(item,io.BytesIO(data))
    (target/"manifest.json").write_bytes(doc)
    print(json.dumps(dict(commit=commit,stage=stage,manifest=digest(doc),
                          source_tar=digest((target/"input.tar").read_bytes()),jobs=list(labels))))


def configure():
    d.HERE,d.SCRATCH,d.PARENT = HERE,SCRATCH,PARENT


if __name__ == "__main__":
    try:
        configure()
        require(sys.argv[-1] in GROUPS)
        if len(sys.argv) == 2:
            build(sys.argv[1])
        else:
            d.main(*sys.argv[1:])
    except BaseException:
        sys.exit("FIRST-LAYER OPERATION BLOCKED")
