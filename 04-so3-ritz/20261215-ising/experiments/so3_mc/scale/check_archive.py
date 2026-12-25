"""Check the offline, keyless copy against the independently retained N=5 receipts."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent


def check(ok):
    if not ok:
        raise ValueError("archive verification failed")


def digest(b):
    return sha256(b).hexdigest()


def verify(path, record):
    with tarfile.open(path, mode="r:") as archive:
        members = archive.getmembers()
        expected = {"manifest.json", "submitted.ids"}
        for label in record["jobs"]:
            expected.update("scratch/so3_blind/"+label+"/"+p for p in (
                "freeze.json", "receipt.json", "sealed.bin", "VERIFIED"))
        check(len(members) == len(expected) and {m.name for m in members} == expected)
        check(all(m.isfile() and m.size < 50_000_000 for m in members))

        def read(name):
            with archive.extractfile(name) as f:
                return f.read()

        manifest = read("manifest.json")
        check(digest(manifest) == record["manifest"])
        check(json.loads(manifest)["commit"] == record["commit"])
        ids = [line.split() for line in read("submitted.ids").decode("ascii").splitlines()]
        check(sorted(ids) == sorted([k, str(v["id"])] for k, v in record["jobs"].items()))
        for label, spec in record["jobs"].items():
            base = "scratch/so3_blind/"+label+"/"
            lock, receipt = read(base+"freeze.json"), read(base+"receipt.json")
            check(digest(lock) == spec["freeze"] and digest(receipt) == spec["receipt"])
            check(read(base+"VERIFIED") == (spec["receipt"]+"\n").encode("ascii"))
            meta = json.loads(lock)
            check(meta["label"] == label and meta["commit"] == record["commit"])
            check(meta["manifest"] == record["manifest"])
            check(meta["packages"] == record["packages"] and meta["python"] == record["python"])
            check(meta["job"] == {"ed": "reference", "walk": "walk"}.get(label, "main"))
            files = {Path(p).name for p in meta["files"]}
            if label == "ed":
                check({"reference.py", "ed.py", "operators.py"} <= files)
                check(not files.intersection({"mc_job.py", "sample.py", "walk.py", "states.py"}))
            else:
                check({"mc_job.py", "sample.py", "states.py"} <= files)
                check(not files.intersection({"ed.py", "reference.py", "operators.py"}))
            check(json.loads(receipt) == dict(status="SEALED", freeze=spec["freeze"],
                                             artifact=digest(read(base+"sealed.bin"))))
    check(digest(path.read_bytes()) == record["archive"])


if __name__ == "__main__":
    try:
        verify(Path(sys.argv[1]), json.loads((HERE/"n5-20261213.json").read_bytes()))
    except Exception:
        sys.exit("NOT VERIFIED")
    print("VERIFIED 5 sealed archives, metadata and job IDs (no keys or plaintext).")
