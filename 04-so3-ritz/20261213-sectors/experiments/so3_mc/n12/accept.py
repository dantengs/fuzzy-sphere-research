"""Check approved receipts, verify the delivery, and pack only the verified public files."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
import zipfile

if not __debug__ or not sys.flags.isolated or not sys.dont_write_bytecode:
    raise RuntimeError("unapproved interpreter")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from delivery import authorization, JOB_LABELS, paths
import dispatch


def require(value):
    if not value:
        raise ValueError("binding")


def digest(obj):
    return sha256(json.dumps(obj, allow_nan=False, sort_keys=True).encode()).hexdigest()


def verify(ticket):
    require(re.fullmatch("n12_[a-z0-9_]+", ticket))
    staging, final = paths(ticket)
    base = staging/"payload"
    require(not final.exists() and base.resolve() == base and base.is_dir())
    require((staging/"RENDERED").is_file() and not (staging/"QUARANTINED").exists())
    from importlib.metadata import version
    runtime = dispatch.read(HERE/"presentation.json")
    require(runtime["python"] == list(sys.version_info[:3]) and runtime["pymupdf"] == version("pymupdf"))
    locked = authorization()
    evidence = dispatch.read(base/"provenance.json")
    require(set(evidence) == set(JOB_LABELS))
    for family, labels in JOB_LABELS.items():
        approved = locked[family]
        proof = evidence[family]
        for key in ("display_sha256", "full_summary_sha256"):
            require(approved[key] == proof[key])
        join = family+"_join1"
        record = dispatch.read(HERE/"records"/(join+".json"))
        require(proof["terminal_stage"] == join)
        require(record["jobs"][family+"join"]["receipt"] == proof["receipt"] == approved["joined_receipt"])
        require(approved["origin"] == family+"1" and approved["review"] == family+"_review1")
        links, seen = {}, {}
        for group, prefix in (("origin",""), ("review","proof_")):
            rec = dispatch.read(HERE/"records"/(approved[group]+".json"))
            require(set(rec["jobs"]) == set(labels))
            for label, job in rec["jobs"].items():
                require(job["state"] == "COMPLETED" and job["exit_code"] == "0:0")
                if group == "origin":
                    require(job["id"] == approved["jobs"][label])
                    seen[label] = job["node"]
                else:
                    require(seen[label] == job["node"])
                links[prefix+label] = job["receipt"]
        require(links == proof["inputs"])
    proc = subprocess.run([sys.executable, "-B", "-I", str(HERE/"verify_display.py"), str(base)],
                          cwd=dispatch.ROOT, capture_output=True, timeout=120, check=True)
    match = re.fullmatch(r"OK DISPLAY sha256=([0-9a-f]{64}) binding=([0-9a-f]{64})", proc.stdout.decode().strip())
    require(match and not proc.stderr)
    require(match[2] == digest(dict(caption=locked["caption"], proofs=evidence)))
    files = {p.name: sha256(p.read_bytes()).hexdigest() for p in base.iterdir()
             if p.is_file() and not p.is_symlink()}
    white = set(("signals.json index.html slopes.csv amplitudes.csv variational.csv "
                 "screens.csv residuals.csv overview.png amplitudes.png variational.png "
                 "signals.pdf provenance.json checksums.json").split())
    require(set(files) == white and len(list(base.iterdir())) == len(white))
    require(digest(files) == match[1])
    target = base/"n12_signals.zip"
    with zipfile.ZipFile(target, mode="x", compression=zipfile.ZIP_DEFLATED) as out:
        for name in sorted(files):
            out.write(base/name, name)
    with zipfile.ZipFile(target) as result:
        require(result.testzip() is None and result.namelist() == sorted(files))
        require(files == {name: sha256(result.read(name)).hexdigest() for name in sorted(files)})
    return dict(ticket=ticket, verified=True, display_manifest=match[1], binding=match[2],
                files=files, archive=sha256(target.read_bytes()).hexdigest(),
                lock=sha256((HERE/"publication.json").read_bytes()).hexdigest())


if __name__ == "__main__":
    try:
        require(len(sys.argv) == 2)
        ticket = sys.argv[1]
        staging, final = paths(ticket)
        destination = HERE/"delivery_record.json"
        require(not destination.exists() and not final.exists() and staging.is_dir())
        try:
            record = verify(ticket)
            require(paths(ticket) == (staging,final))
            require(not final.exists() and (staging/"payload").resolve() == staging/"payload")
            dispatch.write(staging/"receipt.json",record)
            (staging/"payload").rename(final)
        except BaseException:
            (staging/"QUARANTINED").touch(exist_ok=True)
            raise
        dispatch.write(destination, record)
    except BaseException:
        sys.exit("TERMINAL REVIEW BLOCKED")
    print("VERIFIED AND PACKED")
