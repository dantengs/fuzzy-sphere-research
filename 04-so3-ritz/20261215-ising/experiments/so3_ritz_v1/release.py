"""Rebuild the standalone source release and run only manufactured tests."""
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
import zipfile

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "scratch/so3_ritz_v1"
NAME = "so3-ritz-1.0.0"
EXPECTED = {
    ".gitignore", "README.md", "THEORY.md", "pyproject.toml", "run.py",
    "tests/test_api.py", "validation/scalar.py", "validation/DERIVATION.md",
    "validation/frontier.py", "validation/shell.py",
    *("src/so3_ritz/"+name+".py" for name in
      ("__init__", "solver", "singlet", "wick", "orbitals", "cli")),
}


def git(*args):
    return subprocess.check_output(["git","--no-replace-objects",*args], cwd=ROOT,
                                   stderr=subprocess.DEVNULL)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def release(ticket):
    assert re.fullmatch("build[1-9][0-9]*", ticket)
    assert git("branch", "--show-current").strip() == b"codex/fuzzy-sphere-so3-mc"
    commit = git("rev-parse", "HEAD").decode().strip()
    freeze = git("rev-parse", commit+":so3_ritz").decode().strip()
    source = {p:git("cat-file", "blob", freeze+":"+p) for p in EXPECTED}
    assert set(git("ls-tree", "-r", "--name-only", freeze).decode().splitlines()) == EXPECTED
    assert all((ROOT/"so3_ritz"/p).read_bytes() == raw for p,raw in source.items())
    assert Path(__file__).read_bytes() == git("cat-file","blob",commit+":experiments/so3_ritz_v1/release.py")
    path = BASE / ticket
    path.mkdir(parents=True, exist_ok=False)
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for p,raw in sorted(source.items()):
            e = zipfile.ZipInfo(NAME+"/"+p,(2026,12,14,0,0,0))
            e.compress_type = zipfile.ZIP_DEFLATED
            e.external_attr = 0o100644 << 16
            z.writestr(e,raw)
    b = stream.getvalue()
    archive = path / (NAME+".zip")
    archive.write_bytes(b)
    with zipfile.ZipFile(archive) as z:
        assert len(z.namelist()) == len(EXPECTED) and z.testzip() is None
        for p,raw in sorted(source.items()):
            dest = path / NAME / p
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(z.read(NAME+"/"+p))
            assert dest.read_bytes() == raw

    root = path / NAME
    evidence = {}
    for name,cmd in (("tests",["tests/test_api.py","-v"]),("version",["run.py","--version"])):
        proc = subprocess.run([sys.executable,"-I","-B","-S",*cmd], cwd=root, timeout=90,
                              capture_output=True, stdin=subprocess.DEVNULL)
        for key,raw in (("out",proc.stdout),("err",proc.stderr)):
            (path/(name+"."+key)).write_bytes(raw)
        evidence[name] = dict(code=proc.returncode, stdout=sha(proc.stdout), stderr=sha(proc.stderr))
        assert proc.returncode == 0
        if name == "tests":
            assert not proc.stdout and re.search(rb"Ran 6 tests in [\d.]+s\s+OK\s*$", proc.stderr)
            assert proc.stderr.count(b"... ok") == 6
        else:
            assert proc.stdout.strip() == b"1.0.0" and not proc.stderr
    assert {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()} == EXPECTED
    assert all((root/p).read_bytes() == raw for p,raw in source.items())
    doc = dict(version="1.0.0", ticket=ticket, commit=commit, tree=freeze, archive=sha(b),
               files={p:sha(raw) for p,raw in sorted(source.items())}, checks=evidence,
               python=sys.version.split()[0], manufactured_tests=6)
    with (Path(__file__).parent/(ticket+".json")).open("x",encoding="utf8",newline="\n") as f:
        json.dump(doc,f,indent=2,sort_keys=True)
        f.write("\n")
    print("PACKAGE VERIFIED",sha(b),"SYNTHETIC TESTS",6)


if __name__ == "__main__":
    try:
        release(sys.argv[1])
    except BaseException:
        sys.exit("RELEASE CHECK BLOCKED")
