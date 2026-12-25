"""Package allowlisted code and public engineering receipts only. No simulation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import subprocess
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
TREE = ROOT.parents[1] / ".worktrees" / "ising-native-mc"
SRC = "experiments/ising_mc_benchmark/"
REF = "b4512513e3816ed1af1f253fc01e4a49e5cc3602"
MOD = "0f37b440d46dc8d2b389edfa905ba1ce93bd1628"
SO = "_ising_mc.cpython-39-x86_64-linux-gnu.so"


def git(*args):
    return subprocess.check_output(["git", "-C", str(TREE), *args])


def blob(rev, path):
    return git("cat-file", "blob", rev + ":" + SRC + path)


def verify(data, digest):
    if sha256(data).hexdigest() != digest:
        raise ValueError("artifact digest mismatch")
    return data


def manifest(path):
    for line in path.read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if len(digest) != 64 or not name or ".." in PurePosixPath(name).parts:
            raise ValueError("invalid manifest")
        yield name, digest


def package(rev, name, standalone):
    if git("rev-parse", rev).decode().strip() != rev:
        raise ValueError("use a full, pinned revision")
    items = {}
    for key, h in manifest(ROOT/"deps"/"lf.sha256"):
        filename = PurePosixPath(key).name
        folder = "tests" if filename.startswith("test_") else "reference"
        items[folder+"/"+filename] = verify(blob(REF, filename), h)
    for n, h in manifest(ROOT/"build01"/"full.sha256"):
        data = (ROOT/"build01"/SO).read_bytes() if n=="native/"+SO else blob(rev, n)
        items["candidate/"+n] = verify(data, h)
    for n,h in manifest(ROOT/"snapshots"/"suite1.sha256"):
        data = verify(blob(rev,n),h)
        items["suite1/"+n] = data
        items["source/"+n] = data
    for n in ("boundary.py", "series.py", "vector.py", "test_boundary.py", "test_series.py",
              "test_vector.py", "VECTOR_CONTRACT.md", "VECTOR_PLAN.md", "ONEGAP_CONTRACT.md",
              "BOUNDARY_PLAN.md", "SERIES_PLAN.md", "VECTOR_STAT.md"):
        items["source/"+n] = blob(rev,n)
    prefix=SRC+"native/"
    for b in git("ls-tree","-r","--name-only",rev,"--",prefix).decode().splitlines():
        if not b.startswith(prefix) or PurePosixPath(b).suffix in (".so",".pyc",".exe"):
            raise ValueError("unexpected native source path")
        n=b[len(SRC):]
        items["source/"+n]=blob(rev,n)
    for path in ("AGENTS.md",):
        items[path]=git("cat-file","blob",rev+":"+path)
    for filename in ("NUMPY.txt","NUMPY_RANDOM.md","NUMPY_RANDOM_HEADERS.txt","OPENSSL.txt"):
        items["licenses/"+filename]=(ROOT/"licenses"/filename).read_bytes()
    items["README_ZH.md"]=(ROOT/("README_PACK.md" if standalone else "V1_PACK.md")).read_bytes()
    items["versions.txt"]=("Reference "+REF+"\nExtension "+MOD+"\nRelease "+rev+"\n").encode()
    for k in ("b","v"):
        for phase,mode in [(1,'precheck'),(2,'replay'),(3,'timing')]:
            label="g"+str(phase)+k+"01"
            data=(ROOT/"status"/(label+".json")).read_bytes()
            j=json.loads(data)
            allowed={"mode","sector","stage","status"}|({"timings_ns"} if phase==3 else set())
            if set(j)!=allowed or j["status"]!="ok" or j["mode"]!=mode or j["stage"]!="pilot":
                raise ValueError("unexpected engineering record")
            items["performance/"+label+".json"]=data
    items["performance/timing_v1.csv"]=(ROOT/"timing_v1.csv").read_bytes()
    if standalone:
        for n,h in manifest(ROOT/"snapshots"/"legacy1.sha256"):
            items["source/"+n]=verify(blob(rev,n),h)
        items["source/SERIES_STAT.md"]=blob(rev,"SERIES_STAT.md")
        for n,h in manifest(ROOT/"standalone"/"release.sha256"):
            if not n.startswith(("linux/","performance/","provenance/")):
                raise ValueError("unexpected supplemental file")
            if n in items:
                raise ValueError("duplicate supplemental file")
            items[n]=verify((ROOT/"standalone"/n).read_bytes(),h)
        for n,h in manifest(ROOT/"standalone"/"provenance"/"full.sha256"):
            path = "linux/ising-standalone" if n=="native/standalone/ising-standalone" else "source/"+n
            if n not in ("native/standalone/check-pack","native/standalone/validation/probe"):
                verify(items[path],h)
        for n,h in manifest(ROOT/"standalone"/"linux"/"inputs"/"inputs.sha256"):
            verify(items["linux/inputs/"+n],h)
        for k,sector in (("b","boundary"),("v","vector")):
            for phase,mode in enumerate(("precheck","replay","timing"),1):
                data=(ROOT/"status"/("g"+str(phase)+"s"+k+"1.json")).read_bytes()
                j=json.loads(data)
                fields={"status":"ok","stage":"pilot","mode":mode,"sector":sector}
                if phase==3:
                    assert data==items["performance/"+sector+".json"]
                    times=j.pop("timings_ns")
                    assert set(times)=={"python","v1","standalone","prepare","verify_pack"}
                if j!=fields:
                    raise ValueError("incorrect stage or sector")
                if phase!=3:
                    items["performance/"+sector+"_"+mode+".json"]=data
        items["PERFORMANCE_ZH.md"]=((ROOT/"REPORT_ZH.md").read_bytes()
            .replace(b"(standalone/performance/",b"(performance/")
            .replace(b"(Ising_speed.html)",b"(performance/Ising_speed.html)")
            .replace(b"(timing_v1.csv)",b"(performance/timing_v1.csv)"))
    items["SHA256SUMS"]="".join(sha256(data).hexdigest()+"  "+p+"\n"
                               for p,data in sorted(items.items())).encode()
    archive = ROOT/(name+".zip")
    with ZipFile(archive, "x", compression=ZIP_DEFLATED, compresslevel=7) as z:
        for p,data in sorted(items.items()):
            m=PurePosixPath(p)
            if m.is_absolute() or ".." in m.parts or "\\" in p:
                raise ValueError("unsafe archive path")
            zi=ZipInfo(p,date_time=(2026,12,21,0,0,0))
            zi.create_system=3
            execbit=m.name in ("ising-standalone", SO)
            zi.external_attr=(0o100755 if execbit else 0o100644)<<16
            z.writestr(zi,data,compress_type=ZIP_DEFLATED)
    with ZipFile(archive) as z:
        if z.testzip() or set(z.namelist())!=set(items) or len(z.namelist())!=len(items):
            raise ValueError("corrupt or incomplete archive")
        for p,data in items.items():
            if z.read(p)!=data:
                raise ValueError("round trip mismatch")
    h=sha256(archive.read_bytes()).hexdigest()
    archive.with_name(archive.name+".sha256").write_bytes((h+"  "+archive.name+"\n").encode("ascii"))
    print(f"{archive.name} files={len(items)} checked sha256={h}")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("revision")
    p.add_argument("archive_name")
    p.add_argument("--standalone",action="store_true")
    a=p.parse_args()
    package(a.revision,a.archive_name,a.standalone)
