"""Synthetic, independently checkable presentation faults. Never accepts a result path."""
from hashlib import sha256
import csv
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = ROOT/"scratch"/"so3_n12"
INPUTS = {
    13: "ee86519881cb2ad71d02327bbfe64e5beec70e68c735291374abf4807485997b",
    14: "65c8cde93f5165d43a9b88cca057d7557de9f8e34cede325570bc2ec313972bc",
    15: "38a63bb3779a37ef6f2d9683151db29c8659d788db9b0724ba5653efccb69727",
    16: "1269fa0cc2a8cd3e56922a82adb768fceb6d8c6d6fac587c5314d6fc7b9f312b",
}


def sha(b):
    return sha256(b).hexdigest()


def invoke(folder, expected):
    p = subprocess.run([sys.executable,"-I","-B",str(HERE/"verify_display.py"), str(folder)],
                       cwd=ROOT, capture_output=True, timeout=60)
    line = p.stdout.decode("ascii").strip()
    if expected == "PASS":
        assert p.returncode == 0 and line.startswith("OK DISPLAY ") and not p.stderr
    else:
        assert p.returncode == 1 and line.split(" at ")[0] == "FAIL "+expected
    return line


def run():
    assert sys.flags.isolated and sys.dont_write_bytecode and __debug__
    results = {}
    fixtures = []
    for n, digest in INPUTS.items():
        folder = BASE/("figure_synthetic"+str(n))
        assert folder.resolve() == folder
        manifest = json.loads((folder/"checksums.json").read_bytes())
        assert manifest["fixture"] is True and manifest["files"]["signals.json"] == digest
        files = {}
        for name, h in manifest["files"].items():
            path = folder/name
            assert path.resolve().parent == folder and path.is_file() and not path.is_symlink()
            data = path.read_bytes()
            assert sha(data) == h
            files[name] = data
        fixtures.append(files)
        results[str(n)] = invoke(folder, "PASS")
    a,b,c,d = fixtures
    marker = {}

    def reject(tag, original, name, replacement, phase):
        assert tag not in marker and original[name] != replacement
        with tempfile.TemporaryDirectory(prefix="figure_synthetic_negative_",dir=BASE) as tmp:
            case = Path(tmp)
            assert case.resolve() == case and case.parent == BASE
            hashes = {}
            for k,v in original.items():
                data = replacement if k == name else v
                (case/k).write_bytes(data)
                hashes[k] = sha(data)
            record = dict(manifest, files=hashes)
            (case/"checksums.json").write_text(json.dumps(record),encoding="utf8")
            line = invoke(case,phase)
            marker[tag] = dict(name=name, replaced=hashes[name],
                               source=hashes["signals.json"], rejection=line.split(" at ")[0])

    for name, phase in [("variational.png","RASTER_CONTRACT"),("amplitudes.png","RASTER_CONTRACT"),
                        ("overview.png","RASTER_CONTRACT"),("signals.pdf","PDF_CONTRACT"),
                        ("variational.csv","CSV_CONTRACT"),("slopes.csv","CSV_CONTRACT"),
                        ("amplitudes.csv","CSV_CONTRACT"),("residuals.csv","SUPPLEMENTAL_TABLES"),
                        ("screens.csv","SUPPLEMENTAL_TABLES"),("index.html","HTML_CONTRACT")]:
        reject(name,a,name,b[name],phase)
    reject("reverse_overview",b,"overview.png",a["overview.png"],"CANONICAL_RENDER")
    reject("strict_slopes",c,"slopes.csv",d["slopes.csv"],"CSV_CONTRACT")
    reject("strict_variational",d,"variational.csv",c["variational.csv"],"CSV_CONTRACT")
    reject("strict_reverse_overview",d,"overview.png",c["overview.png"],"CANONICAL_RENDER")
    page = c["index.html"]
    reject("hidden_projection",c,"index.html",page.replace(
        b'<svg id="gaps"',b'<svg id="gaps" opacity="0"',1),"GRAPH_CONTRACT")
    left, right = page.split(b'<svg id="gaps"',1)
    def graph_edit(tag, before, after, phase):
        reject(tag,c,"index.html",left+b'<svg id="gaps"'+right.replace(
            before.encode(),after.encode(),1),phase)
    graph_edit("missing_label","缺根","零值","GRAPH_CONTRACT")
    graph_edit("suppress_error_bar",'stroke-width="1.8"','stroke-width="0"',"GRAPH_CONTRACT")
    graph_edit("replace_group",'font-size="12">A<','font-size="12">B<',"PDF_CONTRACT")

    for tag, field in (("missing_estimate","value"), ("uncertainty","se"),
                       ("supplemental_reason","run_flags")):
        rows = list(csv.reader(io.StringIO(c["variational.csv"].decode("utf-8-sig"))))
        index = rows[0].index(field)
        row = next(r for r in rows[1:] if (field=="value" and r[index]=="")
                   or (field=="se" and r[index] and float(r[index])>0.)
                   or (field=="run_flags" and "supplemental" in r[index]))
        row[index] = "" if field=="run_flags" else "0.0"
        stream = io.StringIO(newline="")
        csv.writer(stream).writerows(rows)
        reject(tag,c,"variational.csv",stream.getvalue().encode("utf-8-sig"),"CSV_CONTRACT")

    assert len(marker) == 21
    code = {k:sha((HERE/k).read_bytes()) for k in
            ("verify_display.py","verify_supplement.py","test_presentation.py",
             "production_fixture.py","layout_fixture.py","render.py","presentation.json",
             "display_af.py","display_direct.py","display_checks.py")}
    return dict(synthetic=True, dependencies=code, positive=results, swapped_and_rehashed=marker)


if __name__ == "__main__":
    result = run()
    target = HERE/"presentation_evidence3.json"
    if target.exists():
        assert json.loads(target.read_bytes()) == result
    else:
        with target.open("x",encoding="utf8",newline="\n") as f:
            json.dump(result,f,indent=2,sort_keys=True)
            f.write("\n")
    print("SYNTHETIC SWAP AUDIT OK")
