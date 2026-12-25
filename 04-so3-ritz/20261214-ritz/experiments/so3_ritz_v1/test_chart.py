"""Manufactured display test, no numerical or historical calculation as input."""
import hashlib
import json
from pathlib import Path
import sys

if not (__debug__ and sys.dont_write_bytecode and sys.flags.isolated):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from render_s import plot
from verify_s import figures


def exercise(ticket):
    assert ticket.startswith("fixture") and ticket[7:].isdigit()
    out = HERE.parents[1] / "scratch"/"so3_ritz_v1"/ticket
    out.mkdir(exist_ok=False)
    sizes = [*range(2,33),48,64,96,128,256,512,1024]
    report = {}
    for tag in ("flat", "slope", "holes"):
        rows = []
        for n in sizes:
            missing = n == 2 or (tag == "holes" and n % 5 == 0)
            low = 0 if n == 2 else (13 if tag=="flat" else n**0.5)
            gap = None if missing else low+(n%4 if tag=="slope" else 0)
            ratio = None if missing else (0.9 if tag=="flat" else 0.45 + 0.4*(n%3==0))
            rows.append([n,None,None,None,None,gap,low,ratio])
        payload, meta = plot(rows)
        figures(payload, rows)
        # Changing one marker location in the source data must be noticed.
        rows[3][5] = 80
        try:
            figures(payload, rows)
        except ValueError:
            pass
        else:
            raise AssertionError("misplaced point accepted")
        report[tag] = {"files":{}, "dimensions":meta["pixels"], "tamper_rejected":True}
        for name,b in payload.items():
            (out/(tag+"_"+name)).write_bytes(b)
            report[tag]["files"][name] = hashlib.sha256(b).hexdigest()
    evidence = {"synthetic":True, "figures":report,
                "sources":{p:hashlib.sha256((HERE/p).read_bytes()).hexdigest() for p in
                           ("render_s.py","verify_s.py","test_chart.py")}}
    with (HERE/(ticket+".json")).open("x",encoding="utf8",newline="\n") as f:
        json.dump(evidence,f,indent=2,sort_keys=True)
        f.write("\n")
    print("SYNTHETIC CHART VERIFIED",len(report))


if __name__ == "__main__":
    exercise(sys.argv[1])
