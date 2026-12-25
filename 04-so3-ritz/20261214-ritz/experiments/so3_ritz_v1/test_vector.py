"""Use only the already committed manufactured scalar chart specimens."""
from pathlib import Path
from hashlib import sha256
import sys
import json

if not (__debug__ and sys.flags.isolated and sys.flags.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from plotcheck import verify_positions

def main(ticket):
    assert ticket.startswith("vector") and ticket[6:].isdigit()
    source = HERE.parents[1]/"scratch"/"so3_ritz_v1"/"fixture3"
    doc = json.loads((HERE/"fixture3.json").read_bytes())
    evidence = {}
    for shape,case in doc["figures"].items():
        payload = {name:(source/(shape+"_"+name)).read_bytes() for name in case["files"]}
        assert {k:sha256(b).hexdigest() for k,b in payload.items()}==case["files"]
        rows = []
        for n in [*range(2,33),48,64,96,128,256,512,1024]:
            low = 0 if n==2 else 13 if shape=="flat" else n**.5
            missing = n == 2 or shape=="holes" and n%5==0
            s = None if missing else low+(n%4 if shape=="slope" else 0)
            rel = None if missing else .9 if shape=="flat" else .45+.4*(n%3==0)
            rows.append([n,None,None,None,None,s,low,rel])
        count = verify_positions(payload,rows,scalar=True)
        rows[3][5] = 123
        try:
            verify_positions(payload,rows,scalar=True)
        except ValueError:
            pass
        else:
            raise AssertionError("wrong coordinates")
        evidence[shape] = dict(coordinates=count,tamper_rejected=True)
    with (HERE/(ticket+".json")).open("x",encoding="utf8",newline="\n") as f:
        json.dump(dict(synthetic=True,raw=evidence,
                       sources={k:sha256((HERE/k).read_bytes()).hexdigest() for k in
                                ("plotcheck.py","test_vector.py","fixture3.json")}),f,sort_keys=True,indent=2)
        f.write("\n")
    print("SCALAR VECTOR CHECK",len(evidence))

if __name__=="__main__":
    main(sys.argv[1])
