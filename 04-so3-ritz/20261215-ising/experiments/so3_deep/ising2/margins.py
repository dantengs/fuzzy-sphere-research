"""Render signed diagnostic margins without changing any frozen decision."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
OUT=HERE.parents[2]/"scratch/so3_ising2/benchmark2"


def run():
    meta=json.loads((HERE/"benchmark2.json").read_bytes())
    subprocess.run([sys.executable,"-I","-B","-S",HERE/"verify_table.py",
                    "committed",meta["archive"]],check=True)
    data=(OUT/"comparison.csv").read_bytes()
    assert hashlib.sha256(data).hexdigest()==meta["members"]["comparison.csv"]
    rows=list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
    assert len(rows)==90
    buf=io.StringIO(newline="")
    wr=csv.writer(buf,lineterminator="\n")
    wr.writerow("N quantity rule difference ulp_left ulp_right near_limit failed".split())

    def signed(r,code,x,y):
        left,right=float(x),float(y)
        near=abs(left-right)<=2.e-9*(2+abs(left)+abs(right))
        fail=code in r["size_flags"].split("|")
        assert fail==(left<right)
        wr.writerow([r["N"],r["quantity"],code,left-right,math.ulp(left),math.ulp(right),int(near),int(fail)])

    for j in range(0,len(rows),18):
        for k in range(4):
            a,b=rows[j+k],rows[j+9+k]
            q=a["quantity"]
            assert a["role"]=="primary" and b["role"]=="diagnostic"
            assert b["quantity"]==q and q in ("E0","Esigma","Eepsilon","ET")
            for x in (a,b):
                signed(x,"variational."+x["role"]+"."+q,x["trial_sum"],x["ED"])
            signed(a,"nonincreasing."+q,a["trial_sum"],b["trial_sum"])
    raw=buf.getvalue().encode("utf-8-sig")
    path=OUT/"margins.csv"
    if not path.exists():
        with path.open("xb") as fp:
            fp.write(raw)
    assert path.read_bytes()==raw
    print("PASS deterministic signed margins",60,hashlib.sha256(raw).hexdigest())


if __name__=="__main__":
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError("use python -I -B -S")
    run()
