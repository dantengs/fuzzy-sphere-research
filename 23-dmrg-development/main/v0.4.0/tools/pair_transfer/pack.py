"""Export the measured provider without solver code, binaries or historical paths."""
import argparse
import io
import json
from pathlib import Path
import sys
import tarfile

sys.path.insert(0,str(Path(__file__).resolve().parent))
import anchor
from anchor import need,sha
from audit_transfer import BASE,RUNS,inspect
from report import PREFIX,bridge,cluster,listed,unpack

STOCK="e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac"
CANDIDATE="49e817a1533fc4caeeaf8be897dec6eb9706d7d7ff78e8fe68a99c0e1a3c1a38"


def files(receipt):
    bill,workers,_=inspect(receipt)
    need(all(x["same_states"] and x["max_difference"]<1.e-8 for x in workers),"not the measured provider")
    f=unpack(receipt.read_bytes())
    inventory=listed(f["inputs.sha256"])
    source=unpack(cluster.snapshot(bill["sha"],bill["N"],extra=anchor.files(bill["N"]))[0])
    base={k[len(PREFIX):]:v for k,v in source.items() if k.startswith(PREFIX)}
    candidate=bridge.derive(base)
    need(sha(base["bundle.sha256"])==STOCK and sha(candidate["bundle.sha256"])==CANDIDATE,"provider changed")
    payload={"candidate/"+k:v for k,v in candidate.items()}
    payload.update({"pair-dispatch/"+k:source[cluster.HERE+k] for k in ("bridge.py","walk.cpp")})
    payload["pair-dispatch/required.sha256"]=source["qa/n6/cache.sha256"]
    checks={k:sha(v) for k,v in payload.items()}
    for k,h in checks.items():
        original="qa/n6/cache.sha256" if k.endswith("required.sha256") else k.replace("pair-dispatch/",cluster.HERE)
        need(inventory[original]==h,"unmeasured payload "+k)
    checks["walk.so"]=inventory["walk.so"]
    payload["pair-path.sha256"]="".join(f"{h}  {k}\n" for k,h in sorted(checks.items())).encode()
    return payload


def pack(receipts):
    parts=[files(path) for path in receipts]
    need(len(parts)>0 and all(p==parts[0] for p in parts),"different measured packages")
    payload=parts[0]
    out=io.BytesIO()
    with tarfile.open(fileobj=out,mode="w:") as tar:
        for name,content in sorted(payload.items()):
            item=tarfile.TarInfo(name)
            item.size=len(content)
            item.mode=0o600
            tar.addfile(item,io.BytesIO(content))
    raw=out.getvalue()
    need(unpack(raw)==payload,"archive round trip failed")
    return raw,dict(archive=sha(raw),manifest=sha(payload["pair-path.sha256"]),
                    provider=CANDIDATE,library=anchor.LIB,files=len(payload))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,help="write one new uncompressed tar")
    args=parser.parse_args()
    data,info=pack([BASE/(name+".tar.gz") for name in RUNS])
    if args.output:
        with args.output.open("xb") as f:
            f.write(data)
        need(args.output.read_bytes()==data,"output differs")
    print(json.dumps(info,indent=2))
